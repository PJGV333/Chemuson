//! X11: selección CLIPBOARD con envío por partes (INCR) para lo grande.

use std::collections::HashMap;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;
use std::time::{Duration, Instant};

use x11rb::connection::{Connection, RequestConnection};
use x11rb::protocol::xproto::{
    Atom, AtomEnum, ChangeWindowAttributesAux, ConnectionExt, CreateWindowAux, EventMask, PropMode, Property,
    SelectionNotifyEvent, SelectionRequestEvent, WindowClass, SELECTION_NOTIFY_EVENT,
};
use x11rb::protocol::Event;
use x11rb::rust_connection::RustConnection;
use x11rb::wrapper::ConnectionExt as _;

use crate::{choose, Content, Offer};

x11rb::atom_manager! {
    Atoms: AtomsCookie {
        CLIPBOARD,
        TARGETS,
        TIMESTAMP,
        MULTIPLE,
        INCR,
        ATOM_PAIR,
        CHEMUSON_DATOS,
    }
}

type Failure = Box<dyn std::error::Error + Send + Sync>;

struct Session {
    connection: RustConnection,
    window: u32,
    atoms: Atoms,
}

fn connect() -> Result<Session, Failure> {
    let (connection, screen) = RustConnection::connect(None)?;
    let atoms = Atoms::new(&connection)?.reply()?;
    let window = connection.generate_id()?;
    let root = connection.setup().roots[screen].root;
    let events = CreateWindowAux::new().event_mask(EventMask::PROPERTY_CHANGE);
    connection.create_window(0, window, root, 0, 0, 1, 1, 0, WindowClass::INPUT_ONLY, 0, &events)?;
    connection.flush()?;
    Ok(Session { connection, window, atoms })
}

pub fn is_available() -> bool {
    std::env::var_os("DISPLAY").is_some() && connect().is_ok()
}

pub fn serve(offer: Arc<Offer>, ready: &mut dyn FnMut()) -> Result<(), String> {
    serve_selection(offer, ready).map_err(|e| e.to_string())
}

pub fn read(wanted: &[&str], limit: Duration) -> Result<Option<Content>, String> {
    read_selection(wanted, limit).map_err(|e| e.to_string())
}

/// Datos listos para una petición; se calculan en otro hilo.
struct Answer {
    request: SelectionRequestEvent,
    data: Option<Vec<u8>>,
}

/// Entrega por partes que avanza cada vez que el lector borra la propiedad.
struct Transfer {
    data: Vec<u8>,
    sent: usize,
    kind: Atom,
    touched: Instant,
}

fn wait(session: &Session, limit: Duration) -> Result<Option<Event>, Failure> {
    use rustix::event::{poll, PollFd, PollFlags, Timespec};
    if let Some(event) = session.connection.poll_for_event()? {
        return Ok(Some(event));
    }
    let time = Timespec { tv_sec: limit.as_secs() as i64, tv_nsec: i64::from(limit.subsec_nanos()) };
    let _ = poll(&mut [PollFd::new(session.connection.stream(), PollFlags::IN)], Some(&time));
    Ok(session.connection.poll_for_event()?)
}

fn server_time(session: &Session) -> Result<u32, Failure> {
    let Session { connection, window, atoms } = session;
    connection.change_property8(PropMode::APPEND, *window, atoms.CHEMUSON_DATOS, AtomEnum::STRING, &[])?;
    connection.flush()?;
    loop {
        if let Event::PropertyNotify(event) = connection.wait_for_event()? {
            return Ok(event.time);
        }
    }
}

fn serve_selection(offer: Arc<Offer>, ready: &mut dyn FnMut()) -> Result<(), Failure> {
    let session = connect()?;
    let Session { connection, window, atoms } = &session;
    let time = server_time(&session)?;
    connection.set_selection_owner(*window, atoms.CLIPBOARD, time)?;
    if connection.get_selection_owner(atoms.CLIPBOARD)?.reply()?.owner != *window {
        return Err("otra aplicación retiene el portapapeles".into());
    }
    ready();
    let mut targets: Vec<(Atom, &'static str)> = Vec::new();
    for name in offer.names() {
        targets.push((connection.intern_atom(false, name.as_bytes())?.reply()?.atom, name));
    }
    let (sender, answers): (Sender<Answer>, Receiver<Answer>) = channel();
    let mut transfers: HashMap<(u32, Atom), Transfer> = HashMap::new();
    let mut pending = 0;
    let mut owned = true;
    while owned || pending > 0 || !transfers.is_empty() {
        // Mientras se calcula un formato se mira a menudo; si no, se duerme.
        let nap = if pending > 0 { Duration::from_millis(4) } else { Duration::from_secs(5) };
        let event = wait(&session, nap)?;
        while let Ok(answer) = answers.try_recv() {
            pending -= 1;
            deliver(&session, answer, &mut transfers)?;
        }
        transfers.retain(|_, t| t.touched.elapsed() < Duration::from_secs(30));
        match event {
            Some(Event::SelectionClear(_)) => owned = false,
            Some(Event::SelectionRequest(request)) => {
                if request.target == atoms.MULTIPLE {
                    multiple(&session, &offer, &targets, request, time)?;
                } else if let Some((data, kind, format)) = immediate(&session, &targets, request.target, time)
                {
                    let property = target_property(&request);
                    connection.change_property(
                        PropMode::REPLACE,
                        request.requestor,
                        property,
                        kind,
                        format,
                        (data.len() / (usize::from(format) / 8)) as u32,
                        &data,
                    )?;
                    notify(&session, &request, property)?;
                } else if let Some((_, name)) = targets.iter().find(|t| t.0 == request.target) {
                    pending += 1;
                    let (sender, offer, name) = (sender.clone(), offer.clone(), *name);
                    std::thread::spawn(move || {
                        let data = offer.find(name).and_then(|f| f.data()).map(<[u8]>::to_vec);
                        let _ = sender.send(Answer { request, data });
                    });
                } else {
                    notify(&session, &request, 0)?;
                }
            }
            Some(Event::PropertyNotify(event)) if event.state == Property::DELETE => {
                let key = (event.window, event.atom);
                if let Some(transfer) = transfers.get_mut(&key) {
                    if advance(&session, key, transfer)? {
                        transfers.remove(&key);
                    }
                }
            }
            _ => {}
        }
    }
    Ok(())
}

/// Clientes antiguos no indican propiedad y esperan que sea la del formato.
fn target_property(request: &SelectionRequestEvent) -> Atom {
    if request.property == 0 {
        request.target
    } else {
        request.property
    }
}

/// Respuestas que no dependen del contenido.
fn immediate(
    session: &Session,
    targets: &[(Atom, &'static str)],
    target: Atom,
    time: u32,
) -> Option<(Vec<u8>, Atom, u8)> {
    let atoms = &session.atoms;
    if target == atoms.TARGETS {
        let own = [atoms.TARGETS, atoms.TIMESTAMP, atoms.MULTIPLE];
        let list = own.into_iter().chain(targets.iter().map(|t| t.0));
        return Some((list.flat_map(u32::to_ne_bytes).collect(), AtomEnum::ATOM.into(), 32));
    }
    (target == atoms.TIMESTAMP).then(|| (time.to_ne_bytes().to_vec(), AtomEnum::INTEGER.into(), 32))
}

fn chunk_size(connection: &RustConnection) -> usize {
    (connection.maximum_request_bytes() / 2).clamp(4096, 256 * 1024)
}

fn deliver(
    session: &Session,
    answer: Answer,
    transfers: &mut HashMap<(u32, Atom), Transfer>,
) -> Result<(), Failure> {
    let (request, connection) = (answer.request, &session.connection);
    let Some(data) = answer.data else { return notify(session, &request, 0) };
    let property = target_property(&request);
    if data.len() <= chunk_size(connection) {
        // El lector puede haber desaparecido: el error llega como suceso y se ignora.
        connection.change_property8(PropMode::REPLACE, request.requestor, property, request.target, &data)?;
    } else {
        let watch = ChangeWindowAttributesAux::new().event_mask(EventMask::PROPERTY_CHANGE);
        connection.change_window_attributes(request.requestor, &watch)?;
        let size = [data.len() as u32];
        connection.change_property32(
            PropMode::REPLACE,
            request.requestor,
            property,
            session.atoms.INCR,
            &size,
        )?;
        let transfer = Transfer { data, sent: 0, kind: request.target, touched: Instant::now() };
        transfers.insert((request.requestor, property), transfer);
    }
    notify(session, &request, property)
}

/// Envía la parte siguiente; la última va vacía.
fn advance(session: &Session, key: (u32, Atom), transfer: &mut Transfer) -> Result<bool, Failure> {
    let end = (transfer.sent + chunk_size(&session.connection)).min(transfer.data.len());
    let part = &transfer.data[transfer.sent..end];
    session.connection.change_property8(PropMode::REPLACE, key.0, key.1, transfer.kind, part)?;
    session.connection.flush()?;
    let finished = part.is_empty();
    transfer.sent = end;
    transfer.touched = Instant::now();
    Ok(finished)
}

fn multiple(
    session: &Session,
    offer: &Offer,
    targets: &[(Atom, &'static str)],
    request: SelectionRequestEvent,
    time: u32,
) -> Result<(), Failure> {
    let Session { connection, atoms, .. } = session;
    let property = target_property(&request);
    let reply =
        connection.get_property(false, request.requestor, property, atoms.ATOM_PAIR, 0, 1024)?.reply()?;
    let mut pairs: Vec<u32> = reply.value32().map(Iterator::collect).unwrap_or_default();
    for pair in pairs.chunks_exact_mut(2) {
        let known = targets.iter().find(|t| t.0 == pair[0]);
        if let Some((data, kind, format)) = immediate(session, targets, pair[0], time) {
            let units = (data.len() / (usize::from(format) / 8)) as u32;
            connection.change_property(
                PropMode::REPLACE,
                request.requestor,
                pair[1],
                kind,
                format,
                units,
                &data,
            )?;
        } else if let Some(data) = known
            .and_then(|t| offer.find(t.1))
            .and_then(|f| f.data())
            .filter(|d| d.len() <= chunk_size(connection))
        {
            connection.change_property8(PropMode::REPLACE, request.requestor, pair[1], pair[0], data)?;
        } else {
            pair[1] = 0;
        }
    }
    connection.change_property32(PropMode::REPLACE, request.requestor, property, atoms.ATOM_PAIR, &pairs)?;
    notify(session, &request, property)
}

fn notify(session: &Session, request: &SelectionRequestEvent, property: Atom) -> Result<(), Failure> {
    let event = SelectionNotifyEvent {
        response_type: SELECTION_NOTIFY_EVENT,
        sequence: 0,
        time: request.time,
        requestor: request.requestor,
        selection: request.selection,
        target: request.target,
        property,
    };
    session.connection.send_event(false, request.requestor, EventMask::NO_EVENT, event)?;
    session.connection.flush()?;
    Ok(())
}

fn read_selection(wanted: &[&str], limit: Duration) -> Result<Option<Content>, Failure> {
    let deadline = Instant::now() + limit;
    let session = connect()?;
    let atoms = &session.atoms;
    if session.connection.get_selection_owner(atoms.CLIPBOARD)?.reply()?.owner == 0 {
        return Ok(None);
    }
    let Some(targets) = convert(&session, atoms.TARGETS, deadline)? else { return Ok(None) };
    let mut names = Vec::new();
    let mut found = Vec::new();
    for bytes in targets.chunks_exact(4) {
        let atom = u32::from_ne_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
        if let Ok(reply) = session.connection.get_atom_name(atom)?.reply() {
            names.push(String::from_utf8_lossy(&reply.name).into_owned());
            found.push(atom);
        }
    }
    let Some(mime) = choose(wanted, &names) else { return Ok(None) };
    let target = found[names.iter().position(|n| n == mime).unwrap_or(0)];
    Ok(convert(&session, target, deadline)?.map(|data| Content { mime: mime.clone(), data }))
}

fn convert(session: &Session, target: Atom, deadline: Instant) -> Result<Option<Vec<u8>>, Failure> {
    let Session { connection, window, atoms } = session;
    let property = atoms.CHEMUSON_DATOS;
    connection.delete_property(*window, property)?;
    connection.convert_selection(*window, atoms.CLIPBOARD, target, property, 0u32)?;
    connection.flush()?;
    let next = || -> Result<Event, Failure> {
        loop {
            let left = deadline.saturating_duration_since(Instant::now());
            if left.is_zero() {
                return Err("la otra aplicación no entregó los datos a tiempo".into());
            }
            if let Some(event) = wait(session, left)? {
                return Ok(event);
            }
        }
    };
    loop {
        if let Event::SelectionNotify(event) = next()? {
            if event.target != target {
                continue;
            }
            if event.property == 0 {
                return Ok(None);
            }
            break;
        }
    }
    let take = || -> Result<(Atom, Vec<u8>), Failure> {
        let reply =
            connection.get_property(true, *window, property, AtomEnum::ANY, 0, u32::MAX / 4)?.reply()?;
        Ok((reply.type_, reply.value))
    };
    let (kind, mut data) = take()?;
    connection.flush()?;
    if kind != atoms.INCR {
        return Ok(Some(data));
    }
    data.clear();
    loop {
        if let Event::PropertyNotify(event) = next()? {
            if event.atom == property && event.state == Property::NEW_VALUE {
                let (_, part) = take()?;
                connection.flush()?;
                if part.is_empty() {
                    return Ok(Some(data));
                }
                data.extend_from_slice(&part);
            }
        }
    }
}
