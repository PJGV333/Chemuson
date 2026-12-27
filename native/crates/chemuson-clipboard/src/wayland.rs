//! Wayland mediante los protocolos de control de datos, que no exigen tener
//! el foco. Cada copia y cada lectura usan su propia conexión.

use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Write};
use std::os::fd::{AsFd, OwnedFd};
use std::sync::Arc;
use std::time::{Duration, Instant};

use wayland_client::backend::ObjectId;
use wayland_client::globals::{registry_queue_init, GlobalList, GlobalListContents};
use wayland_client::protocol::{wl_registry, wl_seat};
use wayland_client::{event_created_child, Connection, Dispatch, EventQueue, Proxy, QueueHandle};

use wayland_protocols::ext::data_control::v1::client as ext;
use wayland_protocols_wlr::data_control::v1::client as wlr;

use crate::{choose, Content, Offer};

#[derive(Default)]
struct State {
    offer: Option<Arc<Offer>>,
    cancelled: bool,
    /// Formatos anunciados por cada oferta ajena.
    offered: HashMap<ObjectId, Vec<String>>,
    selection: Option<Selection>,
}

#[derive(Clone)]
enum Selection {
    Ext(ext::ext_data_control_offer_v1::ExtDataControlOfferV1),
    Wlr(wlr::zwlr_data_control_offer_v1::ZwlrDataControlOfferV1),
}

enum Manager {
    Ext(ext::ext_data_control_manager_v1::ExtDataControlManagerV1),
    Wlr(wlr::zwlr_data_control_manager_v1::ZwlrDataControlManagerV1),
}

type Session = (Connection, EventQueue<State>, Manager, wl_seat::WlSeat);

fn connect() -> Result<Session, String> {
    let connection = Connection::connect_to_env().map_err(|e| e.to_string())?;
    let (globals, queue): (GlobalList, EventQueue<State>) =
        registry_queue_init(&connection).map_err(|e| e.to_string())?;
    let handle = queue.handle();
    let manager = match globals.bind(&handle, 1..=1, ()) {
        Ok(manager) => Manager::Ext(manager),
        Err(_) => Manager::Wlr(globals.bind(&handle, 1..=2, ()).map_err(|e| e.to_string())?),
    };
    let seat = globals.bind(&handle, 1..=1, ()).map_err(|e| e.to_string())?;
    Ok((connection, queue, manager, seat))
}

pub fn is_available() -> bool {
    std::env::var_os("WAYLAND_DISPLAY").is_some() && connect().is_ok()
}

/// Ofrece los formatos hasta que otra aplicación copie algo.
pub fn serve(offer: Arc<Offer>, ready: &mut dyn FnMut()) -> Result<(), String> {
    let (_connection, mut queue, manager, seat) = connect()?;
    let handle = queue.handle();
    let mut state = State { offer: Some(offer.clone()), ..State::default() };
    match &manager {
        Manager::Ext(manager) => {
            let device = manager.get_data_device(&seat, &handle, ());
            let source = manager.create_data_source(&handle, ());
            offer.names().iter().for_each(|name| source.offer((*name).into()));
            device.set_selection(Some(&source));
        }
        Manager::Wlr(manager) => {
            let device = manager.get_data_device(&seat, &handle, ());
            let source = manager.create_data_source(&handle, ());
            offer.names().iter().for_each(|name| source.offer((*name).into()));
            device.set_selection(Some(&source));
        }
    }
    queue.roundtrip(&mut state).map_err(|e| e.to_string())?;
    ready();
    while !state.cancelled {
        queue.blocking_dispatch(&mut state).map_err(|e| e.to_string())?;
    }
    Ok(())
}

pub fn read(wanted: &[&str], limit: Duration) -> Result<Option<Content>, String> {
    let deadline = Instant::now() + limit;
    let (connection, mut queue, manager, seat) = connect()?;
    let handle = queue.handle();
    let mut state = State::default();
    match &manager {
        Manager::Ext(manager) => _ = manager.get_data_device(&seat, &handle, ()),
        Manager::Wlr(manager) => _ = manager.get_data_device(&seat, &handle, ()),
    }
    queue.roundtrip(&mut state).map_err(|e| e.to_string())?;
    let Some(selection) = state.selection.clone() else { return Ok(None) };
    let id = match &selection {
        Selection::Ext(offer) => offer.id(),
        Selection::Wlr(offer) => offer.id(),
    };
    let available = state.offered.remove(&id).unwrap_or_default();
    let Some(mime) = choose(wanted, &available) else { return Ok(None) };
    let (reader, writer) =
        rustix::pipe::pipe_with(rustix::pipe::PipeFlags::CLOEXEC).map_err(|e| e.to_string())?;
    match &selection {
        Selection::Ext(offer) => offer.receive(mime.clone(), writer.as_fd()),
        Selection::Wlr(offer) => offer.receive(mime.clone(), writer.as_fd()),
    }
    connection.flush().map_err(|e| e.to_string())?;
    // El extremo de escritura queda sólo en manos de la otra aplicación.
    drop(writer);
    Ok(Some(Content { mime: mime.clone(), data: drain(reader, deadline)? }))
}

fn drain(reader: OwnedFd, deadline: Instant) -> Result<Vec<u8>, String> {
    use rustix::event::{poll, PollFd, PollFlags, Timespec};
    let mut file = File::from(reader);
    let mut data = Vec::new();
    let mut chunk = vec![0; 64 * 1024];
    loop {
        let left = deadline.saturating_duration_since(Instant::now());
        let wait = Timespec { tv_sec: left.as_secs() as i64, tv_nsec: i64::from(left.subsec_nanos()) };
        let ready = poll(&mut [PollFd::new(&file, PollFlags::IN)], Some(&wait));
        match ready {
            Ok(0) => return Err("la otra aplicación no entregó los datos a tiempo".into()),
            Ok(_) => {}
            Err(rustix::io::Errno::INTR) => continue,
            Err(error) => return Err(error.to_string()),
        }
        match file.read(&mut chunk).map_err(|e| e.to_string())? {
            0 => return Ok(data),
            n => data.extend_from_slice(&chunk[..n]),
        }
    }
}

/// Entrega un formato en un hilo propio: quien lee despacio no estorba a nadie.
fn send(state: &State, mime: String, fd: OwnedFd) {
    let Some(offer) = state.offer.clone() else { return };
    std::thread::spawn(move || {
        if let Some(data) = offer.find(&mime).and_then(|f| f.data()) {
            // Si el lector cierra antes de tiempo no hay nada que hacer.
            let _ = File::from(fd).write_all(data);
        }
    });
}

impl Dispatch<wl_registry::WlRegistry, GlobalListContents> for State {
    fn event(
        _: &mut Self,
        _: &wl_registry::WlRegistry,
        _: wl_registry::Event,
        _: &GlobalListContents,
        _: &Connection,
        _: &QueueHandle<Self>,
    ) {
    }
}

macro_rules! ignore {
    ($($interface:ty),*) => {$(
        impl Dispatch<$interface, ()> for State {
            fn event(
                _: &mut Self,
                _: &$interface,
                _: <$interface as Proxy>::Event,
                _: &(),
                _: &Connection,
                _: &QueueHandle<Self>,
            ) {
            }
        }
    )*};
}

ignore!(
    wl_seat::WlSeat,
    ext::ext_data_control_manager_v1::ExtDataControlManagerV1,
    wlr::zwlr_data_control_manager_v1::ZwlrDataControlManagerV1
);

macro_rules! control {
    ($variant:ident, $device:ty, $device_module:path, $offer:ty, $offer_module:path, $source:ty, $source_module:path) => {
        const _: () = {
            use $device_module as device;
            use $offer_module as offer;
            use $source_module as source;

            impl Dispatch<$device, ()> for State {
                fn event(
                    state: &mut Self,
                    _: &$device,
                    event: device::Event,
                    _: &(),
                    _: &Connection,
                    _: &QueueHandle<Self>,
                ) {
                    match event {
                        device::Event::DataOffer { id } => _ = state.offered.insert(id.id(), Vec::new()),
                        device::Event::Selection { id } => state.selection = id.map(Selection::$variant),
                        device::Event::Finished => state.cancelled = true,
                        _ => {}
                    }
                }
                event_created_child!(State, $device, [device::EVT_DATA_OFFER_OPCODE => ($offer, ())]);
            }

            impl Dispatch<$offer, ()> for State {
                fn event(
                    state: &mut Self,
                    proxy: &$offer,
                    event: offer::Event,
                    _: &(),
                    _: &Connection,
                    _: &QueueHandle<Self>,
                ) {
                    if let offer::Event::Offer { mime_type } = event {
                        state.offered.entry(proxy.id()).or_default().push(mime_type);
                    }
                }
            }

            impl Dispatch<$source, ()> for State {
                fn event(
                    state: &mut Self,
                    _: &$source,
                    event: source::Event,
                    _: &(),
                    _: &Connection,
                    _: &QueueHandle<Self>,
                ) {
                    match event {
                        source::Event::Send { mime_type, fd } => send(state, mime_type, fd),
                        source::Event::Cancelled => state.cancelled = true,
                        _ => {}
                    }
                }
            }
        };
    };
}

control!(
    Ext,
    ext::ext_data_control_device_v1::ExtDataControlDeviceV1,
    ext::ext_data_control_device_v1,
    ext::ext_data_control_offer_v1::ExtDataControlOfferV1,
    ext::ext_data_control_offer_v1,
    ext::ext_data_control_source_v1::ExtDataControlSourceV1,
    ext::ext_data_control_source_v1
);
control!(
    Wlr,
    wlr::zwlr_data_control_device_v1::ZwlrDataControlDeviceV1,
    wlr::zwlr_data_control_device_v1,
    wlr::zwlr_data_control_offer_v1::ZwlrDataControlOfferV1,
    wlr::zwlr_data_control_offer_v1,
    wlr::zwlr_data_control_source_v1::ZwlrDataControlSourceV1,
    wlr::zwlr_data_control_source_v1
);
