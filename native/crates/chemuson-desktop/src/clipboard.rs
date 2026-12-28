//! Copiar y pegar. Dentro de la ventana el fragmento se pega al momento;
//! hacia fuera se ofrecen formatos independientes calculados a petición.

use std::sync::mpsc::{Receiver, Sender};
use std::sync::{Arc, OnceLock};
use std::time::Duration;

use chemuson_chemistry::Service;
use chemuson_clipboard::{Content, Format, Offer, Ownership};
use chemuson_document::{AnnotationKind, Fragment, RichText, Selection};
use chemuson_render::scene::Scene;

use crate::app::App;

const FRAGMENT: &str = "application/x-chemuson-fragment+json";
const MOL: &str = "chemical/x-mdl-molfile";
const CDX: &str = "chemical/x-cdx";
const TEXT: &str = "text/plain;charset=utf-8";
const HTML: &str = "text/html";
const WANTED: &[&str] = &[FRAGMENT, CDX, MOL, "image/svg+xml", "image/png", "image/jpeg", TEXT];
/// Resolución de la imagen PNG que se entrega a otras aplicaciones.
const DPI: f64 = 300.0;

#[derive(Clone)]
pub enum Clip {
    Fragment { fragment: Arc<Fragment>, copies: u32 },
    Text(RichText),
}

type Read = Result<Option<Content>, String>;

pub struct Board {
    /// Sin sistema, la copia sólo existe en esta ventana: así son las pruebas.
    pub system: bool,
    clip: Option<Clip>,
    held: Ownership,
    failures: (Sender<String>, Receiver<String>),
    reads: (Sender<Read>, Receiver<Read>),
    reading: bool,
    /// Lo que se lea va a un campo de texto de la ventana, no a la hoja.
    for_field: bool,
}

impl Default for Board {
    fn default() -> Self {
        Board {
            system: false,
            clip: None,
            held: Ownership::default(),
            failures: std::sync::mpsc::channel(),
            reads: std::sync::mpsc::channel(),
            reading: false,
            for_field: false,
        }
    }
}

/// Formatos de un fragmento. Comparten la escena, que se prepara una vez.
pub fn offer(fragment: Arc<Fragment>, service: Option<Service>) -> Offer {
    let scene: Arc<OnceLock<Arc<Scene>>> = Arc::default();
    let drawn = move |fragment: &Arc<Fragment>| {
        let (scene, fragment) = (scene.clone(), fragment.clone());
        move |format: &'static str| {
            let scene = scene.get_or_init(|| Arc::new(chemuson_render::build(fragment.document())));
            crate::app::render_bytes(scene, format, DPI, false, "ChemUSON").ok()
        }
    };
    let image = |mime, format: &'static str| {
        let draw = drawn(&fragment);
        Format::new(mime, move || draw(format))
    };
    let mut formats =
        vec![image("image/svg+xml", "svg"), image("image/png", "png"), image("image/x-emf", "emf")];
    let own = fragment.clone();
    formats.insert(0, Format::new(FRAGMENT, move || Some(own.to_json().into_bytes())));
    if let Some(service) = service.filter(|_| !fragment.document().graph().is_empty()) {
        let own = fragment.clone();
        formats.insert(1, Format::new(MOL, move || crate::chemistry::mol_of(&service, &own)));
    }
    // Un texto suelto también se ofrece como texto; un dibujo no, porque
    // muchos procesadores lo preferirían a la imagen.
    let texts = texts_of(&fragment);
    if !texts.is_empty() {
        let join = |part: fn(&RichText) -> String| texts.iter().map(part).collect::<Vec<_>>().join("\n");
        formats.extend(text_offer(join(RichText::text), Some(join(RichText::to_html))).formats);
    }
    Offer { formats }
}

/// Un solo formato de imagen, el que se pida.
pub fn image_offer(fragment: &Arc<Fragment>, mime: &'static str, format: &'static str) -> Offer {
    let scene = Arc::new(chemuson_render::build(fragment.document()));
    let draw = move || crate::app::render_bytes(&scene, format, DPI, false, "ChemUSON").ok();
    Offer { formats: vec![Format::new(mime, draw)] }
}

/// Los textos del fragmento si no contiene nada más.
fn texts_of(fragment: &Fragment) -> Vec<RichText> {
    let document = fragment.document();
    if document.graph().atoms().len() > 0 {
        return Vec::new();
    }
    let text = |a: &chemuson_document::Annotation| match &a.kind {
        AnnotationKind::Text(text) => Some(text.content.clone()),
        _ => None,
    };
    document.annotations().map(text).collect::<Option<_>>().unwrap_or_default()
}

pub fn text_offer(text: String, html: Option<String>) -> Offer {
    let mut formats = vec![Format::new(TEXT, move || Some(text.clone().into_bytes()))];
    if let Some(html) = html {
        formats.push(Format::new(HTML, move || Some(html.clone().into_bytes())));
    }
    Offer { formats }
}

impl App {
    fn publish(&mut self, clip: Clip, offer: Offer) {
        self.board.clip = Some(clip);
        self.board.held = Ownership::default();
        if !self.board.system {
            return;
        }
        let (failures, ctx) = (self.board.failures.0.clone(), self.context());
        self.board.held = chemuson_clipboard::copy(offer, move |result| {
            if let Err(error) = result {
                let _ = failures.send(error);
                ctx.request_repaint();
            }
        });
    }

    pub fn copy(&mut self, cut: bool) {
        enum Taken {
            Nothing,
            Text(RichText),
            Fragment(Arc<Fragment>),
        }
        let mut taken = Taken::Nothing;
        self.editor(|e| {
            if e.is_editing_text() {
                if let Some(text) = e.text_edit().and_then(|t| t.selected()).filter(|t| !t.text().is_empty())
                {
                    taken = Taken::Text(text);
                    if cut {
                        e.with_text(|t| t.insert(""));
                    }
                }
                return;
            }
            let whole = e.selection.is_empty() && !cut;
            if whole {
                e.select_all();
            }
            if let Some(fragment) = e.capture() {
                taken = Taken::Fragment(Arc::new(fragment));
            }
            if whole {
                e.select(Selection::default());
            }
            if cut {
                e.delete_selection();
            }
        });
        match taken {
            Taken::Nothing => return,
            Taken::Text(text) => {
                let offer = text_offer(text.text(), Some(text.to_html()));
                self.publish(Clip::Text(text), offer);
            }
            Taken::Fragment(fragment) => {
                let offer = offer(fragment.clone(), Some(self.jobs.service.clone()));
                // Tras cortar, la primera copia vuelve a su sitio.
                self.publish(Clip::Fragment { fragment, copies: u32::from(!cut) }, offer);
            }
        }
        self.say(if cut { "Cortado" } else { "Copiado" });
    }

    /// Copia como una sola imagen. Sirve para los programas que eligen mal
    /// entre los formatos que se les ofrecen: aquí sólo hay uno, así que no
    /// tienen nada que elegir. La copia normal sigue ofreciéndolos todos.
    pub fn copy_image(&mut self, mime: &'static str, format: &'static str, name: &'static str) {
        let mut taken = None;
        self.editor(|e| {
            let whole = e.selection.is_empty();
            if whole {
                e.select_all();
            }
            taken = e.capture().map(Arc::new);
            if whole {
                e.select(Selection::default());
            }
        });
        let Some(fragment) = taken else { return };
        let offer = image_offer(&fragment, mime, format);
        if offer.formats[0].data().is_none_or(<[u8]>::is_empty) {
            return self.fail(format!("No se pudo copiar como {name}"));
        }
        self.publish(Clip::Fragment { fragment, copies: 1 }, offer);
        self.say(format!("Copiado como {name}"));
    }

    pub fn copy_text(&mut self, text: String) {
        let clip = Clip::Text(RichText::plain(&text, Default::default()));
        self.publish(clip, text_offer(text, None));
    }

    /// Último texto copiado en esta ventana.
    pub fn clip_text(&self) -> Option<String> {
        match &self.board.clip {
            Some(Clip::Text(text)) => Some(text.text()),
            _ => None,
        }
    }

    /// Cuántos átomos tiene lo último copiado en esta ventana.
    pub fn clip_atoms(&self) -> usize {
        match &self.board.clip {
            Some(Clip::Fragment { fragment, .. }) => fragment.document().graph().atoms().len(),
            _ => 0,
        }
    }

    /// Olvida lo copiado, para medir y para probar desde cero.
    pub fn forget_clip(&mut self) {
        self.board.clip = None;
    }

    pub fn paste(&mut self) {
        self.board.for_field = false;
        // Mientras nadie más copie, no hace falta preguntar al sistema.
        if !self.board.system || (self.board.clip.is_some() && self.board.held.is_held()) {
            self.paste_own();
        } else {
            self.ask_the_system();
        }
    }

    /// Pegar **dentro de un campo de texto de la ventana** —el de insertar
    /// desde texto, el de la clave del asistente, el buscador—. egui no
    /// tiene acceso al portapapeles del sistema en esta aplicación: el
    /// portapapeles lo lleva ChemUSON, así que el texto hay que entregarlo
    /// a egui como lo que espera, un suceso de pegado.
    pub fn paste_into_field(&mut self) {
        let ours = !self.board.system || (self.board.clip.is_some() && self.board.held.is_held());
        if ours {
            if let Some(text) = self.clip_text() {
                self.give_to_field(&text);
            }
            return;
        }
        self.board.for_field = true;
        self.ask_the_system();
    }

    fn ask_the_system(&mut self) {
        if self.board.reading {
            return;
        }
        self.board.reading = true;
        let (sender, ctx) = (self.board.reads.0.clone(), self.context());
        chemuson_clipboard::read(WANTED, Duration::from_secs(4), move |content| {
            let _ = sender.send(content);
            ctx.request_repaint();
        });
    }

    /// Le da el texto al campo que tenga el foco.
    fn give_to_field(&mut self, text: &str) {
        let text = text.replace("\r\n", "\n").replace('\0', "");
        let ctx = self.context();
        ctx.input_mut(|input| input.events.push(egui::Event::Paste(text)));
        ctx.request_repaint();
    }

    /// Copiar o cortar dentro de un campo de texto: a egui se le pide que
    /// diga qué hay seleccionado, y lo que conteste sale al portapapeles.
    pub fn field_event(&mut self, event: egui::Event) {
        let ctx = self.context();
        ctx.input_mut(|input| input.events.push(event));
        ctx.request_repaint();
    }

    /// Lo que egui quiere poner en el portapapeles del sistema.
    pub fn field_copied(&mut self, text: String) {
        if !text.is_empty() {
            self.copy_text(text);
        }
    }

    fn paste_own(&mut self) {
        match self.board.clip.clone() {
            Some(Clip::Fragment { fragment, copies }) => {
                let mut done = false;
                self.editor(|e| done = e.paste(&fragment, copies, "Pegar"));
                if done {
                    self.board.clip = Some(Clip::Fragment { fragment, copies: copies + 1 });
                }
            }
            Some(Clip::Text(text)) if self.editing_text() => {
                self.editor(|e| e.with_text(|t| t.insert_rich(&text)));
            }
            Some(Clip::Text(text)) => self.paste_unknown_text(&text.text()),
            None => {}
        }
    }

    pub(crate) fn receive_clipboard(&mut self) {
        while let Ok(error) = self.board.failures.1.try_recv() {
            self.fail(format!("Copiado sólo dentro de ChemUSON: {error}"));
        }
        while let Ok(result) = self.board.reads.1.try_recv() {
            self.board.reading = false;
            let for_field = std::mem::take(&mut self.board.for_field);
            match result {
                Ok(Some(content)) if for_field => {
                    let text = String::from_utf8_lossy(&content.data).into_owned();
                    self.give_to_field(&text);
                }
                Ok(Some(content)) => self.paste_content(content),
                Ok(None) => self.say("El portapapeles no contiene nada que se pueda pegar"),
                Err(error) => self.fail(format!("No se pudo pegar: {error}")),
            }
        }
    }

    pub fn paste_content(&mut self, content: Content) {
        match &*content.mime {
            FRAGMENT => match Fragment::from_json(&content.data) {
                Ok(fragment) => self.editor(|e| _ = e.paste(&fragment, 0, "Pegar")),
                Err(error) => self.fail(format!("No se pudo pegar: {error}")),
            },
            "image/svg+xml" | "image/png" | "image/jpeg" => {
                self.place_image(content.data, &content.mime, None);
            }
            MOL | CDX => self.insert_structure(content.data, |app, error| {
                app.fail(format!("No se pudo pegar la estructura: {error}"));
            }),
            _ => self.paste_unknown_text(&String::from_utf8_lossy(&content.data)),
        }
    }

    pub fn paste_text(&mut self, text: &str) {
        let text = text.replace("\r\n", "\n").replace('\0', "");
        if self.editing_text() {
            self.editor(|e| e.with_text(|t| t.insert(&text)));
        } else if !text.trim().is_empty() {
            self.editor(|e| {
                let at = e.insertion_point();
                let content =
                    RichText::plain(text.trim_end(), chemuson_editor::insert::text_style(&e.document));
                let id = e.edit(|d, _| chemuson_editor::insert::centered_text(d, at, content, 0.0));
                e.set_tool(chemuson_editor::Tool::Select);
                e.select(Selection { annotations: [id].into(), ..Selection::default() });
            });
        }
    }
}
