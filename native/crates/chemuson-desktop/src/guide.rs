//! Numeración a la vista: los números del nombre encima del dibujo, sin escribirlos en él.
//!
//! Es para leer un nombre y para enseñarlo. Cada trozo del nombre lleva **su** numeración —la del
//! progenitor, la de lo que cuelga de él, la de lo que cuelga de eso—, y aquí se ven todas a la vez, con
//! un color por nivel. Nada de esto toca el documento: ni lo modifica, ni entra en el historial, ni se
//! exporta. Para eso está «Fijar en el dibujo», que los escribe como cualquier otro número.

use std::collections::{BTreeMap, BTreeSet};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::Arc;

use chemuson_chemistry::naming::{self, Part, Report, Span};
use chemuson_chemistry::Cancel;
use chemuson_document::numbering::{level_color, Numbering};
use chemuson_document::{AtomId, Document, Point};
use chemuson_editor::overlay::{Mark, Tint};
use chemuson_render::scene::{Color, Node};
use chemuson_render::ObjectRef;
use egui::{Color32, Sense, Ui, Vec2};
use serde::{Deserialize, Serialize};

use crate::app::App;
use crate::theme::Palette;
use crate::widgets::{row, section, segmented};

/// Cuál de las numeraciones se ve.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Mode {
    /// La de siempre, por posición: señala átomos y no dice nada del nombre.
    #[default]
    Atoms,
    /// Los localizadores del progenitor.
    Parent,
    /// Los de cada trozo del nombre, con su propia numeración.
    Levels,
    /// La que se va marcando átomo por átomo.
    Custom,
}

/// El aspecto de los números. Es un gusto de quien mira, no del documento.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Look {
    pub size: f64,
    pub gap: f64,
    /// Todos del mismo color.
    pub plain: bool,
    /// Hasta qué nivel se ve; 0, todos.
    pub depth: usize,
    pub colors: Vec<String>,
}

/// Se distinguen entre sí sobre el papel blanco también con las formas corrientes de daltonismo.
const COLORS: [&str; 5] = ["#1f2933", "#0b61a4", "#b3470e", "#0c7a5b", "#8e3a80"];
const INK: Color = Color::rgb(0x1f, 0x29, 0x33);

impl Default for Look {
    fn default() -> Self {
        Look { size: 8.0, gap: 0.0, plain: false, depth: 0, colors: COLORS.map(str::to_owned).to_vec() }
    }
}

impl Look {
    fn color(&self, level: usize) -> Color {
        let own = level_color(&self.colors, level).filter(|_| !self.plain);
        own.and_then(Color::parse).unwrap_or(INK)
    }

    /// El del nivel en la interfaz, que puede ser oscura: el mismo tono con luz bastante para leerse.
    fn on_panel(&self, level: usize, p: &Palette) -> Color32 {
        let c = self.color(level);
        let own = Color32::from_rgb(c.r, c.g, c.b);
        // El negro del papel es, en la interfaz, el color del texto.
        if c == INK {
            return p.text;
        }
        if !p.dark {
            return own;
        }
        let mix = |a: u8, b: u8| ((u16::from(a) + u16::from(b)) / 2) as u8;
        Color32::from_rgb(mix(c.r, 255), mix(c.g, 255), mix(c.b, 255))
    }
}

/// Una molécula de la hoja con su nombre.
struct Named {
    atoms: BTreeSet<AtomId>,
    report: Report,
    spans: Vec<Span>,
}

/// Un trozo de un nombre: de qué molécula y por dónde se llega a él.
type Piece = (usize, Vec<usize>);
/// El número de un átomo y su nivel.
type Numbers = BTreeMap<AtomId, (String, usize)>;
type Key = (u64, (u64, u64, u64));

#[derive(Default)]
pub struct Guide {
    pub on: bool,
    pub mode: Mode,
    key: Option<Key>,
    job: Option<Cancel>,
    names: Vec<Named>,
    /// El trozo que se ha pulsado en el nombre: sigue resaltado hasta que se pulsa otra vez.
    pinned: Option<Piece>,
    /// El que está bajo el ratón.
    hover: Option<Piece>,
    /// Los átomos que se van marcando en la numeración propia, en su orden.
    order: Vec<AtomId>,
    first: usize,
    suffix: String,
    drawn: Option<(u64, Arc<Vec<Node>>)>,
}

/// Lo que el lienzo pinta de más.
#[derive(Default)]
pub struct Shown {
    pub nodes: Arc<Vec<Node>>,
    pub marks: Vec<Mark>,
    /// Cambia si cambia algo de lo que se ve.
    pub stamp: u64,
    /// Los números del documento se quitan de la vista mientras se ven éstos.
    pub instead: bool,
    /// Lo que se pulsa es un átomo que numerar, no una orden para el editor.
    pub picking: bool,
}

/// Un trozo que la norma no numera aunque por dentro tenga forma (P-29.6.2.3).
fn unnumbered(part: &Part) -> bool {
    part.text == "tert-butyl"
}

fn gather(part: &Part, level: usize, last: usize, out: &mut Numbers) {
    if level > last || unnumbered(part) {
        return;
    }
    for (atom, label) in &part.atoms {
        out.entry(*atom).or_insert_with(|| (label.clone(), level));
    }
    part.parts.iter().for_each(|one| gather(one, level + 1, last, out));
}

impl Guide {
    /// Los números que se ven ahora.
    pub fn numbers(&self, document: &Document, look: &Look) -> Numbers {
        let mut out = Numbers::new();
        match self.mode {
            Mode::Atoms => {
                out.extend(document.numbers().atoms.into_iter().map(|(id, n)| (id, (n.to_string(), 0))));
            }
            Mode::Parent | Mode::Levels => {
                let deep = if look.depth == 0 { usize::MAX } else { look.depth - 1 };
                let last = if self.mode == Mode::Parent { 0 } else { deep };
                for root in self.names.iter().filter_map(|one| one.report.parts.as_ref()) {
                    gather(root, 0, last, &mut out);
                }
            }
            Mode::Custom => {
                let value = |at: usize| (format!("{}{}", self.first.max(1) + at, self.suffix), 0);
                out.extend(self.order.iter().enumerate().map(|(at, id)| (*id, value(at))));
            }
        }
        out.retain(|id, _| document.graph().atom(*id).is_some());
        out
    }

    /// Los nombres que se están leyendo, uno por molécula.
    pub fn read(&self) -> impl Iterator<Item = &Report> {
        self.names.iter().map(|one| &one.report)
    }

    /// El nombre, si sólo hay una molécula y lo tiene.
    fn only_name(&self) -> Option<&str> {
        match &self.names[..] {
            [one] => one.report.name.as_ref().map(|name| name.text.as_str()),
            _ => None,
        }
    }

    pub fn is_picking(&self) -> bool {
        self.on && self.mode == Mode::Custom
    }

    fn part(&self, piece: &Piece) -> Option<&Part> {
        self.names.get(piece.0)?.report.parts.as_ref()?.at_path(&piece.1)
    }

    /// El trozo más de dentro que cuenta todos estos átomos.
    fn holding(&self, atoms: &BTreeSet<AtomId>) -> Option<Piece> {
        if atoms.is_empty() || !matches!(self.mode, Mode::Parent | Mode::Levels) {
            return None;
        }
        let index = self.names.iter().position(|one| atoms.is_subset(&one.atoms))?;
        let root = self.names[index].report.parts.as_ref()?;
        let spans = self.names[index].spans.iter();
        let holds = |span: &&Span| root.at_path(&span.path).is_some_and(|part| atoms.is_subset(&part.covers));
        spans.filter(holds).max_by_key(|span| span.path.len()).map(|span| (index, span.path.clone()))
    }

    /// El trozo que hay que resaltar: el del ratón, el pulsado, o el de los átomos elegidos.
    fn focus(&self, selected: &BTreeSet<AtomId>, over: Option<AtomId>) -> Option<Piece> {
        let over: BTreeSet<AtomId> = over.into_iter().collect();
        self.hover
            .clone()
            .or_else(|| self.holding(&over))
            .or_else(|| self.pinned.clone())
            .or_else(|| self.holding(selected))
    }

    fn forget(&mut self) {
        if let Some(job) = self.job.take() {
            job.cancel();
        }
        (self.key, self.pinned, self.hover, self.drawn) = (None, None, None, None);
        self.names.clear();
    }
}

impl App {
    /// Enciende una numeración, o la apaga si ya era la que se veía.
    pub fn toggle_guide(&mut self, mode: Mode) {
        if self.guide.on && self.guide.mode == mode {
            self.hide_guide();
            return;
        }
        self.guide.forget();
        self.guide.order.clear();
        (self.guide.on, self.guide.mode) = (true, mode);
        self.guide.first = 1;
        self.guide.suffix.clear();
        self.show_panel(crate::prefs::Panel::Analysis);
    }

    /// El trozo que hay que resaltar en el dibujo y en el nombre.
    fn guide_focus(&self) -> Option<Piece> {
        let tab = self.tab()?;
        let editor = &tab.editor;
        let over = match editor.hovered() {
            Some(ObjectRef::Atom(id)) if tab.canvas.pointed => Some(id),
            _ => None,
        };
        self.guide.focus(&editor.selection.atoms, over)
    }

    /// Qué parte del nombre está resaltada ahora.
    pub fn guide_lit(&self) -> Option<&str> {
        self.guide.part(&self.guide_focus()?).map(|part| part.text.as_str())
    }

    pub fn hide_guide(&mut self) {
        self.guide.forget();
        self.guide.order.clear();
        self.guide.on = false;
    }

    /// Nombra cada molécula de la hoja si la numeración a la vista sale del nombre. Lo de un dibujo que
    /// ya no es éste se borra en el acto: mejor sin números que con los de otra molécula.
    pub(crate) fn update_guide(&mut self) {
        if !self.guide.on {
            return;
        }
        let Some(tab) = self.tab() else { return };
        let key = (tab.id, tab.editor.document.revisions().drawing());
        if self.guide.key == Some(key) {
            return;
        }
        let same_sheet = self.guide.key.is_some_and(|old| old.0 == key.0);
        let here: BTreeSet<AtomId> = tab.editor.document.graph().atoms().map(|atom| atom.id).collect();
        let busy = tab.editor.is_busy();
        self.guide.forget();
        if !same_sheet {
            self.guide.order.clear();
        }
        self.guide.order.retain(|id| here.contains(id));
        if busy && self.guide.mode != Mode::Custom {
            return;
        }
        self.guide.key = Some(key);
        if !matches!(self.guide.mode, Mode::Parent | Mode::Levels) {
            return;
        }
        let Some(tab) = self.tab() else { return };
        let molecules = crate::numbering::molecules(tab.editor.document.graph(), &Default::default());
        if molecules.is_empty() {
            return;
        }
        let job = self.work(
            "Numerando por el nombre",
            move |service, cancel| {
                let mut out = Vec::new();
                for molecule in molecules {
                    let Ok(report) = naming::describe(service, &molecule, cancel) else { continue };
                    let spans = match (&report.name, &report.parts) {
                        (Some(name), Some(root)) => root.spans(&name.text),
                        _ => Vec::new(),
                    };
                    let atoms = molecule.atoms().map(|atom| atom.id).collect();
                    out.push(Named { atoms, report, spans });
                }
                out
            },
            move |app, names| {
                if app.guide.key == Some(key) {
                    app.guide.job = None;
                    app.guide.names = names;
                }
            },
        );
        self.guide.job = Some(job);
    }

    /// Lo que el lienzo tiene que pintar encima en este fotograma.
    pub(crate) fn guide_shown(&mut self) -> Shown {
        self.update_guide();
        let look = self.prefs.numbers.clone();
        // Con el panel cerrado no hay nombre que señalar.
        if !self.prefs.inspector || self.prefs.panel != crate::prefs::Panel::Analysis {
            self.guide.hover = None;
        }
        let Some(tab) = self.tabs.get(self.active).filter(|_| self.guide.on) else { return Shown::default() };
        let (document, view) = (&tab.editor.document, tab.editor.view);
        let numbers = self.guide.numbers(document, &look);
        let mut hash = DefaultHasher::new();
        (tab.id, document.revisions().content, &numbers, self.guide.mode).hash(&mut hash);
        (look.size.to_bits(), look.gap.to_bits(), look.plain, &look.colors).hash(&mut hash);
        let stamp = hash.finish() | 1;
        let nodes = match &self.guide.drawn {
            Some((old, nodes)) if *old == stamp => nodes.clone(),
            _ => {
                let tags: Vec<(AtomId, String, Color)> = numbers
                    .iter()
                    .map(|(id, (text, level))| (*id, text.clone(), look.color(*level)))
                    .collect();
                Arc::new(chemuson_render::numbering::nodes(document, &tags, look.size, look.gap))
            }
        };
        let focus = self.guide_focus();
        let mut marks = Vec::new();
        if let Some(part) = focus.as_ref().and_then(|piece| self.guide.part(piece)) {
            let graph = document.graph();
            let at = |id: AtomId| graph.atom(id).map(|atom| view.to_screen(Point::new(atom.x, atom.y)));
            for id in &part.covers {
                let Some(center) = at(*id) else { continue };
                marks.push(Mark::Disc { center, radius: (9.5 * view.scale).max(4.0), tint: Tint::Hover });
            }
            for bond in graph.bonds() {
                if part.covers.contains(&bond.a1_id) && part.covers.contains(&bond.a2_id) {
                    let (Some(from), Some(to)) = (at(bond.a1_id), at(bond.a2_id)) else { continue };
                    marks.push(Mark::Band {
                        from,
                        to,
                        width: (12.0 * view.scale).max(5.0),
                        tint: Tint::Hover,
                    });
                }
            }
        }
        self.guide.drawn = Some((stamp, nodes.clone()));
        Shown { nodes, marks, stamp, instead: true, picking: self.guide.is_picking() }
    }

    /// Una pulsación mientras se numera a mano: pone el siguiente número, y sobre un átomo que ya lo
    /// tiene se lo quita.
    pub(crate) fn pick_number(&mut self, at: Point) {
        let Some(tab) = self.tab() else { return };
        let reach = (12.0 / tab.editor.view.scale).max(8.0);
        let atoms = tab.editor.document.graph().atoms();
        let near = atoms
            .map(|atom| (Point::new(atom.x, atom.y).distance(at), atom.id))
            .filter(|(far, _)| *far <= reach)
            .min_by(|a, b| a.0.total_cmp(&b.0));
        let Some((_, id)) = near else { return };
        match self.guide.order.iter().position(|one| *one == id) {
            Some(place) => _ = self.guide.order.remove(place),
            None => self.guide.order.push(id),
        }
    }

    /// Las teclas de la numeración a mano: Intro la fija, Retroceso quita el último, Escape lo deja.
    pub(crate) fn pick_keys(&mut self, ui: &Ui) {
        use egui::{Key, Modifiers};
        if !self.guide.is_picking() {
            return;
        }
        let pressed = |key| ui.ctx().input_mut(|i| i.consume_key(Modifiers::NONE, key));
        if pressed(Key::Escape) {
            self.hide_guide();
            self.say("Numeración propia cancelada: el dibujo sigue como estaba");
        } else if pressed(Key::Backspace) {
            self.guide.order.pop();
        } else if pressed(Key::Enter) {
            self.fix_guide();
        }
    }

    /// Escribe en el documento lo que se ve, en un solo paso del historial, y quita lo de encima.
    pub fn fix_guide(&mut self) {
        if !self.guide.on {
            return;
        }
        self.update_guide();
        let look = self.prefs.numbers.clone();
        let Some(tab) = self.tab() else { return };
        let document = &tab.editor.document;
        let numbers = self.guide.numbers(document, &look);
        if numbers.is_empty() {
            let waiting = self.guide.job.is_some();
            self.say(if waiting {
                "Todavía se está buscando el nombre"
            } else {
                "No hay números que fijar"
            });
            return;
        }
        let mode = self.guide.mode;
        let count = numbers.len();
        // Lo escrito en otras moléculas de la hoja no se toca; en las que se numeran, se cambia entero.
        let mut all = document.atom_numbers().clone();
        for id in numbers.keys() {
            if all.contains_key(id) || !all.is_empty() {
                let whole = document.graph().component(*id);
                all.retain(|atom, _| !whole.contains(atom));
            }
        }
        let levels: BTreeMap<AtomId, u8> = match mode {
            Mode::Custom | Mode::Atoms => BTreeMap::new(),
            _ => numbers.iter().map(|(id, (_, level))| (*id, (*level).min(255) as u8)).collect(),
        };
        all.extend(numbers.into_iter().map(|(id, (text, _))| (id, text)));
        let both = document.settings().numbering.structures();
        let shown = if both { Numbering::Both } else { Numbering::Atoms };
        self.change(move |document, _| {
            document.begin("Fijar la numeración");
            if mode == Mode::Atoms {
                document.set_atom_numbers(BTreeMap::new());
            } else {
                document.set_name_numbers(all, &levels);
            }
            document.edit_settings(|settings| {
                settings.numbering = shown;
                (settings.number_size, settings.number_gap) = (look.size, look.gap);
                settings.number_colors = if look.plain { Vec::new() } else { look.colors.clone() };
            });
            document.commit();
        });
        self.hide_guide();
        self.say(format!(
            "{} en el dibujo: se guardan, se exportan y se deshacen con él",
            if count == 1 { "1 número fijado".into() } else { format!("{count} números fijados") }
        ));
    }
}

/// El nombre de la sección «Nombre», por trozos, si es el mismo que se está numerando.
pub(crate) fn stands_for(app: &mut App, ui: &mut Ui, text: &str) -> bool {
    if !app.guide.on || app.guide.only_name() != Some(text) {
        return false;
    }
    let focus = app.guide_focus();
    name(app, ui, 0, focus.as_ref());
    if ui.button("Copiar el nombre").clicked() {
        app.copy_text(text.to_owned());
        app.say("Nombre: copiado");
    }
    true
}

/// El nombre con cada trozo de su color. Pasar por encima resalta sus átomos; pulsarlo lo deja fijo.
fn name(app: &mut App, ui: &mut Ui, index: usize, focus: Option<&Piece>) {
    let (p, look) = (app.palette, app.prefs.numbers.clone());
    let one = &app.guide.names[index];
    let Some(shown) = one.report.name.as_ref() else {
        let why = one.report.why.clone().unwrap_or_default();
        let text = format!("Sin nombre, y por eso sin números: {why}.");
        ui.label(egui::RichText::new(text).size(11.5).color(p.faint));
        return;
    };
    let text = shown.text.clone();
    let spans = one.spans.clone();
    let deep = if app.guide.mode == Mode::Parent { 1 } else { usize::MAX };
    // De cada letra, el trozo más de dentro que la dice.
    let inner = |at: usize| {
        let over = spans.iter().filter(|one| one.letters.contains(&at) && one.path.len() < deep);
        over.max_by_key(|one| one.path.len())
    };
    let lit = focus.filter(|piece| piece.0 == index);
    let lit =
        lit.and_then(|piece| spans.iter().find(|one| one.path == piece.1)).map(|one| one.letters.clone());
    let mut job = egui::text::LayoutJob::default();
    job.wrap.max_width = ui.available_width() - 8.0;
    job.wrap.break_anywhere = true;
    for (at, letter) in text.char_indices() {
        let level = inner(at).map_or(0, |one| one.path.len());
        let background = match &lit {
            Some(lit) if lit.contains(&at) => p.accent_soft,
            _ => Color32::TRANSPARENT,
        };
        let format = egui::TextFormat {
            font_id: egui::FontId::proportional(13.5),
            color: if look.plain { p.text } else { look.on_panel(level, &p) },
            background,
            ..Default::default()
        };
        job.append(letter.encode_utf8(&mut [0; 4]), 0.0, format);
    }
    let galley = ui.painter().layout_job(job);
    let size = Vec2::new(ui.available_width(), galley.size().y + 8.0);
    let (rect, response) = ui.allocate_exact_size(size, Sense::click());
    response.widget_info(|| {
        egui::WidgetInfo::labeled(egui::Role::Button, true, format!("Partes del nombre: {text}"))
    });
    ui.painter().rect_filled(rect, 5, p.field);
    let start = rect.min + Vec2::new(4.0, 4.0);
    ui.painter().galley(start, galley.clone(), p.text);
    // Cada nombre sólo olvida lo suyo: el ratón puede estar sobre otro.
    if app.guide.hover.as_ref().is_some_and(|piece| piece.0 == index) {
        app.guide.hover = None;
    }
    let pointed = response.hover_pos().and_then(|at| {
        let letter = galley.cursor_from_pos(at - start).index;
        let at = text.char_indices().nth(usize::from(letter)).map(|(at, _)| at)?;
        inner(at).map(|one| (index, one.path.clone()))
    });
    if let Some(piece) = pointed {
        if response.clicked() {
            let again = app.guide.pinned.as_ref() == Some(&piece);
            app.guide.pinned = (!again).then(|| piece.clone());
        }
        app.guide.hover = Some(piece);
    }
    if response.on_hover_cursor(egui::CursorIcon::PointingHand).hovered() {
        ui.ctx().request_repaint();
    }
}

/// La sección del panel de análisis.
pub fn show(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    section(ui, &p, "NUMERACIÓN A LA VISTA");
    let now = app.guide.on.then_some(app.guide.mode);
    let options = [
        (None, "No", "Sin numeración a la vista"),
        (Some(Mode::Atoms), "Átomos", "Un número por átomo, por posición: no es la del nombre"),
        (Some(Mode::Parent), "Nombre", "Los localizadores del progenitor"),
        (Some(Mode::Levels), "Niveles", "Cada trozo del nombre con su numeración"),
        (Some(Mode::Custom), "Propia", "Pulsa los átomos en el orden que quieras"),
    ];
    if let Some(chosen) = segmented(ui, &p, &options, Some(now)) {
        match chosen {
            Some(mode) if now != chosen => app.toggle_guide(mode),
            Some(_) => {}
            None => app.hide_guide(),
        }
    }
    let stale = app.tab().map_or(0, |tab| tab.editor.document.stale_numbers().len());
    if stale > 0 {
        ui.add_space(4.0);
        let text = "Los números fijados eran de la estructura de antes y no se enseñan. Vuelve a fijarlos.";
        ui.label(egui::RichText::new(text).size(11.5).color(p.warning));
    }
    if !app.guide.on {
        return;
    }
    ui.add_space(6.0);
    let soft = |text: &str| egui::RichText::new(text.to_owned()).size(12.0).color(p.soft);
    match app.guide.mode {
        Mode::Atoms => {
            ui.label(soft("De izquierda a derecha y de abajo arriba. No son los localizadores del nombre."));
        }
        Mode::Parent | Mode::Levels => {
            if app.guide.job.is_some() {
                ui.label(soft("Buscando el nombre…"));
            }
            let focus = app.guide_focus();
            // El de la única molécula ya se ve arriba, en «Nombre».
            let listed = if app.guide.only_name().is_some() { 0 } else { app.guide.names.len().min(6) };
            for index in 0..listed {
                name(app, ui, index, focus.as_ref());
                ui.add_space(4.0);
            }
            if app.guide.names.iter().any(|one| one.report.name.is_some()) {
                let help = "Señala una parte del nombre para ver sus átomos, o un átomo para ver su parte.";
                ui.label(egui::RichText::new(help).size(11.5).color(p.faint));
            }
            if app.guide.mode == Mode::Levels {
                row(ui, &p, "Se ven", |ui| {
                    let depths = [
                        (0, "Todo", "Todos los niveles"),
                        (1, "1", "Sólo el progenitor"),
                        (2, "2", "Hasta lo que cuelga del progenitor"),
                        (3, "3", "Un nivel más adentro"),
                    ];
                    let depth = app.prefs.numbers.depth;
                    if let Some(depth) = segmented(ui, &p, &depths, Some(depth)) {
                        app.prefs.numbers.depth = depth;
                    }
                });
            }
        }
        Mode::Custom => {
            ui.label(soft(
                "Pulsa los átomos uno tras otro. Pulsar uno numerado le quita el número y corre los siguientes.",
            ));
            let edit = |ui: &mut Ui, app: &mut App| {
                let first = egui::DragValue::new(&mut app.guide.first).range(1..=9999);
                ui.add(first).on_hover_text("El primer número");
                let suffix = egui::TextEdit::singleline(&mut app.guide.suffix).desired_width(40.0);
                ui.add(suffix.char_limit(4)).on_hover_text("Lo que va detrás: ' o a");
            };
            row(ui, &p, "Empieza en", |ui| edit(ui, app));
            ui.horizontal(|ui| {
                let any = !app.guide.order.is_empty();
                if ui.add_enabled(any, egui::Button::new("Quitar el último")).clicked() {
                    app.guide.order.pop();
                }
                if ui.button("Cancelar").clicked() {
                    app.hide_guide();
                }
            });
        }
    }
    appearance(app, ui);
    ui.add_space(4.0);
    let fix = ui.button("Fijar en el dibujo").on_hover_text(
        "Escribe estos números en el documento: se guardan, se exportan y se copian. Mientras no se fijan, sólo se ven aquí.",
    );
    if fix.clicked() {
        app.fix_guide();
    }
}

fn appearance(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let title = egui::RichText::new("Aspecto de los números").size(12.5).color(p.soft);
    egui::CollapsingHeader::new(title).id_salt("aspecto de los números").show(ui, |ui| {
        let look = &mut app.prefs.numbers;
        row(ui, &p, "Tamaño", |ui| {
            ui.add(egui::DragValue::new(&mut look.size).range(4.0..=18.0).speed(0.1).suffix(" pt"));
        });
        row(ui, &p, "Separación", |ui| {
            ui.add(egui::DragValue::new(&mut look.gap).range(0.0..=20.0).speed(0.1).suffix(" px"));
        });
        ui.checkbox(&mut look.plain, "Todos en negro");
        if !look.plain {
            row(ui, &p, "Por nivel", |ui| {
                ui.spacing_mut().item_spacing.x = 3.0;
                for color in &mut look.colors {
                    let c = Color::parse(color).unwrap_or(INK);
                    let mut rgb = [c.r, c.g, c.b];
                    if ui.color_edit_button_srgb(&mut rgb).changed() {
                        *color = format!("#{:02x}{:02x}{:02x}", rgb[0], rgb[1], rgb[2]);
                    }
                }
            });
        }
        if ui.button("Como al principio").clicked() {
            *look = Look { depth: look.depth, ..Look::default() };
        }
    });
}
