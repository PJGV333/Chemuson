//! Estado del editor de un documento y tratamiento de ratón y teclado.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use chemuson_document::graph::ValenceIssue;
use chemuson_document::{
    Annotation, AnnotationId, AnnotationKind, AtomId, BondId, BondStyle, Document, Fragment, Point, Rect,
    RichText, Selection,
};
use chemuson_render::diagram::{self, Spin};
use chemuson_render::raster::View;
use chemuson_render::{annotations, plate, ObjectRef, Scene};

use crate::angles::{self, closest_on_segment, endpoint, point_to_segment};
use crate::configuration::{stacked, Configuration};
use crate::placement::{self, nearest_atom, position, ATOM_RADIUS};
use crate::text_edit::{Motion, TextEdit};
use crate::tool::{ChargeMode, DrawOptions, Placement, Tool};
use crate::{drawing, insert, transform};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Modifiers {
    pub shift: bool,
    pub ctrl: bool,
    pub alt: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Button {
    Left,
    Middle,
    Right,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Key {
    Left,
    Right,
    Up,
    Down,
    Home,
    End,
    Delete,
    Backspace,
    Enter,
    Escape,
    Space,
    Digit(u8),
}

/// Lo que el editor pide a la interfaz.
#[derive(Clone, Debug, PartialEq)]
pub enum Request {
    Menu(Point),
    /// Editar la etiqueta de un átomo, con un texto inicial.
    Label {
        atom: AtomId,
        text: String,
    },
    BondLength(BondId),
    Status(String),
    ToolChanged,
}

const DRAG: f64 = 4.0;
const HANDLE: f64 = 9.0;
pub const ROTATE_OFFSET: f64 = 26.0;
pub const BOX_MARGIN: f64 = 8.0;
pub const MIN_SCALE: f64 = 0.05;
pub const MAX_SCALE: f64 = 16.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Handle {
    Rotate,
    /// Esquina: 0 arriba izquierda y sigue en sentido horario.
    Corner(usize),
    /// Ancho de línea de un texto.
    TextWidth,
    ArrowStart,
    ArrowEnd,
    ArrowCurve,
}

#[derive(Clone, Debug)]
pub(crate) enum Gesture {
    None,
    Pan(Point),
    Marquee {
        start: Point,
        now: Point,
        path: Vec<Point>,
        lasso: bool,
        base: Selection,
    },
    Move {
        start: Point,
        moved: bool,
    },
    Rotate {
        center: Point,
        from: f64,
        turned: f64,
    },
    Scale {
        anchor: Point,
        reach: f64,
        factor: f64,
    },
    TextWidth(AnnotationId),
    ArrowPoint {
        id: AnnotationId,
        handle: Handle,
    },
    Tilt {
        center: Point,
        start: Point,
        atoms: BTreeMap<AtomId, Point>,
        angles: (f64, f64),
    },
    Bond {
        anchor: Option<AtomId>,
        start: Point,
        press: Point,
        dragged: bool,
    },
    /// Curvatura de un enlace flexible recién colocado.
    Flex {
        bond: BondId,
    },
    Ring {
        atom: Option<AtomId>,
        bond: Option<BondId>,
        start: Point,
    },
    Chain {
        anchor: Option<AtomId>,
        start: Point,
        count: usize,
    },
    /// `end` es fijo mientras se ajusta la curva.
    Arrow {
        start: Point,
        press: Point,
        dragged: bool,
        end: Option<Point>,
    },
    Bracket {
        start: Point,
    },
    Orbital {
        start: Point,
        press: Point,
    },
    Erase,
    PlateMark {
        id: AnnotationId,
        lane: usize,
        index: usize,
    },
    SelectText,
}

/// Parejas de átomos dibujados uno encima de otro.
type Stacked = BTreeSet<(AtomId, AtomId)>;

const STACKED: &str = "Hay átomos uno encima de otro: al copiar o analizar se leerán como uno solo";

pub struct Editor {
    pub document: Document,
    pub selection: Selection,
    pub options: DrawOptions,
    pub view: View,
    /// Tamaño visible, en puntos de pantalla.
    pub size: (f64, f64),
    tool: Tool,
    pub(crate) gesture: Gesture,
    pub(crate) hover: Option<ObjectRef>,
    pointer: Point,
    pub(crate) text: Option<TextEdit>,
    /// Diagrama de energía y caja que reciben las teclas.
    pub(crate) slot: Option<(AnnotationId, usize)>,
    pub pivot: Option<AtomId>,
    last_bond: Option<(f64, f64)>,
    /// La configuración que había al empezar a mover, girar, agrandar o inclinar, y qué átomos
    /// estaban ya uno encima de otro.
    before: Option<(Configuration, Stacked)>,
    space: bool,
    requests: Vec<Request>,
    scene: Option<(u64, Arc<Scene>)>,
    issues: Option<(u64, Arc<Vec<ValenceIssue>>)>,
    pub show_issues: bool,
}

impl Editor {
    pub fn new(document: Document) -> Editor {
        let paper = (document.settings().paper_width, document.settings().paper_height);
        let mut editor = Editor {
            document,
            selection: Selection::default(),
            options: DrawOptions::default(),
            view: View { origin: Point::new(0.0, 0.0), scale: 1.0 },
            size: (paper.0, paper.1),
            tool: Tool::Select,
            gesture: Gesture::None,
            hover: None,
            pointer: Point::default(),
            text: None,
            slot: None,
            pivot: None,
            last_bond: None,
            before: None,
            space: false,
            requests: Vec::new(),
            scene: None,
            issues: None,
            show_issues: true,
        };
        editor.fit(1.0);
        editor
    }

    // --- Consulta ------------------------------------------------------

    pub fn tool(&self) -> &Tool {
        &self.tool
    }
    pub fn text_edit(&self) -> Option<&TextEdit> {
        self.text.as_ref()
    }
    /// Hay un gesto a medias; el documento puede contener una vista previa.
    pub fn is_busy(&self) -> bool {
        !matches!(self.gesture, Gesture::None | Gesture::Pan(_)) || self.document.is_open()
    }
    pub fn is_editing_text(&self) -> bool {
        self.text.is_some()
    }
    pub fn pointer(&self) -> Point {
        self.pointer
    }
    pub fn hovered(&self) -> Option<ObjectRef> {
        self.hover
    }
    pub fn take_requests(&mut self) -> Vec<Request> {
        std::mem::take(&mut self.requests)
    }
    pub fn status(&mut self, text: impl Into<String>) {
        self.requests.push(Request::Status(text.into()));
    }

    /// Olvida lo ya dibujado: hace falta al cambiar el aspecto del trazo,
    /// que no es una revisión del documento y no se nota sola.
    pub fn invalidate_scene(&mut self) {
        self.scene = None;
    }

    pub fn scene(&mut self) -> Arc<Scene> {
        let revision = self.document.revisions().content;
        if let Some((built, scene)) = &self.scene {
            if *built == revision {
                return scene.clone();
            }
        }
        let scene = Arc::new(chemuson_render::build(&self.document));
        self.scene = Some((revision, scene.clone()));
        scene
    }

    pub fn issues(&mut self) -> Arc<Vec<ValenceIssue>> {
        let revision = self.document.revisions().topology;
        if let Some((built, issues)) = &self.issues {
            if *built == revision {
                return issues.clone();
            }
        }
        let issues = Arc::new(self.document.graph().valence_issues());
        self.issues = Some((revision, issues.clone()));
        issues
    }

    // --- Vista ---------------------------------------------------------

    /// Encaja la página en la ventana, sin ampliar por encima de `max`.
    pub fn fit(&mut self, max: f64) {
        let s = self.document.settings();
        let page = Rect::new(0.0, 0.0, s.paper_width, s.paper_height);
        let content = self.scene().bounds().unwrap_or(page);
        self.show(page.union(content), 24.0, max);
    }

    pub fn show(&mut self, area: Rect, margin: f64, max: f64) {
        let (w, h) = self.size;
        let fit = ((w - 2.0 * margin) / area.w.max(1.0)).min((h - 2.0 * margin) / area.h.max(1.0));
        let scale = fit.min(max).clamp(MIN_SCALE, MAX_SCALE);
        let c = area.center();
        self.view = View { origin: Point::new(c.x - w / scale / 2.0, c.y - h / scale / 2.0), scale };
    }

    /// Cambia el aumento dejando quieto el punto de pantalla `at`.
    pub fn zoom_at(&mut self, at: Point, scale: f64) {
        let fixed = self.view.to_scene(at);
        let scale = scale.clamp(MIN_SCALE, MAX_SCALE);
        self.view = View { origin: Point::new(fixed.x - at.x / scale, fixed.y - at.y / scale), scale };
    }

    pub fn zoom(&mut self, factor: f64) {
        self.zoom_at(Point::new(self.size.0 / 2.0, self.size.1 / 2.0), self.view.scale * factor);
    }

    pub fn pan(&mut self, dx: f64, dy: f64) {
        self.view.origin.x -= dx / self.view.scale;
        self.view.origin.y -= dy / self.view.scale;
    }

    /// Conserva el centro visible al cambiar el tamaño de la ventana.
    pub fn resize(&mut self, width: f64, height: f64) {
        if (width, height) != self.size && width > 0.0 && height > 0.0 {
            self.view.origin.x += (self.size.0 - width) / 2.0 / self.view.scale;
            self.view.origin.y += (self.size.1 - height) / 2.0 / self.view.scale;
            self.size = (width, height);
        }
    }

    fn visible_center(&self) -> Point {
        self.view.to_scene(Point::new(self.size.0 / 2.0, self.size.1 / 2.0))
    }

    /// Punto en el que se inserta lo que no viene con posición propia.
    pub fn insertion_point(&self) -> Point {
        let s = self.document.settings();
        let c = self.visible_center();
        Point::new(c.x.clamp(0.0, s.paper_width), c.y.clamp(0.0, s.paper_height))
    }

    // --- Selección -----------------------------------------------------

    /// Prepara la selección para copiarla o transformarla después de un cambio.
    pub fn select(&mut self, mut selection: Selection) {
        selection.retain_existing(&self.document);
        self.selection = selection;
        self.slot = None;
    }

    pub fn select_all(&mut self) {
        if let Some(edit) = &mut self.text {
            edit.select_all();
        } else {
            self.finish();
            self.select(Selection::all(&self.document));
            self.use_selection_tool();
        }
    }

    /// Marca las moléculas completas de lo seleccionado.
    pub fn select_molecules(&mut self) {
        let graph = self.document.graph();
        let mut atoms = BTreeSet::new();
        for id in self.selection.covered_atoms(graph) {
            if !atoms.contains(&id) {
                atoms.extend(graph.component(id));
            }
        }
        self.selection.atoms = atoms;
        self.selection.close_bonds(graph);
    }

    fn use_selection_tool(&mut self) {
        if !self.tool.is_selection() || self.tool == Tool::Tilt {
            self.tool = Tool::Select;
            self.requests.push(Request::ToolChanged);
        }
    }

    pub fn is_selected(&self, object: ObjectRef) -> bool {
        match object {
            ObjectRef::Atom(id) => self.selection.atoms.contains(&id),
            ObjectRef::Bond(id) => self.selection.bonds.contains(&id),
            ObjectRef::Annotation(id) => self.selection.annotations.contains(&id),
            ObjectRef::Ring(_) | ObjectRef::Number(_) => false,
        }
    }

    fn toggle(&mut self, object: ObjectRef, on: bool) {
        fn put<T: Ord>(set: &mut BTreeSet<T>, id: T, on: bool) {
            if on {
                set.insert(id);
            } else {
                set.remove(&id);
            }
        }
        match object {
            ObjectRef::Atom(id) => put(&mut self.selection.atoms, id, on),
            ObjectRef::Bond(id) => put(&mut self.selection.bonds, id, on),
            ObjectRef::Annotation(id) => put(&mut self.selection.annotations, id, on),
            ObjectRef::Ring(_) | ObjectRef::Number(_) => {}
        }
    }

    /// Rectángulo que rodea la selección, con sus etiquetas.
    pub fn selection_bounds(&mut self) -> Option<Rect> {
        if self.selection.is_empty() {
            return None;
        }
        let ink = {
            let scene = self.scene();
            let atoms = self.selection.covered_atoms(self.document.graph());
            scene
                .nodes
                .iter()
                .filter(|node| match node.object {
                    ObjectRef::Atom(id) => atoms.contains(&id),
                    other => self.is_selected(other),
                })
                .map(|node| node.bounds)
                .reduce(Rect::union)
        };
        match (ink, transform::skeleton_bounds(&self.document, &self.selection)) {
            (Some(a), Some(b)) => Some(a.union(b)),
            (a, b) => a.or(b),
        }
    }

    /// Flecha o texto seleccionado en solitario.
    pub(crate) fn single(&self) -> Option<&Annotation> {
        let only = self.selection.len() == 1;
        self.selection.annotations.first().filter(|_| only).and_then(|id| self.document.annotation(*id))
    }

    /// Asas de la selección, en coordenadas de pantalla.
    pub fn handles(&mut self) -> Vec<(Handle, Point)> {
        if !self.tool.is_selection() || self.text.is_some() || self.slot.is_some() {
            return Vec::new();
        }
        if let Some(AnnotationKind::Arrow(arrow)) = self.single().map(|a| &a.kind) {
            let mut handles = vec![(Handle::ArrowStart, arrow.start), (Handle::ArrowEnd, arrow.end)];
            if annotations::is_curved(arrow) {
                let c = annotations::curve_control(arrow);
                let middle = Point::new(
                    (arrow.start.x + 2.0 * c.x + arrow.end.x) / 4.0,
                    (arrow.start.y + 2.0 * c.y + arrow.end.y) / 4.0,
                );
                handles.push((Handle::ArrowCurve, middle));
            }
            return handles.into_iter().map(|(h, p)| (h, self.view.to_screen(p))).collect();
        }
        let many =
            self.selection.covered_atoms(self.document.graph()).len() + self.selection.annotations.len();
        if many == 0 || (many == 1 && self.selection.annotations.is_empty()) {
            return Vec::new();
        }
        let is_text = matches!(self.single().map(|a| &a.kind), Some(AnnotationKind::Text(_)));
        let Some(corners) = self.selection_box() else {
            return Vec::new();
        };
        let mut handles: Vec<(Handle, Point)> =
            corners.iter().enumerate().map(|(i, p)| (Handle::Corner(i), *p)).collect();
        let top = Point::new((corners[0].x + corners[1].x) / 2.0, corners[0].y - ROTATE_OFFSET);
        handles.push((Handle::Rotate, top));
        if is_text {
            let right = Point::new(corners[1].x, (corners[1].y + corners[2].y) / 2.0);
            handles.push((Handle::TextWidth, right));
        }
        handles
    }

    /// Esquinas en pantalla de la caja de selección.
    pub fn selection_box(&mut self) -> Option<[Point; 4]> {
        let bounds = self.selection_bounds()?;
        let a = self.view.to_screen(Point::new(bounds.x, bounds.y));
        let (w, h) = (bounds.w * self.view.scale, bounds.h * self.view.scale);
        Some(Rect::new(a.x, a.y, w, h).grown(BOX_MARGIN).corners())
    }

    // --- Señalar -------------------------------------------------------

    /// Objeto bajo un punto de la escena.
    pub fn object_at(&mut self, p: Point) -> Option<ObjectRef> {
        let scene = self.scene();
        let slack = (6.0 / self.view.scale).min(10.0);
        let graph = self.document.graph();
        let atom_radius =
            (12.0 / self.view.scale).clamp(6.0, ATOM_RADIUS).min(self.document.settings().bond_length * 0.38);
        // Una anotación seleccionada gana a lo que tenga debajo.
        let annotation = |only_selected: bool| {
            scene.nodes.iter().rev().find(|node| match node.object {
                ObjectRef::Annotation(id) => {
                    let selected = self.selection.annotations.contains(&id);
                    (!only_selected || selected)
                        && node.bounds.grown(slack).contains(p)
                        && node.distance(p) <= slack
                }
                _ => false,
            })
        };
        if let Some(node) = annotation(true) {
            return Some(node.object);
        }
        let mut best: Option<(f64, ObjectRef)> = None;
        for atom in graph.atoms() {
            let d = p.distance(Point::new(atom.x, atom.y));
            let reach = if atom.is_coordination_center {
                atom.sphere_radius.unwrap_or(16.0).max(atom_radius)
            } else {
                atom_radius
            };
            if d <= reach && best.as_ref().is_none_or(|b| d < b.0) {
                best = Some((d, ObjectRef::Atom(atom.id)));
            }
        }
        if best.is_none() {
            best = scene
                .nodes
                .iter()
                .filter(|n| matches!(n.object, ObjectRef::Atom(_)) && n.bounds.grown(2.0).contains(p))
                .map(|n| (n.distance(p), n.object))
                .filter(|(d, _)| *d <= 3.0)
                .min_by(|a, b| a.0.total_cmp(&b.0));
        }
        if let Some((_, object)) = best {
            return Some(object);
        }
        let annotation = annotation(false).map(|node| (node.object, node.area.is_some(), node.distance(p)));
        let bond = graph
            .bonds()
            .filter_map(|bond| {
                let (a, b) = (position(graph, bond.a1_id)?, position(graph, bond.a2_id)?);
                let limit = (9.0 / self.view.scale).clamp(4.0, 10.0);
                let d = point_to_segment(p, a, b);
                (d <= limit).then_some((d, bond.id))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0));
        match (annotation, bond) {
            // Un texto o una imagen encima de un enlace es lo que se ve.
            (Some((object, true, _)), Some((d, _))) if d > 3.0 => Some(object),
            (Some((object, false, near)), Some((d, _))) if near < d => Some(object),
            (_, Some((_, id))) => Some(ObjectRef::Bond(id)),
            (Some((object, ..)), None) => Some(object),
            _ => None,
        }
    }

    /// Átomo o enlace bajo el puntero, sin tener en cuenta las anotaciones.
    fn structure_at(&self, p: Point) -> (Option<AtomId>, Option<BondId>) {
        let radius =
            (14.0 / self.view.scale).clamp(6.0, ATOM_RADIUS).min(self.document.settings().bond_length * 0.38);
        if let Some(atom) = nearest_atom(&self.document, p, radius, None) {
            return (Some(atom), None);
        }
        let graph = self.document.graph();
        let bond = graph
            .bonds()
            .filter_map(|b| {
                let d = point_to_segment(p, position(graph, b.a1_id)?, position(graph, b.a2_id)?);
                (d <= (10.0 / self.view.scale).clamp(4.0, 10.0)).then_some((d, b.id))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0));
        (None, bond.map(|b| b.1))
    }

    fn update_hover(&mut self) {
        let p = self.pointer;
        self.hover = match &self.tool {
            _ if self.space || self.text.is_some() => None,
            Tool::Select | Tool::Lasso | Tool::Tilt | Tool::Erase | Tool::Text => self.object_at(p),
            Tool::Bond
            | Tool::Chain
            | Tool::Ring
            | Tool::Atom
            | Tool::Sphere
            | Tool::Charge(_)
            | Tool::Symbol(_)
            | Tool::Wavy
            | Tool::Place(_) => {
                let (atom, bond) = self.structure_at(p);
                atom.map(ObjectRef::Atom).or(bond.map(ObjectRef::Bond))
            }
            Tool::Arrow(_) | Tool::Bracket(_) | Tool::Orbital(_) | Tool::Energy(_) => None,
        };
    }

    // --- Herramientas --------------------------------------------------

    pub fn set_tool(&mut self, tool: Tool) {
        if self.tool == tool {
            return;
        }
        self.finish();
        if self.tool.is_selection() && !tool.is_selection() {
            self.selection = Selection::default();
        }
        self.tool = tool;
        self.last_bond = None;
        self.update_hover();
    }

    /// Termina lo que se esté escribiendo y abandona cualquier gesto.
    pub fn finish(&mut self) {
        self.finish_text();
        self.slot = None;
        self.cancel_gesture();
    }

    fn cancel_gesture(&mut self) -> bool {
        let active = !matches!(self.gesture, Gesture::None);
        self.gesture = Gesture::None;
        if self.text.is_none() && self.document.is_open() {
            self.document.rollback();
            self.selection.retain_existing(&self.document);
        }
        active
    }

    /// Repite un cambio desde el estado anterior al gesto, para que la vista
    /// previa sea el dibujo real y forme un solo paso de deshacer.
    fn preview<T>(&mut self, name: &str, change: impl FnOnce(&mut Document) -> T) -> T {
        if self.document.is_open() {
            self.document.rollback();
        } else {
            let moves = matches!(
                self.gesture,
                Gesture::Move { .. } | Gesture::Rotate { .. } | Gesture::Scale { .. } | Gesture::Tilt { .. }
            );
            self.before = moves.then(|| self.reading());
        }
        self.document.begin(name);
        change(&mut self.document)
    }

    /// Cierra un movimiento. Quien arrastra un átomo al otro lado de un doble enlace puede querer
    /// justo eso: se hace, y se dice. Inclinar sólo promete perspectiva: si cambiaría la molécula, no.
    fn finish_move(&mut self) {
        let before = self.before.take().unwrap_or_default();
        let changed = before.0.changed(&Configuration::of(self.document.graph()));
        if changed > 0 && matches!(self.gesture, Gesture::Tilt { .. }) {
            self.document.rollback();
            return self.status("No se puede inclinar así: el dibujo dejaría de decir su configuración");
        }
        self.commit();
        self.tell_changed(&before);
    }

    fn reading(&self) -> (Configuration, Stacked) {
        (Configuration::of(self.document.graph()), stacked(self.document.graph()))
    }

    /// Dice lo que un cambio de sitio ha hecho con la molécula, si ha hecho algo.
    fn tell_changed(&mut self, before: &(Configuration, Stacked)) {
        let now = self.reading();
        let changed = before.0.changed(&now.0);
        if changed > 0 {
            let what = if changed == 1 { "una configuración" } else { "varias configuraciones" };
            self.status(format!("El dibujo ha cambiado {what} R/S o E/Z. Deshacer la devuelve"));
        } else if !now.1.is_subset(&before.1) {
            self.status(STACKED);
        }
    }

    fn commit(&mut self) -> bool {
        self.document.commit()
    }

    // --- Ratón ---------------------------------------------------------

    pub fn press(&mut self, button: Button, at: Point, keys: Modifiers, clicks: u32) {
        let p = self.view.to_scene(at);
        self.pointer = p;
        if button == Button::Middle || (button == Button::Left && self.space) {
            if !self.is_busy() || self.text.is_some() {
                self.gesture = Gesture::Pan(at);
            }
            return;
        }
        if button == Button::Right {
            self.press_right(at, p, keys);
            return;
        }
        if self.press_text(p, keys, clicks) {
            return;
        }
        if let Gesture::Flex { .. } = self.gesture {
            self.commit();
            self.gesture = Gesture::None;
            return;
        }
        if let Gesture::Arrow { .. } = self.gesture {
            self.press_arrow(p, at, keys);
            return;
        }
        if self.press_slot(p) {
            return;
        }
        self.document.rollback();
        self.gesture = Gesture::None;
        match self.tool.clone() {
            Tool::Select | Tool::Lasso | Tool::Tilt => self.press_select(at, p, keys, clicks),
            tool => self.press_draw(tool, at, p, keys, clicks),
        }
    }

    fn press_right(&mut self, at: Point, p: Point, keys: Modifiers) {
        if self.cancel_gesture() && self.text.is_none() {
            return;
        }
        self.finish_text();
        match self.object_at(p) {
            Some(object) if !self.is_selected(object) => {
                if !(keys.shift || keys.ctrl) {
                    self.select(Selection::default());
                }
                self.toggle(object, true);
            }
            Some(_) => {}
            None if !self.inside_box(at) => self.select(Selection::default()),
            None => {}
        }
        self.requests.push(Request::Menu(at));
    }

    fn inside_box(&mut self, at: Point) -> bool {
        self.selection_box()
            .is_some_and(|c| Rect::new(c[0].x, c[0].y, c[2].x - c[0].x, c[2].y - c[0].y).contains(at))
    }

    fn press_select(&mut self, at: Point, p: Point, keys: Modifiers, clicks: u32) {
        let object = self.object_at(p);
        if clicks == 2 && !keys.ctrl && !keys.shift {
            if let Some(object) = object {
                self.open(object, p);
                return;
            }
        }
        if clicks >= 3 {
            self.select_molecules();
            return;
        }
        if self.tool == Tool::Tilt || (keys.alt && !keys.ctrl && !keys.shift) {
            if self.begin_tilt(at, object) {
                return;
            }
            if self.tool == Tool::Tilt {
                return;
            }
        }
        if let Some((handle, _)) = self
            .handles()
            .into_iter()
            .filter(|(_, h)| h.distance(at) <= HANDLE)
            .min_by(|a, b| a.1.distance(at).total_cmp(&b.1.distance(at)))
        {
            self.begin_handle(handle, p);
            return;
        }
        let additive = keys.shift || keys.ctrl;
        match object {
            Some(object) if additive => {
                let on = !self.is_selected(object);
                self.toggle(object, on);
            }
            Some(object) => {
                if !self.is_selected(object) && !self.joins_selection(object) {
                    self.select(Selection::default());
                }
                self.toggle(object, true);
                if !self.begin_plate_mark(p) {
                    self.gesture = Gesture::Move { start: p, moved: false };
                }
            }
            // Dentro de la caja también se arrastra el conjunto.
            None if !additive && self.inside_box(at) && self.selection.len() > 1 => {
                self.gesture = Gesture::Move { start: p, moved: false };
            }
            None => {
                let base = if additive { self.selection.clone() } else { Selection::default() };
                if !additive {
                    self.select(Selection::default());
                }
                let lasso = self.tool == Tool::Lasso || keys.ctrl;
                self.gesture = Gesture::Marquee { start: p, now: p, path: vec![p], lasso, base };
            }
        }
    }

    /// Un enlace entre átomos seleccionados pertenece al conjunto.
    fn joins_selection(&self, object: ObjectRef) -> bool {
        let ObjectRef::Bond(id) = object else {
            return false;
        };
        self.document.graph().bond(id).is_some_and(|b| {
            self.selection.atoms.contains(&b.a1_id) && self.selection.atoms.contains(&b.a2_id)
        })
    }

    /// Doble clic: editar el objeto.
    pub fn open(&mut self, object: ObjectRef, p: Point) {
        match object {
            ObjectRef::Atom(atom) => {
                self.select(Selection { atoms: BTreeSet::from([atom]), ..Selection::default() });
                self.ask_label(atom, None);
            }
            ObjectRef::Bond(id) => self.requests.push(Request::BondLength(id)),
            ObjectRef::Annotation(id) => match self.document.annotation(id).map(|a| &a.kind) {
                Some(AnnotationKind::Text(_)) => self.edit_text(id, Some(p)),
                Some(AnnotationKind::Energy(_)) => {
                    self.select(Selection { annotations: BTreeSet::from([id]), ..Selection::default() });
                    self.slot = Some((id, 0));
                    if p.x < f64::MAX {
                        self.press_slot(p);
                    }
                }
                _ => {}
            },
            ObjectRef::Ring(_) | ObjectRef::Number(_) => {}
        }
    }

    pub fn ask_label(&mut self, atom: AtomId, text: Option<String>) {
        if let Some(current) = self.document.graph().atom(atom) {
            let text = text.unwrap_or_else(|| crate::labels::editable(current));
            self.requests.push(Request::Label { atom, text });
        }
    }

    fn begin_handle(&mut self, handle: Handle, p: Point) {
        let Some(bounds) = self.selection_bounds() else {
            return;
        };
        self.gesture = match handle {
            Handle::Rotate => {
                let center = bounds.center();
                Gesture::Rotate { center, from: angles::direction(center, p), turned: 0.0 }
            }
            Handle::Corner(i) => {
                let anchor = bounds.corners()[(i + 2) % 4];
                Gesture::Scale { anchor, reach: anchor.distance(p).max(1e-3), factor: 1.0 }
            }
            Handle::TextWidth => match self.single() {
                Some(Annotation { id, kind: AnnotationKind::Text(_), .. }) => Gesture::TextWidth(*id),
                _ => return,
            },
            Handle::ArrowStart | Handle::ArrowEnd | Handle::ArrowCurve => match self.single() {
                Some(annotation) => Gesture::ArrowPoint { id: annotation.id, handle },
                None => return,
            },
        };
    }

    fn begin_tilt(&mut self, at: Point, object: Option<ObjectRef>) -> bool {
        let graph = self.document.graph();
        let mut atoms = self.selection.covered_atoms(graph);
        if atoms.is_empty() {
            atoms = match object {
                Some(ObjectRef::Atom(id)) => graph.component(id),
                Some(ObjectRef::Bond(id)) => {
                    graph.bond(id).map(|b| graph.component(b.a1_id)).unwrap_or_default()
                }
                _ => return false,
            };
        }
        let atoms: BTreeMap<AtomId, Point> =
            atoms.into_iter().filter_map(|id| Some((id, position(graph, id)?))).collect();
        let Some(bounds) = Rect::from_points(atoms.values().copied()) else {
            return false;
        };
        self.gesture = Gesture::Tilt { center: bounds.center(), start: at, atoms, angles: (0.0, 0.0) };
        true
    }

    fn begin_plate_mark(&mut self, p: Point) -> bool {
        let Some(Annotation { id, kind: AnnotationKind::Plate(value), .. }) = self.single() else {
            return false;
        };
        let Some(rect) = chemuson_document::payload_rect(value) else {
            return false;
        };
        let local = Point::new(p.x - rect.x, p.y - rect.y);
        let hit = plate::marks(value).into_iter().rev().find(|m| {
            (local.x - m.center.x).abs() <= m.width / 2.0 + 3.0
                && (local.y - m.center.y).abs() <= m.height / 2.0 + 3.0
        });
        let Some(mark) = hit else {
            return false;
        };
        self.gesture = Gesture::PlateMark { id: *id, lane: mark.lane, index: mark.index };
        true
    }

    fn press_draw(&mut self, tool: Tool, at: Point, p: Point, keys: Modifiers, _clicks: u32) {
        let (atom, bond) = self.structure_at(p);
        match tool {
            Tool::Bond => {
                let start = atom.and_then(|id| position(self.document.graph(), id)).unwrap_or(p);
                if atom.is_none() && bond.is_some() {
                    self.apply_to_bond(bond.unwrap_or_default(), p);
                    return;
                }
                self.gesture = Gesture::Bond { anchor: atom, start, press: at, dragged: false };
                self.motion(at, keys);
            }
            Tool::Chain => {
                let start = atom.and_then(|id| position(self.document.graph(), id)).unwrap_or(p);
                self.gesture = Gesture::Chain { anchor: atom, start, count: 0 };
            }
            Tool::Ring => {
                self.gesture = Gesture::Ring { atom, bond, start: p };
                self.motion(at, keys);
            }
            Tool::Atom | Tool::Sphere => {
                let label = self.options.element.clone();
                let sphere = tool == Tool::Sphere;
                self.document.begin("Colocar átomo");
                let id = match atom {
                    Some(id) => {
                        if !sphere {
                            drawing::relabel(&mut self.document, id, &label, false);
                        }
                        id
                    }
                    None => drawing::add_atom(&mut self.document, &label, p),
                };
                if sphere {
                    self.document
                        .edit_atom(id, |atom| atom.is_coordination_center = !atom.is_coordination_center);
                } else if atom.is_none() && label == "C" {
                    // Un carbono aislado sólo se ve si se escribe.
                    self.document.edit_atom(id, |atom| atom.is_explicit = true);
                }
                self.commit();
            }
            Tool::Text => {
                let hit = self.object_at(p);
                if let Some(ObjectRef::Annotation(id)) = hit {
                    if matches!(self.document.annotation(id).map(|a| &a.kind), Some(AnnotationKind::Text(_)))
                    {
                        self.edit_text(id, Some(p));
                        return;
                    }
                }
                if let Some(id) = atom {
                    self.ask_label(id, None);
                    return;
                }
                self.new_text(p);
            }
            Tool::Charge(mode) => {
                if let Some(id) = atom {
                    let charge = self.document.graph().atom(id).map_or(0, |a| a.charge);
                    let charge = match mode {
                        ChargeMode::Plus => charge + 1,
                        ChargeMode::Minus => charge - 1,
                        ChargeMode::Cycle => [1, -1, 0][(charge.signum() + 3) as usize % 3],
                    };
                    drawing::set_charge(&mut self.document, id, charge);
                } else {
                    self.status("Haz clic sobre el átomo que lleva la carga");
                }
            }
            Tool::Symbol(symbol) => {
                insert::symbol(&mut self.document, symbol, atom, p);
            }
            Tool::Wavy => match atom {
                Some(id) => _ = insert::wavy(&mut self.document, id, p),
                None => self.status("Haz clic sobre un átomo, junto al enlace que se corta"),
            },
            Tool::Arrow(_) => self.press_arrow(p, at, keys),
            Tool::Bracket(_) => self.gesture = Gesture::Bracket { start: p },
            Tool::Orbital(_) => {
                self.gesture = Gesture::Orbital {
                    start: atom.and_then(|id| position(self.document.graph(), id)).unwrap_or(p),
                    press: at,
                };
                self.motion(at, keys);
            }
            Tool::Energy(kind) => {
                let id = insert::energy(&mut self.document, &kind, p);
                self.select_new(Selection { annotations: BTreeSet::from([id]), ..Selection::default() });
            }
            Tool::Place(item) => self.place(&item, atom, p),
            Tool::Erase => {
                self.document.begin("Borrar");
                self.gesture = Gesture::Erase;
                self.erase_at(p);
            }
            Tool::Select | Tool::Lasso | Tool::Tilt => {}
        }
    }

    fn apply_to_bond(&mut self, id: BondId, p: Point) {
        let graph = self.document.graph();
        let spec = self.options.bond;
        // El extremo estrecho de la cuña queda en el lado donde se hace clic.
        let near = graph.bond(id).and_then(|b| {
            let (a, c) = (position(graph, b.a1_id)?, position(graph, b.a2_id)?);
            Some(if p.distance(a) <= p.distance(c) { b.a1_id } else { b.a2_id })
        });
        let repeated =
            graph.bond(id).is_some_and(|b| b.style == spec.style && spec.style != BondStyle::Plain);
        drawing::restyle(&mut self.document, id, &spec, if repeated { None } else { near });
    }

    fn place(&mut self, item: &Placement, atom: Option<AtomId>, p: Point) {
        self.document.begin("Insertar");
        let fragment = &item.fragment;
        let center = fragment.center();
        let (mut dx, mut dy) = (p.x - center.x, p.y - center.y);
        let mut joint = None;
        if let Some(host) = atom {
            joint = attachment(fragment.document());
            if let (Some(from), Some(origin)) = (
                joint.and_then(|id| position(fragment.document().graph(), id)),
                position(self.document.graph(), host),
            ) {
                let angle = placement::default_direction(&self.document, host, 1, false, &self.options, None);
                let to = endpoint(origin, angle, self.document.settings().bond_length);
                (dx, dy) = (to.x - from.x, to.y - from.y);
            }
        }
        let inserted = fragment.insert_into(&mut self.document, dx, dy);
        if let (Some(host), Some(joint)) = (atom, joint) {
            let index = fragment.document().graph().atoms().position(|a| a.id == joint);
            if let Some(new) = index.and_then(|i| inserted.atoms.iter().nth(i)).copied() {
                self.document.add_bond(chemuson_document::Bond::new(host, new));
            }
        }
        self.commit();
        if item.once {
            self.select_new(inserted);
        }
    }

    /// Selecciona lo recién añadido y deja lista la herramienta de selección.
    fn select_new(&mut self, selection: Selection) {
        self.use_selection_tool();
        self.select(selection);
    }

    fn erase_at(&mut self, p: Point) {
        if let Some(object) = self.object_at(p) {
            let mut one = Selection::default();
            match object {
                ObjectRef::Atom(id) => _ = one.atoms.insert(id),
                ObjectRef::Bond(id) => _ = one.bonds.insert(id),
                ObjectRef::Annotation(id) => _ = one.annotations.insert(id),
                ObjectRef::Ring(_) | ObjectRef::Number(_) => return,
            }
            self.document.remove_selection(&one);
            self.selection.retain_existing(&self.document);
        }
    }

    // --- Flechas -------------------------------------------------------

    /// Ajusta el extremo de una flecha a un átomo, un enlace o un ángulo.
    fn arrow_point(&self, p: Point, from: Option<Point>, keys: Modifiers) -> Point {
        if keys.alt {
            return p;
        }
        if let (Some(from), true) = (from, keys.shift) {
            let angle = angles::snap(angles::direction(from, p), 15.0);
            return endpoint(from, angle, from.distance(p));
        }
        let graph = self.document.graph();
        let radius = (self.document.settings().bond_length * 0.3).min(12.0);
        if let Some(id) = nearest_atom(&self.document, p, radius, None) {
            return position(graph, id).unwrap_or(p);
        }
        graph
            .bonds()
            .filter_map(|b| Some(closest_on_segment(p, position(graph, b.a1_id)?, position(graph, b.a2_id)?)))
            .map(|q| (q.distance(p), q))
            .filter(|(d, _)| *d <= radius * 0.65)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or_else(
                || match from {
                    // Casi horizontal o vertical se endereza.
                    Some(from) => {
                        let angle = angles::direction(from, p);
                        let straight = angles::snap(angle, 90.0);
                        if angles::distance(angle, straight) < 2.5 {
                            endpoint(from, straight, from.distance(p))
                        } else {
                            p
                        }
                    }
                    None => p,
                },
                |(_, q)| q,
            )
    }

    fn press_arrow(&mut self, p: Point, at: Point, keys: Modifiers) {
        match self.gesture.clone() {
            // Segundo clic: fija el final, o la curva si ya estaba fijado.
            Gesture::Arrow { start, end: None, .. } => {
                self.end_arrow(start, self.arrow_point(p, Some(start), keys))
            }
            Gesture::Arrow { end: Some(_), .. } => {
                self.commit();
                self.gesture = Gesture::None;
            }
            _ => {
                let start = self.arrow_point(p, None, keys);
                self.gesture = Gesture::Arrow { start, press: at, dragged: false, end: None };
            }
        }
    }

    fn end_arrow(&mut self, start: Point, end: Point) {
        let Tool::Arrow(kind) = self.tool.clone() else {
            return;
        };
        if start.distance(end) < 4.0 {
            self.cancel_gesture();
            return;
        }
        self.preview("Añadir flecha", |document| insert::arrow(document, &kind, start, end, None));
        if kind.starts_with("curved") {
            self.gesture = Gesture::Arrow { start, press: Point::default(), dragged: false, end: Some(end) };
            self.status("Mueve el ratón para curvar la flecha y haz clic para fijarla");
        } else {
            self.commit();
            self.gesture = Gesture::None;
        }
    }

    // --- Movimiento ----------------------------------------------------

    pub fn motion(&mut self, at: Point, keys: Modifiers) {
        let p = self.view.to_scene(at);
        self.pointer = p;
        let slop = DRAG;
        match self.gesture.clone() {
            Gesture::None => self.update_hover(),
            Gesture::Pan(last) => {
                self.pan(at.x - last.x, at.y - last.y);
                self.gesture = Gesture::Pan(at);
            }
            Gesture::Marquee { start, mut path, lasso, base, .. } => {
                if path.last().is_none_or(|last| last.distance(p) * self.view.scale >= 2.0) {
                    path.push(p);
                }
                let mut found = if lasso { self.inside_path(&path) } else { self.inside_rect(start, p) };
                found.atoms.extend(&base.atoms);
                found.bonds.extend(&base.bonds);
                found.annotations.extend(&base.annotations);
                found.close_bonds(self.document.graph());
                self.selection = found;
                self.gesture = Gesture::Marquee { start, now: p, path, lasso, base };
            }
            Gesture::Move { start, moved } => {
                if moved || start.distance(p) * self.view.scale >= slop {
                    let (mut dx, mut dy) = (p.x - start.x, p.y - start.y);
                    if keys.shift {
                        if dx.abs() >= dy.abs() {
                            dy = 0.0;
                        } else {
                            dx = 0.0;
                        }
                    }
                    let selection = self.selection.clone();
                    self.preview("Mover", |document| document.translate(&selection, dx, dy));
                    self.gesture = Gesture::Move { start, moved: true };
                }
            }
            Gesture::Rotate { center, from, .. } => {
                let mut turned = from - angles::direction(center, p);
                turned = (turned + 180.0).rem_euclid(360.0) - 180.0;
                if !keys.alt {
                    turned = (turned / if keys.shift { 15.0 } else { 1.0 }).round()
                        * if keys.shift { 15.0 } else { 1.0 };
                }
                let selection = self.selection.clone();
                self.preview("Girar", |document| document.rotate(&selection, center, turned));
                self.gesture = Gesture::Rotate { center, from, turned };
            }
            Gesture::Scale { anchor, reach, .. } => {
                let factor = (anchor.distance(p) / reach).max(0.05);
                let selection = self.selection.clone();
                // Con Mayúsculas sólo cambian las posiciones.
                self.preview("Cambiar tamaño", |document| {
                    transform::scale(document, &selection, anchor, factor, !keys.shift);
                });
                self.gesture = Gesture::Scale { anchor, reach, factor };
            }
            Gesture::TextWidth(id) => {
                let left = match self.document.annotation(id).map(|a| &a.kind) {
                    Some(AnnotationKind::Text(text)) => text.pos.x,
                    _ => return,
                };
                let width = (p.x - left).max(24.0);
                self.preview("Ancho del texto", |document| {
                    document.edit_annotation(id, |annotation| {
                        if let AnnotationKind::Text(text) = &mut annotation.kind {
                            text.width = width;
                        }
                    });
                });
            }
            Gesture::ArrowPoint { id, handle } => {
                self.document.rollback();
                let Some(AnnotationKind::Arrow(arrow)) = self.document.annotation(id).map(|a| a.kind.clone())
                else {
                    return;
                };
                let (start, end) = (arrow.start, arrow.end);
                let new = match handle {
                    Handle::ArrowStart => (self.arrow_point(p, Some(end), keys), end, None),
                    Handle::ArrowEnd => (start, self.arrow_point(p, Some(start), keys), None),
                    _ => (start, end, Some(curve_through(start, end, p))),
                };
                self.document.begin("Editar flecha");
                self.document.edit_annotation(id, |annotation| {
                    if let AnnotationKind::Arrow(arrow) = &mut annotation.kind {
                        (arrow.start, arrow.end) = (new.0, new.1);
                        arrow.curve_factor = new.2.or(arrow.curve_factor);
                    }
                });
            }
            Gesture::Tilt { center, start, atoms, .. } => {
                let (yaw, pitch) = ((at.x - start.x) * 0.5, (at.y - start.y) * 0.5);
                self.preview("Inclinar", |document| {
                    for (id, from) in &atoms {
                        let to = transform::tilt(center, *from, pitch, yaw);
                        document.move_atom(*id, to.x, to.y);
                    }
                });
                self.gesture = Gesture::Tilt { center, start, atoms, angles: (pitch, yaw) };
            }
            Gesture::Bond { anchor, start, press, dragged } => {
                let dragged = dragged || press.distance(at) >= 6.0;
                self.gesture = Gesture::Bond { anchor, start, press, dragged };
                self.preview_bond(anchor, start, p, dragged, keys);
            }
            Gesture::Flex { bond } => self.bend(bond, p, keys),
            Gesture::Ring { atom, bond, start } => {
                // Sin la vista previa anterior: contaría como vecina y cambiaría el lado despejado.
                self.document.rollback();
                let vertices = self.ring_vertices(atom, bond, start, p);
                let (spec, element) = (self.options.ring, self.options.element.clone());
                self.preview("Dibujar anillo", |document| {
                    drawing::ring(document, &vertices, &spec, &element);
                });
            }
            Gesture::Chain { anchor, start, .. } => {
                self.document.rollback();
                let points = self.chain_points(anchor, start, p, keys);
                let element = self.options.element.clone();
                let count = points.len() - 1;
                self.preview("Dibujar cadena", |document| {
                    drawing::chain(document, anchor, &points, &element)
                });
                self.gesture = Gesture::Chain { anchor, start, count };
            }
            Gesture::Arrow { start, press, dragged, end } => {
                let Tool::Arrow(kind) = self.tool.clone() else {
                    return;
                };
                if let Some(end) = end {
                    let curve = curve_through(start, end, p);
                    self.preview("Añadir flecha", |document| {
                        insert::arrow(document, &kind, start, end, Some(curve))
                    });
                    return;
                }
                self.document.rollback();
                let to = self.arrow_point(p, Some(start), keys);
                if start.distance(to) >= 4.0 {
                    self.preview("Añadir flecha", |document| {
                        insert::arrow(document, &kind, start, to, None)
                    });
                }
                self.gesture =
                    Gesture::Arrow { start, press, dragged: dragged || press.distance(at) >= 8.0, end: None };
            }
            Gesture::Bracket { start } => {
                let Tool::Bracket(kind) = self.tool.clone() else {
                    return;
                };
                if let Some(rect) = Rect::from_points([start, p]).filter(|r| r.w > 3.0 && r.h > 3.0) {
                    self.preview("Añadir corchetes", |document| insert::brackets(document, &kind, rect));
                }
            }
            Gesture::Orbital { start, press } => {
                let Tool::Orbital(kind) = self.tool.clone() else {
                    return;
                };
                let toward = (press.distance(at) >= 6.0).then(|| {
                    let angle = angles::direction(start, p);
                    if keys.alt {
                        angle
                    } else {
                        angles::snap(angle, 15.0)
                    }
                });
                self.preview("Añadir orbital", |document| {
                    let id = insert::orbital(document, &kind, start);
                    if let Some(angle) = toward {
                        document.edit_annotation(id, |annotation| annotation.rotate(start, 90.0 - angle));
                    }
                });
            }
            Gesture::Erase => self.erase_at(p),
            Gesture::PlateMark { id, lane, index } => self.move_plate_mark(id, lane, index, p),
            Gesture::SelectText => {
                if let Some(index) = self.text_index(p) {
                    if let Some(edit) = &mut self.text {
                        edit.place(index, true);
                    }
                }
            }
        }
    }

    fn preview_bond(
        &mut self,
        anchor: Option<AtomId>,
        start: Point,
        p: Point,
        dragged: bool,
        keys: Modifiers,
    ) {
        self.document.rollback();
        let spec = self.options.bond;
        let (order, aromatic) =
            (if spec.style == BondStyle::Plain && !spec.aromatic { spec.order } else { 1 }, spec.aromatic);
        let unit = self.document.settings().bond_length;
        let options = self.options.clone();
        let mut target = None;
        let end = if dragged {
            // Arrastrar hasta otro átomo los une.
            target = nearest_atom(&self.document, p, ATOM_RADIUS.min(unit * 0.4), anchor);
            let length = if options.fixed_lengths && !keys.shift { unit } else { start.distance(p).max(5.0) };
            let mouse = angles::direction(start, p);
            let angle = if !options.fixed_angles || keys.alt {
                mouse
            } else {
                angles::snap(mouse, options.angle_step.min(15.0))
            };
            endpoint(start, angle, length)
        } else {
            let angle = match anchor {
                Some(id) => placement::default_direction(
                    &self.document,
                    id,
                    order,
                    aromatic,
                    &options,
                    self.last_bond,
                ),
                None => 30.0,
            };
            endpoint(start, angle, unit)
        };
        if target.is_none() {
            target = nearest_atom(&self.document, end, unit * 0.25, anchor);
        }
        let element = options.element;
        self.document.begin("Dibujar enlace");
        let document = &mut self.document;
        let from = anchor.unwrap_or_else(|| drawing::add_atom(document, &element, start));
        let to = target.unwrap_or_else(|| drawing::add_atom(document, &element, end));
        drawing::connect(document, from, to, &spec, None);
    }

    fn bend(&mut self, bond: BondId, p: Point, keys: Modifiers) {
        let graph = self.document.graph();
        let ends =
            graph.bond(bond).and_then(|b| Some((position(graph, b.a1_id)?, position(graph, b.a2_id)?)));
        let Some((a, b)) = ends else {
            return;
        };
        let length = a.distance(b).max(1e-6);
        let across = ((p.x - (a.x + b.x) / 2.0) * -(b.y - a.y) + (p.y - (a.y + b.y) / 2.0) * (b.x - a.x))
            / (length * length);
        let curve = across.abs().clamp(0.12, 0.95).copysign(across);
        self.document.edit_bond(bond, |bond| {
            bond.flex_curve_1 = Some(curve);
            bond.flex_curve_2 = Some(if keys.shift { -curve } else { curve });
        });
    }

    fn ring_vertices(
        &self,
        atom: Option<AtomId>,
        bond: Option<BondId>,
        start: Point,
        p: Point,
    ) -> Vec<Point> {
        let size = self.options.ring.size.clamp(3, 20);
        if let Some(id) = atom {
            let origin = position(self.document.graph(), id).unwrap_or(start);
            let toward = if origin.distance(p) < ATOM_RADIUS {
                angles::widest_gap(&placement::occupied(self.document.graph(), id, None))
            } else {
                angles::snap(angles::direction(origin, p), 15.0)
            };
            return drawing::ring_vertices_at_atom(&self.document, id, toward, size);
        }
        if let Some(id) = bond {
            return drawing::ring_vertices_on_bond(&self.document, id, p, size);
        }
        // Sin girar, un vértice arriba: la orientación habitual.
        let toward = if start.distance(p) * self.view.scale < 6.0 {
            90.0
        } else {
            angles::snap(angles::direction(start, p), 15.0)
        };
        drawing::ring_vertices_free(start, toward, size, self.document.settings().bond_length)
    }

    fn chain_points(&self, anchor: Option<AtomId>, start: Point, p: Point, keys: Modifiers) -> Vec<Point> {
        let unit = self.document.settings().bond_length;
        // Avance de cada enlace a lo largo del eje del zigzag.
        let step = if keys.alt { unit } else { unit * 30f64.to_radians().cos() };
        let count = ((start.distance(p) / step).round() as usize).clamp(1, 120);
        let axis = angles::direction(start, p);
        if keys.alt {
            return (0..=count).map(|i| endpoint(start, axis, unit * i as f64)).collect();
        }
        let axis = if keys.shift { angles::snap(axis, 90.0) } else { axis };
        let (first, second) = match anchor {
            Some(_) => {
                let first = placement::pick_direction(
                    &self.document,
                    anchor,
                    start,
                    axis,
                    1,
                    false,
                    &self.options,
                    false,
                );
                // El segundo enlace vuelve hacia donde apunta el ratón.
                let turn = if (axis - first + 180.0).rem_euclid(360.0) - 180.0 >= 0.0 { 60.0 } else { -60.0 };
                (first, first + turn)
            }
            None => {
                let axis = if self.options.fixed_angles { angles::snap(axis, 15.0) } else { axis };
                (axis + 30.0, axis - 30.0)
            }
        };
        let mut points = vec![start];
        for i in 0..count {
            points.push(endpoint(points[i], if i % 2 == 0 { first } else { second }, unit));
        }
        points
    }

    fn move_plate_mark(&mut self, id: AnnotationId, lane: usize, index: usize, p: Point) {
        self.preview("Mover muestra", |document| {
            document.edit_annotation(id, |annotation| {
                let AnnotationKind::Plate(value) = &mut annotation.kind else {
                    return;
                };
                let Some(rect) = chemuson_document::payload_rect(value) else {
                    return;
                };
                let plate = plate::Plate::read(value);
                let (top, bottom) = plate.run();
                let x = (p.x - rect.x - plate.lane_center(lane))
                    .clamp(-rect.w / plate.lanes as f64 / 2.0, rect.w / plate.lanes as f64 / 2.0);
                let mark = &mut value["lanes_data"][lane][plate.mark_key()][index];
                mark["x"] = (if x.abs() < 4.0 { 0.0 } else { x }).into();
                mark["y"] = (p.y - rect.y).clamp(top, bottom).into();
            });
        });
    }

    fn inside_rect(&mut self, a: Point, b: Point) -> Selection {
        let area = Rect::from_points([a, b]).unwrap_or_default();
        let inside = |p: Point| area.contains(p);
        self.gather(&inside, area)
    }

    fn inside_path(&mut self, path: &[Point]) -> Selection {
        let Some(area) = Rect::from_points(path.iter().copied()).filter(|_| path.len() > 2) else {
            return Selection::default();
        };
        let outline = chemuson_render::scene::polygon(path);
        let inside = |p: Point| chemuson_render::scene::encloses(&outline, p);
        self.gather(&inside, area)
    }

    fn gather(&mut self, inside: &dyn Fn(Point) -> bool, area: Rect) -> Selection {
        let scene = self.scene();
        let graph = self.document.graph();
        let atoms = graph.atoms().filter(|a| inside(Point::new(a.x, a.y))).map(|a| a.id).collect();
        let mut found = Selection { atoms, ..Selection::default() };
        found.close_bonds(graph);
        for bond in graph.bonds() {
            // Un enlace suelto entra si su centro queda dentro.
            if let (Some(a), Some(b)) = (position(graph, bond.a1_id), position(graph, bond.a2_id)) {
                let touched = found.atoms.contains(&bond.a1_id) || found.atoms.contains(&bond.a2_id);
                if !touched && inside(Point::new((a.x + b.x) / 2.0, (a.y + b.y) / 2.0)) {
                    found.bonds.insert(bond.id);
                }
            }
        }
        for node in &scene.nodes {
            if let ObjectRef::Annotation(id) = node.object {
                let bounds = node.bounds;
                // Los objetos grandes, como un marco, tienen que quedar casi enteros.
                let corners = bounds.corners().into_iter().filter(|p| inside(*p)).count();
                if (inside(bounds.center()) && corners >= 1)
                    || corners == 4
                    || (bounds.w * bounds.h < 1.0 && area.intersects(bounds))
                {
                    found.annotations.insert(id);
                }
            }
        }
        found
    }

    pub fn release(&mut self, button: Button, at: Point, keys: Modifiers) {
        let p = self.view.to_scene(at);
        if button == Button::Middle || matches!(self.gesture, Gesture::Pan(_)) {
            if matches!(self.gesture, Gesture::Pan(_)) {
                self.gesture = Gesture::None;
                self.update_hover();
            }
            return;
        }
        if button != Button::Left {
            return;
        }
        match self.gesture.clone() {
            Gesture::None => return,
            Gesture::Flex { .. } | Gesture::Arrow { end: Some(_), .. } => return,
            Gesture::Arrow { start, dragged, end: None, .. } => {
                if dragged {
                    self.document.rollback();
                    self.end_arrow(start, self.arrow_point(p, Some(start), keys));
                }
                return;
            }
            Gesture::Bond { start, .. } => {
                self.finish_bond(start);
                return;
            }
            Gesture::Marquee { path, .. } if path.len() <= 1 => {}
            Gesture::Orbital { .. } => {
                self.commit();
            }
            Gesture::Scale { factor, .. } if (factor - 1.0).abs() < 1e-3 => self.document.rollback(),
            Gesture::Rotate { turned: 0.0, .. } => self.document.rollback(),
            Gesture::SelectText | Gesture::Pan(_) | Gesture::Marquee { .. } => {}
            Gesture::Move { .. } | Gesture::Rotate { .. } | Gesture::Scale { .. } | Gesture::Tilt { .. } => {
                self.finish_move();
            }
            _ => {
                self.commit();
            }
        }
        self.gesture = Gesture::None;
        self.selection.retain_existing(&self.document);
        self.update_hover();
    }

    fn finish_bond(&mut self, start: Point) {
        self.gesture = Gesture::None;
        // Longitud y orientación del enlace añadido, para seguir en zigzag.
        let graph = self.document.graph();
        let newest = graph.bonds().last();
        let end = newest.and_then(|b| {
            let (a, c) = (position(graph, b.a1_id)?, position(graph, b.a2_id)?);
            Some(if a.distance(start) < c.distance(start) { c } else { a })
        });
        if let Some(end) = end {
            let angle = angles::direction(start, end);
            let turn = match self.last_bond {
                Some((before, _)) if angles::distance(before, angle) > 1.0 => {
                    if (angle - before).rem_euclid(360.0) < 180.0 {
                        -1.0
                    } else {
                        1.0
                    }
                }
                Some((_, turn)) => -turn,
                None => -1.0,
            };
            self.last_bond = Some((angle, turn));
        }
        let flexible = newest.filter(|b| b.style == BondStyle::Flex).map(|b| b.id);
        if let Some(bond) = flexible.filter(|_| self.options.bond.style == BondStyle::Flex) {
            self.gesture = Gesture::Flex { bond };
            self.status("Mueve el ratón para curvar el enlace y haz clic para fijarlo");
            return;
        }
        self.commit();
        self.update_hover();
    }

    /// Rueda del ratón, en puntos de pantalla.
    pub fn wheel(&mut self, at: Point, dx: f64, dy: f64, keys: Modifiers) {
        if keys.ctrl && keys.alt {
            self.flip_double_bond();
        } else if keys.ctrl {
            self.zoom_at(at, self.view.scale * (dy / 240.0).exp());
        } else if keys.shift && dx == 0.0 {
            self.pan(dy, 0.0);
        } else {
            self.pan(dx, dy);
        }
        self.pointer = self.view.to_scene(at);
    }

    pub fn flip_double_bond(&mut self) -> bool {
        let Some(id) = self.selection.bonds.first().copied().filter(|_| self.selection.bonds.len() == 1)
        else {
            return false;
        };
        if self.document.graph().bond(id).is_none_or(|b| chemuson_render::bond::drawn_order(b) != 2) {
            return false;
        }
        self.document.edit_bond(id, |bond| {
            bond.pi_offset_sign = match bond.pi_offset_sign {
                None => Some(1),
                Some(1) => Some(-1),
                _ => None,
            };
        });
        true
    }

    // --- Teclado -------------------------------------------------------

    /// Devuelve si la tecla se ha usado.
    pub fn key(&mut self, key: Key, keys: Modifiers) -> bool {
        if self.text.is_some() {
            return self.text_key(key, keys);
        }
        if self.slot.is_some() && self.slot_key(key) {
            return true;
        }
        match key {
            Key::Space => {
                self.space = true;
                self.hover = None;
            }
            Key::Escape => {
                if self.cancel_gesture() {
                    self.update_hover();
                } else if !self.selection.is_empty() {
                    self.select(Selection::default());
                } else if self.tool != Tool::Select {
                    self.set_tool(Tool::Select);
                    self.requests.push(Request::ToolChanged);
                } else {
                    return false;
                }
            }
            _ if self.is_busy() => return false,
            Key::Delete | Key::Backspace => {
                if self.selection.is_empty() {
                    if self.hover.is_none() {
                        return false;
                    }
                    self.document.begin("Borrar");
                    self.erase_at(self.pointer);
                    self.document.commit();
                    self.update_hover();
                } else {
                    self.delete_selection();
                }
            }
            Key::Enter => {
                let object = match (
                    self.selection.len(),
                    self.selection.atoms.first(),
                    self.selection.annotations.first(),
                ) {
                    (1, Some(id), _) => ObjectRef::Atom(*id),
                    (1, _, Some(id)) => ObjectRef::Annotation(*id),
                    _ => return false,
                };
                self.open(object, Point::new(f64::MAX, f64::MAX));
            }
            Key::Left | Key::Right | Key::Up | Key::Down => {
                if self.selection.is_empty() {
                    return false;
                }
                let step = if keys.shift { 10.0 } else { 1.0 };
                let (dx, dy) = match key {
                    Key::Left => (-step, 0.0),
                    Key::Right => (step, 0.0),
                    Key::Up => (0.0, -step),
                    _ => (0.0, step),
                };
                let before = self.reading();
                self.document.begin("Mover");
                self.document.translate(&self.selection, dx, dy);
                self.document.commit_merging("nudge");
                self.tell_changed(&before);
            }
            Key::Digit(digit) => return self.digit(digit, keys),
            Key::Home | Key::End => return false,
        }
        true
    }

    pub fn key_released(&mut self, key: Key) {
        if key == Key::Space {
            self.space = false;
            if matches!(self.gesture, Gesture::Pan(_)) {
                self.gesture = Gesture::None;
            }
            self.update_hover();
        }
    }

    /// Se está desplazando la hoja con la barra espaciadora.
    pub fn is_panning(&self) -> bool {
        self.space || matches!(self.gesture, Gesture::Pan(_))
    }

    /// Texto escrito. Devuelve si lo ha consumido el editor.
    pub fn type_text(&mut self, text: &str) -> bool {
        if let Some(edit) = &mut self.text {
            edit.insert(text);
            self.sync_text();
            return true;
        }
        if self.slot.is_some() || self.is_busy() {
            return self.slot.is_some();
        }
        let typed = text.chars().all(|c| c.is_ascii_alphabetic()) && !text.is_empty();
        let single = self.selection.atoms.first().copied().filter(|_| self.selection.len() == 1);
        let atom = single.filter(|_| typed);
        match atom {
            Some(atom) => {
                self.ask_label(atom, Some(text.to_owned()));
                true
            }
            None => false,
        }
    }

    /// Cifra sobre un átomo: cadena; con Mayúsculas, anillo. Sobre un enlace: orden.
    fn digit(&mut self, digit: u8, keys: Modifiers) -> bool {
        if digit == 0 || keys.ctrl || keys.alt {
            return false;
        }
        let count = usize::from(digit);
        let (spec, element) = (self.options.ring, self.options.element.clone());
        match self.hover {
            Some(ObjectRef::Atom(id)) if keys.shift && digit >= 3 => {
                let free = angles::widest_gap(&placement::occupied(self.document.graph(), id, None));
                let vertices = drawing::ring_vertices_at_atom(&self.document, id, free, count);
                drawing::ring(&mut self.document, &vertices, &spec, &element);
            }
            Some(ObjectRef::Atom(id)) if !keys.shift => {
                let Some(start) = position(self.document.graph(), id) else {
                    return false;
                };
                let first = placement::default_direction(&self.document, id, 1, false, &self.options, None);
                let axis = {
                    let clash =
                        |a: f64| placement::clash(&self.document, Some(id), start, endpoint(start, a, 80.0));
                    if clash(first + 30.0) <= clash(first - 30.0) {
                        first + 30.0
                    } else {
                        first - 30.0
                    }
                };
                let unit = self.document.settings().bond_length;
                let mut points = vec![start];
                for i in 0..count {
                    let angle = if i % 2 == 0 { first } else { 2.0 * axis - first };
                    points.push(endpoint(points[i], angle, unit));
                }
                drawing::chain(&mut self.document, Some(id), &points, &element);
            }
            Some(ObjectRef::Bond(id)) if keys.shift && digit >= 3 => {
                let vertices = drawing::ring_vertices_on_bond(&self.document, id, self.pointer, count);
                drawing::ring(&mut self.document, &vertices, &spec, &element);
            }
            Some(ObjectRef::Bond(id)) if !keys.shift => {
                drawing::set_order(&mut self.document, id, i32::from(digit))
            }
            _ => return false,
        }
        self.update_hover();
        true
    }

    // --- Texto ---------------------------------------------------------

    pub fn new_text(&mut self, p: Point) {
        self.finish_text();
        let style = insert::text_style(&self.document);
        let content = RichText::plain("", style);
        let line = chemuson_render::text::layout(&content, -1.0).height;
        self.document.begin("Escribir texto");
        let corner = Point::new(p.x - chemuson_render::text::MARGIN, p.y - line / 2.0);
        let id = self.document.add_annotation(insert::text_item(corner, content.clone()));
        self.select(Selection::default());
        self.text = Some(TextEdit::new(id, content, -1.0));
        self.gesture = Gesture::None;
    }

    pub fn edit_text(&mut self, id: AnnotationId, p: Option<Point>) {
        self.finish_text();
        let Some(AnnotationKind::Text(text)) = self.document.annotation(id).map(|a| a.kind.clone()) else {
            return;
        };
        self.document.begin("Editar texto");
        self.select(Selection::default());
        let mut edit = TextEdit::new(id, text.content, text.width);
        edit.select_all();
        self.text = Some(edit);
        if let Some(index) = p.filter(|p| p.x < f64::MAX).and_then(|p| self.text_index(p)) {
            if let Some(edit) = &mut self.text {
                edit.place(index, false);
            }
        }
    }

    fn text_index(&self, p: Point) -> Option<usize> {
        let edit = self.text.as_ref()?;
        let frame = annotations::frame(self.document.annotation(edit.id)?)?;
        Some(edit.layout().index_at(frame.to_local(p)))
    }

    /// Cambia el texto abierto, por ejemplo su formato.
    pub fn with_text(&mut self, change: impl FnOnce(&mut TextEdit)) {
        if let Some(edit) = &mut self.text {
            change(edit);
            self.sync_text();
        }
    }

    fn sync_text(&mut self) {
        let Some(edit) = &self.text else {
            return;
        };
        let content = edit.content().clone();
        self.document.edit_annotation(edit.id, |annotation| {
            if let AnnotationKind::Text(text) = &mut annotation.kind {
                if text.content != content {
                    text.content = content;
                    text.source_html = None;
                }
            }
        });
    }

    pub fn finish_text(&mut self) {
        let Some(edit) = self.text.take() else {
            return;
        };
        if matches!(self.gesture, Gesture::SelectText) {
            self.gesture = Gesture::None;
        }
        if edit.content().is_blank() {
            self.document.remove_annotation(edit.id);
        }
        self.document.commit();
    }

    fn press_text(&mut self, p: Point, keys: Modifiers, clicks: u32) -> bool {
        let Some(edit) = &self.text else {
            return false;
        };
        let id = edit.id;
        let inside = self.document.annotation(id).and_then(annotations::frame).is_some_and(|f| {
            Rect::new(0.0, 0.0, f.rect.w, f.rect.h).grown(6.0 / self.view.scale).contains(f.to_local(p))
        });
        if !inside {
            self.finish_text();
            // El clic que cierra el texto no escribe otro.
            return self.tool == Tool::Text;
        }
        let index = self.text_index(p).unwrap_or(0);
        if let Some(edit) = &mut self.text {
            match clicks {
                2 => edit.select_word(index),
                3.. => edit.select_all(),
                _ => edit.place(index, keys.shift),
            }
        }
        self.gesture = Gesture::SelectText;
        true
    }

    fn text_key(&mut self, key: Key, keys: Modifiers) -> bool {
        let Some(edit) = &mut self.text else {
            return false;
        };
        let motion = match key {
            Key::Left if keys.ctrl => Motion::WordLeft,
            Key::Right if keys.ctrl => Motion::WordRight,
            Key::Left => Motion::Left,
            Key::Right => Motion::Right,
            Key::Up => Motion::Up,
            Key::Down => Motion::Down,
            Key::Home if keys.ctrl => Motion::Start,
            Key::End if keys.ctrl => Motion::Finish,
            Key::Home => Motion::Home,
            Key::End => Motion::End,
            Key::Delete => {
                edit.delete(if keys.ctrl { Motion::WordRight } else { Motion::Right });
                self.sync_text();
                return true;
            }
            Key::Backspace => {
                edit.delete(if keys.ctrl { Motion::WordLeft } else { Motion::Left });
                self.sync_text();
                return true;
            }
            Key::Enter if keys.ctrl => {
                self.finish_text();
                return true;
            }
            Key::Enter => {
                edit.insert("\n");
                self.sync_text();
                return true;
            }
            Key::Escape => {
                self.finish_text();
                return true;
            }
            // Las cifras y el espacio llegan como texto.
            Key::Space | Key::Digit(_) => return false,
        };
        edit.motion(motion, keys.shift);
        true
    }

    // --- Cajas de orbitales --------------------------------------------

    fn energy_slots(&self, id: AnnotationId) -> Option<(annotations::Frame, Vec<Rect>)> {
        let annotation = self.document.annotation(id)?;
        let AnnotationKind::Energy(energy) = &annotation.kind else {
            return None;
        };
        Some((annotations::frame(annotation)?, diagram::slots(energy)))
    }

    /// Caja activa, en coordenadas de la escena.
    pub(crate) fn active_slot(&self) -> Option<[Point; 4]> {
        let (id, index) = self.slot?;
        let (frame, slots) = self.energy_slots(id)?;
        let place = frame.place();
        Some(slots.get(index)?.corners().map(|p| chemuson_render::scene::apply(place, p)))
    }

    fn press_slot(&mut self, p: Point) -> bool {
        let Some((id, _)) = self.slot else {
            return false;
        };
        let Some((frame, slots)) = self.energy_slots(id) else {
            self.slot = None;
            return false;
        };
        let local = frame.to_local(p);
        match slots.iter().position(|r| r.grown(2.0).contains(local)) {
            Some(index) => {
                self.slot = Some((id, index));
                true
            }
            None => {
                let inside = Rect::new(0.0, 0.0, frame.rect.w, frame.rect.h).contains(local);
                if !inside {
                    self.slot = None;
                }
                inside
            }
        }
    }

    fn slot_key(&mut self, key: Key) -> bool {
        let Some((id, index)) = self.slot else {
            return false;
        };
        let Some((_, slots)) = self.energy_slots(id) else {
            self.slot = None;
            return false;
        };
        let last = slots.len().saturating_sub(1);
        let spin = match key {
            Key::Left => {
                self.slot = Some((id, index.saturating_sub(1)));
                return true;
            }
            Key::Right => {
                self.slot = Some((id, (index + 1).min(last)));
                return true;
            }
            Key::Escape | Key::Enter => {
                self.slot = None;
                return true;
            }
            Key::Up => Some(Spin::Up),
            Key::Down => Some(Spin::Down),
            Key::Delete | Key::Backspace | Key::Space | Key::Digit(0) => None,
            _ => return false,
        };
        self.document.begin("Ocupación electrónica");
        self.document.edit_annotation(id, |annotation| {
            if let AnnotationKind::Energy(energy) = &mut annotation.kind {
                energy.occupancies.resize(slots.len(), "empty".into());
                let current = &mut energy.occupancies[index.min(last)];
                *current = spin.map_or("empty", |spin| diagram::add_spin(current, spin)).to_owned();
            }
        });
        self.document.commit();
        true
    }

    // --- Edición -------------------------------------------------------

    pub fn undo(&mut self) -> bool {
        if let Some(edit) = &mut self.text {
            let done = edit.undo();
            self.sync_text();
            return done;
        }
        self.cancel_gesture();
        self.slot = None;
        let Some(selection) = self.document.undo() else {
            return false;
        };
        self.after_history(selection);
        true
    }

    pub fn redo(&mut self) -> bool {
        if let Some(edit) = &mut self.text {
            let done = edit.redo();
            self.sync_text();
            return done;
        }
        self.cancel_gesture();
        let Some(selection) = self.document.redo() else {
            return false;
        };
        self.after_history(selection);
        true
    }

    fn after_history(&mut self, selection: Selection) {
        self.selection.retain_existing(&self.document);
        if self.tool.is_selection() {
            self.select(selection);
        }
        self.update_hover();
    }

    pub fn delete_selection(&mut self) -> bool {
        if self.selection.is_empty() {
            return false;
        }
        let selection = std::mem::take(&mut self.selection);
        self.document.remove_selection(&selection);
        self.hover = None;
        true
    }

    pub fn capture(&self) -> Option<Fragment> {
        Fragment::capture(&self.document, &self.selection)
    }

    /// Inserta una copia independiente, seleccionada y lista para arrastrar.
    /// Si se ve su posición original, queda al lado; si no, en el centro.
    pub fn paste(&mut self, fragment: &Fragment, copies: u32, name: &str) -> bool {
        self.finish();
        let c = fragment.center();
        let shift = 20.0 * f64::from(copies);
        let (w, h) = (self.size.0 / self.view.scale, self.size.1 / self.view.scale);
        let visible = Rect::new(self.view.origin.x, self.view.origin.y, w, h);
        let same_place = visible.contains(Point::new(c.x + shift, c.y + shift));
        let (dx, dy) = if same_place {
            (shift, shift)
        } else {
            let to = visible.center();
            (to.x - c.x + shift, to.y - c.y + shift)
        };
        self.document.begin(name);
        let inserted = fragment.insert_into(&mut self.document, dx, dy);
        self.document.commit();
        self.select_new(inserted);
        self.update_hover();
        true
    }

    pub fn duplicate(&mut self) -> bool {
        match self.capture() {
            Some(fragment) => {
                self.finish();
                self.document.begin("Duplicar");
                let inserted = fragment.insert_into(&mut self.document, 20.0, 20.0);
                self.document.commit();
                self.select_new(inserted);
                true
            }
            None => false,
        }
    }

    /// Aplica un cambio y actualiza lo que dependa de él.
    pub fn edit<T>(&mut self, change: impl FnOnce(&mut Document, &Selection) -> T) -> T {
        self.finish();
        let result = change(&mut self.document, &self.selection);
        self.selection.retain_existing(&self.document);
        self.update_hover();
        result
    }

    /// Como `edit`, y muestra el motivo si no se puede hacer.
    pub fn attempt(
        &mut self,
        change: impl FnOnce(&mut Document, &Selection) -> Result<(), &'static str>,
    ) -> bool {
        self.finish();
        let before = stacked(self.document.graph());
        match self.edit(change) {
            Ok(()) => {
                if !stacked(self.document.graph()).is_subset(&before) {
                    self.status(STACKED);
                }
                true
            }
            Err(reason) => {
                self.status(reason);
                false
            }
        }
    }

    /// Lleva la vista a un átomo y lo selecciona.
    pub fn reveal(&mut self, atom: AtomId) {
        if let Some(p) = position(self.document.graph(), atom) {
            self.use_selection_tool();
            self.select(Selection { atoms: BTreeSet::from([atom]), ..Selection::default() });
            let screen = self.view.to_screen(p);
            if !Rect::new(0.0, 0.0, self.size.0, self.size.1).grown(-40.0).contains(screen) {
                let c = self.visible_center();
                self.view.origin.x += p.x - c.x;
                self.view.origin.y += p.y - c.y;
            }
        }
    }
}

/// Átomo de una plantilla por el que se une: el terminal, o el primero.
fn attachment(document: &Document) -> Option<AtomId> {
    let graph = document.graph();
    let marked = graph.atoms().find(|a| a.element == "R" || a.element == "*");
    marked.or_else(|| graph.atoms().min_by_key(|a| (graph.degree(a.id), a.id))).map(|a| a.id)
}

fn curve_through(start: Point, end: Point, p: Point) -> f64 {
    let (dx, dy) = (end.x - start.x, end.y - start.y);
    let square = (dx * dx + dy * dy).max(1e-6);
    let across = (-(p.x - (start.x + end.x) / 2.0) * dy + (p.y - (start.y + end.y) / 2.0) * dx) / square;
    // La curva pasa por la mitad de la altura de su punto de control.
    let curve = (across * 2.0).clamp(-annotations::CURVE_LIMIT, annotations::CURVE_LIMIT);
    if curve.abs() < 0.05 {
        0.05f64.copysign(curve)
    } else {
        curve
    }
}
