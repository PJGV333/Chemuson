//! Etiquetas atómicas: texto, posición de los hidrógenos, carga e isótopo.

use std::collections::HashSet;

use chemuson_document::elements::{hydrogen_group, is_element};
use chemuson_document::{Atom, AtomId, Bond, BondStyle, Document, MolGraph, Point};
use kurbo::{Affine, BezPath, PathEl, Shape};

use crate::font::Font;
use crate::scene::{Color, Prim};
use crate::style::{element_color, DrawingStyle};

const ABBREVIATIONS: [&str; 24] = [
    "TBDMS", "TBS", "TMS", "Boc", "Cbz", "iPr", "tBu", "Alk", "Ac", "Ar", "Bn", "Bu", "Bz", "Cy", "Et", "Me",
    "Ms", "Ph", "Pr", "Tf", "Tr", "Ts", "Si", "R",
];

const SCRIPT_SCALE: f64 = 0.68;
const SUB_DROP: f64 = 0.17;
const SUPER_RISE: f64 = 0.38;

/// Tinta de una etiqueta ya colocada, en coordenadas de escena.
#[derive(Clone, Debug, Default)]
pub struct Label {
    pub prims: Vec<Prim>,
    /// Contorno aplanado de la tinta, para recortar los enlaces.
    outline: Vec<(Point, Point)>,
}

fn abbreviation(text: &str) -> Option<&'static str> {
    ABBREVIATIONS.into_iter().find(|abbr| text.starts_with(abbr))
}

fn symbol_at(text: &str) -> Option<&str> {
    let mut chars = text.char_indices();
    let (_, first) = chars.next()?;
    if !first.is_ascii_uppercase() {
        return None;
    }
    if let Some((_, second)) = chars.next().filter(|(_, c)| c.is_ascii_lowercase()) {
        let two = &text[..1 + second.len_utf8()];
        if is_element(two) {
            return Some(two);
        }
    }
    let one = &text[..1];
    is_element(one).then_some(one)
}

#[derive(Clone, Copy, PartialEq)]
enum Script {
    Normal,
    Sub,
    Super,
}

/// Carácter con su formato y su posición en el texto original.
struct Piece {
    text: String,
    script: Script,
    color: Color,
    /// Bytes que ocupa en la etiqueta; vacío si es un añadido.
    source: std::ops::Range<usize>,
}

fn format_label(text: &str, color: &dyn Fn(Option<&str>) -> Color) -> Vec<Piece> {
    let mut pieces: Vec<Piece> = Vec::new();
    let mut i = 0;
    let mut last = color(None);
    let mut push = |text: &str, script, color, at: usize| {
        pieces.push(Piece { text: text.replace('-', "−"), script, color, source: at..at + text.len() });
    };
    let trailing_charge = text.len() > 1 && text.ends_with(['+', '-']);
    while i < text.len() {
        let rest = &text[i..];
        let c = rest.chars().next().expect("no está vacío");
        if matches!(c, '_' | '^') {
            let run: String = rest[1..].chars().take_while(|c| c.is_alphanumeric()).collect();
            let run = if run.is_empty() { rest[1..].chars().take(1).collect() } else { run };
            push(&run, if c == '_' { Script::Sub } else { Script::Super }, last, i + 1);
            i += 1 + run.len();
        } else if c.is_ascii_digit() {
            let end = rest.find(|c: char| !c.is_ascii_digit()).unwrap_or(rest.len());
            push(&rest[..end], Script::Sub, last, i);
            i += end;
        } else if trailing_charge && i + 1 == text.len() {
            push(rest, Script::Super, last, i);
            i += 1;
        } else if let Some(abbr) = abbreviation(rest) {
            last = color(None);
            push(abbr, Script::Normal, last, i);
            i += abbr.len();
        } else if let Some(symbol) = symbol_at(rest) {
            last = color(Some(symbol));
            push(symbol, Script::Normal, last, i);
            i += symbol.len();
        } else {
            last = color(None);
            push(&rest[..c.len_utf8()], Script::Normal, last, i);
            i += c.len_utf8();
        }
    }
    pieces
}

/// Primer símbolo de la etiqueta: el átomo unido al resto de la molécula.
fn first_symbol(text: &str) -> Option<&str> {
    let start = text.find(|c: char| !matches!(c, '_' | '^' | ' ' | '('))?;
    let rest = &text[start..];
    if let Some(abbr) = abbreviation(rest) {
        return Some(&rest[..abbr.len()]);
    }
    if let Some(symbol) = symbol_at(rest) {
        return Some(symbol);
    }
    let mut end = rest.chars().next()?.len_utf8();
    end += rest[end..].chars().take_while(|c| c.is_lowercase()).map(char::len_utf8).sum::<usize>();
    Some(&rest[..end])
}

/// Divide una etiqueta de grupo en símbolos con sus subíndices.
fn group_tokens(label: &str) -> Option<Vec<(String, String)>> {
    let mut tokens = Vec::new();
    let mut rest = label;
    while !rest.is_empty() {
        let symbol = abbreviation(rest).or_else(|| symbol_at(rest))?;
        let mut end = symbol.len();
        while let Some(c) = rest[end..].chars().next() {
            if c.is_ascii_digit() {
                end += 1;
            } else if matches!(c, '_' | '^') {
                end += 1;
                end += rest[end..]
                    .chars()
                    .take_while(|c| c.is_alphanumeric())
                    .map(char::len_utf8)
                    .sum::<usize>();
            } else {
                break;
            }
        }
        tokens.push((symbol.to_owned(), rest[..end].to_owned()));
        rest = &rest[end..];
    }
    (!tokens.is_empty()).then_some(tokens)
}

fn move_anchor(label: &str, anchor: &str, first: bool) -> String {
    let at = if first { label.find(anchor) } else { label.rfind(anchor) };
    let Some(at) = at else { return label.to_owned() };
    let core = format!("{}{}", &label[..at], &label[at + anchor.len()..]);
    if first {
        format!("{anchor}{core}")
    } else {
        format!("{core}{anchor}")
    }
}

/// Ordena una etiqueta de grupo para que el átomo unido quede junto al enlace.
fn reflow_group(label: &str, open: Point, chosen: Option<&str>) -> (String, Option<String>) {
    let mut cleaned = label.trim();
    let mut charge = "";
    if cleaned.len() > 1 && cleaned.ends_with(['+', '-']) {
        (cleaned, charge) = cleaned.split_at(cleaned.len() - 1);
    }
    let tokens = group_tokens(cleaned);
    let anchor_first = chosen.is_some() || open.x >= -0.2;
    let single = tokens.as_ref().is_none_or(|t| t.len() < 2);
    if let Some(anchor) = chosen.filter(|anchor| cleaned.contains(anchor)) {
        let is_token = tokens.iter().flatten().any(|(symbol, _)| symbol == anchor);
        if single || !is_token {
            return (
                format!("{}{charge}", move_anchor(cleaned, anchor, anchor_first)),
                Some(anchor.to_owned()),
            );
        }
    }
    let Some(mut tokens) = tokens.filter(|t| t.len() >= 2) else {
        return (label.to_owned(), None);
    };
    let anchor = match chosen.filter(|anchor| tokens.iter().any(|(symbol, _)| symbol == anchor)) {
        Some(anchor) => {
            while tokens[0].0 != anchor {
                tokens.rotate_left(1);
            }
            anchor.to_owned()
        }
        None => tokens[0].0.clone(),
    };
    if !anchor_first {
        // Escrito hacia la izquierda, el grupo entero se lee al revés:
        // CH₂OH se escribe HOH₂C y OCH₃ se escribe H₃CO. Mover sólo el átomo
        // unido daría H₂OHC, que no es nada.
        tokens.reverse();
    }
    let text: String = tokens.into_iter().map(|(_, token)| token).collect();
    (format!("{text}{charge}"), Some(anchor))
}

/// Dirección libre alrededor de un átomo: opuesta a la suma de sus enlaces.
pub fn open_direction(graph: &MolGraph, id: AtomId) -> Point {
    let Some(atom) = graph.atom(id) else {
        return Point::default();
    };
    let vectors = |skip_hydrogen: bool| -> Vec<Point> {
        graph
            .neighbors(id)
            .filter(|(_, other)| !(skip_hydrogen && other.element == "H"))
            .filter_map(|(_, other)| direction(atom, other))
            .collect()
    };
    let mut around = vectors(true);
    if around.is_empty() {
        around = vectors(false);
    }
    let (x, y) = around.iter().fold((0.0, 0.0), |(x, y), v| (x - v.x, y - v.y));
    let length = f64::hypot(x, y);
    if x.abs() + y.abs() < 1e-3 || length <= 1e-6 {
        Point::default()
    } else {
        Point::new(x / length, y / length)
    }
}

pub(crate) fn direction(from: &Atom, to: &Atom) -> Option<Point> {
    let (dx, dy) = (to.x - from.x, to.y - from.y);
    let length = dx.hypot(dy);
    (length > 1e-6).then(|| Point::new(dx / length, dy / length))
}

/// Entorno de un nitrógeno que decide cómo se coloca su hidrógeno.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Nitrogen {
    Amine,
    Planar,
}

pub fn nitrogen_context(graph: &MolGraph, id: AtomId) -> Nitrogen {
    let conjugated = graph.neighbors(id).any(|(bond, neighbor)| {
        bond.is_aromatic
            || bond.order >= 2
            || graph
                .bonds_of(neighbor.id)
                .any(|other| other.is_aromatic || (other.order >= 2 && other.id != bond.id))
    });
    if conjugated {
        Nitrogen::Planar
    } else {
        Nitrogen::Amine
    }
}

pub fn is_visible(document: &Document, atom: &Atom) -> bool {
    atom.is_explicit
        || atom.isotope.is_some()
        || match atom.element.as_str() {
            "C" => document.settings().show_carbons,
            "H" => document.settings().show_hydrogens,
            _ => true,
        }
}

pub fn label_font(document: &Document, atom: &Atom) -> Font {
    let s = document.settings();
    let scale = atom.label_scale.unwrap_or(1.0).max(0.2);
    Font::resolve(&s.font_family, s.font_size * scale, s.font_bold, s.font_italic)
}

/// Hidrógenos que se escriben en la etiqueta.
pub fn inline_hydrogens(document: &Document, atom: &Atom) -> i32 {
    if !is_element(&atom.element) || atom.is_coordination_center || atom.element == "H" {
        return 0;
    }
    let graph = document.graph();
    let assigned = graph.assigned_hydrogens(atom.id);
    if document.settings().show_hydrogens {
        assigned
    } else {
        assigned + graph.implicit_hydrogens(atom.id)
    }
}

/// Coste de poner los hidrógenos a un lado: enlaces que cruzan el texto.
fn side_cost(graph: &MolGraph, atom: &Atom, font: Font, hydrogens: &str, prefix: bool, stroke: f64) -> f64 {
    let half = font.advance(&atom.element) / 2.0;
    let width = font.advance(hydrogens);
    let inner = (width * 0.12).min(1.0);
    let outer = (stroke * 1.6).max(2.0);
    let vertical = font.line_height() / 2.0 + (stroke * 1.2).max(1.5);
    let (left, right) = if prefix {
        (-half + inner - width - outer, -half + inner)
    } else {
        (half - inner, half - inner + width + outer)
    };
    let sign = if prefix { -1.0 } else { 1.0 };
    let mut cost = 0.0;
    for (_, other) in graph.neighbors(atom.id).filter(|(_, other)| other.element != "H") {
        let Some(u) = direction(atom, other) else { continue };
        let length = (other.x - atom.x).hypot(other.y - atom.y);
        match ray_box(left, right, -vertical, vertical, u) {
            Some(hit) if hit < length => {
                cost += 100.0 + (1.0 - hit / length.max(1.0)).max(0.0) * 25.0 + u.x.abs() * 10.0
            }
            _ => cost += (sign * u.x).max(0.0) * (u.x.abs() - u.y.abs() * 0.35).max(0.0) * 4.0,
        }
    }
    cost
}

fn ray_box(left: f64, right: f64, top: f64, bottom: f64, u: Point) -> Option<f64> {
    let (mut enter, mut exit) = (f64::NEG_INFINITY, f64::INFINITY);
    for (low, high, d) in [(left, right, u.x), (top, bottom, u.y)] {
        if d.abs() <= 1e-9 {
            if low > 0.0 || high < 0.0 {
                return None;
            }
            continue;
        }
        let (a, b) = (low / d, high / d);
        enter = enter.max(a.min(b));
        exit = exit.min(a.max(b));
    }
    if exit < enter || exit <= 1e-6 {
        None
    } else if enter > 1e-6 {
        Some(enter)
    } else {
        Some(exit)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Side {
    Right,
    Left,
    Above,
    Below,
}

/// Lado del hidrógeno de un NH: el que menos enlaces toca y más abierto queda.
fn hydrogen_side(graph: &MolGraph, atom: &Atom, boxes: &[(Side, kurbo::Rect)], upright: f64) -> Side {
    let open = open_direction(graph, atom.id);
    let mut best = (f64::INFINITY, Side::Right);
    for (index, (side, rect)) in boxes.iter().enumerate() {
        let rect = rect.inflate(1.3, 1.3);
        let blocked = graph.neighbors(atom.id).filter(|(_, other)| {
            let end = Point::new(other.x - atom.x, other.y - atom.y);
            segment_hits(rect, Point::default(), end)
        });
        let u = match side {
            Side::Right => Point::new(1.0, 0.0),
            Side::Left => Point::new(-1.0, 0.0),
            Side::Above => Point::new(0.0, -1.0),
            Side::Below => Point::new(0.0, 1.0),
        };
        let sideways = matches!(side, Side::Above | Side::Below);
        let cost = blocked.count() as f64 * 1000.0
            + (1.0 - (u.x * open.x + u.y * open.y)) * 90.0
            + if sideways { upright } else { 0.0 }
            + index as f64 * 0.01;
        if cost < best.0 {
            best = (cost, *side);
        }
    }
    best.1
}

pub(crate) fn segment_hits(rect: kurbo::Rect, a: Point, b: Point) -> bool {
    let (mut enter, mut exit) = (0.0f64, 1.0f64);
    for (low, high, from, d) in [(rect.x0, rect.x1, a.x, b.x - a.x), (rect.y0, rect.y1, a.y, b.y - a.y)] {
        if d.abs() <= 1e-9 {
            if from < low || from > high {
                return false;
            }
            continue;
        }
        let (s, t) = ((low - from) / d, (high - from) / d);
        enter = enter.max(s.min(t));
        exit = exit.min(s.max(t));
    }
    enter <= exit
}

struct Builder<'a> {
    font: Font,
    prims: Vec<(BezPath, Color)>,
    underline: bool,
    atom: &'a Atom,
}

impl Builder<'_> {
    fn put(&mut self, text: &str, font: Font, x: f64, y: f64, color: Color) {
        let mut path = Affine::translate((x, y)) * font.outline(text);
        if self.underline {
            let (y0, width) = (y + font.size * 0.11, font.advance(text));
            path.extend(kurbo::Rect::new(x, y0, x + width, y0 + font.size * 0.06).path_elements(0.1));
        }
        self.prims.push((path, color));
    }

    /// Escribe una fila de piezas con la línea base en `y`.
    fn row(&mut self, pieces: &[Piece], mut x: f64, y: f64) {
        for piece in pieces {
            let (font, dy) = self.script(piece.script);
            self.put(&piece.text, font, x, y + dy, piece.color);
            x += font.advance(&piece.text);
        }
    }

    fn script(&self, script: Script) -> (Font, f64) {
        match script {
            Script::Normal => (self.font, 0.0),
            Script::Sub => (self.font.scaled(SCRIPT_SCALE), self.font.size * SUB_DROP),
            Script::Super => (self.font.scaled(SCRIPT_SCALE), -self.font.size * SUPER_RISE),
        }
    }

    fn width(&self, pieces: &[Piece]) -> f64 {
        pieces.iter().map(|p| self.script(p.script).0.advance(&p.text)).sum()
    }

    fn ink(&self) -> kurbo::Rect {
        self.prims.iter().map(|(path, _)| path.bounding_box()).reduce(|a, b| a.union(b)).unwrap_or_default()
    }

    fn finish(self) -> Label {
        let place = Affine::translate((self.atom.x, self.atom.y));
        let mut label = Label::default();
        for (mut path, color) in self.prims {
            path.apply_affine(place);
            label.add_outline(&path);
            label.prims.push(Prim::fill(path, color));
        }
        label
    }
}

fn charge_text(charge: i32) -> String {
    let sign = if charge > 0 { '+' } else { '−' };
    if charge.abs() == 1 {
        sign.to_string()
    } else {
        format!("{}{sign}", charge.abs())
    }
}

/// Construye la etiqueta de un átomo; `None` si no se dibuja nada.
pub fn build(document: &Document, atom: &Atom, style: &DrawingStyle) -> Option<Label> {
    let graph = document.graph();
    let settings = document.settings();
    let font = label_font(document, atom);
    let bare = graph.incident(atom.id).is_empty();
    let visible = is_visible(document, atom) || (bare && (atom.charge != 0 || atom.radical_electrons > 0));
    if !visible && atom.charge == 0 && atom.radical_electrons == 0 {
        return None;
    }
    let plain = |symbol: Option<&str>| {
        if atom.is_coordination_center || !settings.use_element_colors {
            Color::BLACK
        } else {
            Color::parse(element_color(symbol.unwrap_or(""))).unwrap_or(Color::BLACK)
        }
    };
    let mut builder = Builder { font, prims: Vec::new(), underline: settings.font_underline, atom };
    let baseline = font.cap_height() / 2.0;
    if visible {
        let hydrogens = inline_hydrogens(document, atom);
        let h_text = match hydrogens {
            0 => String::new(),
            1 => "H".to_owned(),
            n => format!("H{n}"),
        };
        let chosen = document.label_anchors().get(&atom.id).map(String::as_str);
        let known = is_element(&atom.element) || hydrogen_group(&atom.element).is_some();
        let separate = atom.element == "N" && hydrogens > 0 && atom.isotope.is_none();
        let (text, anchor) = if !known {
            let (text, anchor) = reflow_group(&atom.element, open_direction(graph, atom.id), chosen);
            (text, anchor.or_else(|| chosen.map(str::to_owned)))
        } else if separate || h_text.is_empty() {
            (atom.element.clone(), None)
        } else {
            let cost = |prefix| side_cost(graph, atom, font, &h_text, prefix, style.stroke);
            let (before, after) = (cost(true), cost(false));
            let prefix = if (before - after).abs() > 0.5 {
                before < after
            } else {
                open_direction(graph, atom.id).x < -0.2
            };
            if prefix {
                (format!("{h_text}{}", atom.element), Some(atom.element.clone()))
            } else {
                (format!("{}{h_text}", atom.element), None)
            }
        };
        let mut pieces = format_label(&text, &plain);
        let anchor = anchor.as_deref().or_else(|| first_symbol(&text)).unwrap_or(&text);
        let at = text.rfind(anchor).unwrap_or(0);
        if let Some(isotope) = atom.isotope {
            let index = pieces.iter().position(|p| p.source.end > at).unwrap_or(0);
            let color = pieces.get(index).map_or(Color::BLACK, |p| p.color);
            pieces.insert(
                index,
                Piece { text: isotope.to_string(), script: Script::Super, color, source: 0..0 },
            );
        }
        // El centro óptico del átomo unido queda sobre el vértice.
        let index = pieces.iter().position(|p| p.source.end > at && !p.source.is_empty()).unwrap_or(0);
        let mut center = builder.width(&pieces[..index]);
        if let Some(piece) = pieces.get(index) {
            let (font, _) = builder.script(piece.script);
            let skip = at.saturating_sub(piece.source.start).min(piece.text.len());
            let inside = piece.text.get(..skip).unwrap_or("");
            center += font.advance(inside) + font.ink(anchor).center().x;
        }
        if atom.is_coordination_center {
            center = builder.width(&pieces) / 2.0;
        }
        builder.row(&pieces, -center, baseline);
        if separate {
            place_hydrogens(graph, &mut builder, &h_text, baseline, plain(Some("H")));
        }
    }
    let error_free = plain(None);
    add_electrons(graph, &mut builder, visible, error_free);
    Some(builder.finish())
}

/// Coloca el H de un nitrógeno en el hueco entre sus enlaces.
fn place_hydrogens(graph: &MolGraph, builder: &mut Builder<'_>, text: &str, baseline: f64, color: Color) {
    let font = builder.font;
    let nitrogen = builder.ink();
    let gap = font.size * 0.10;
    let pieces = format_label(text, &|_| color);
    let width = builder.width(&pieces);
    let bearing = font.ink("H").x0;
    let h_ink = font.ink("H");
    let cap = font.cap_height();
    let row = |x: f64, y: f64| {
        kurbo::Rect::new(x, y - cap, x + width, y + if text.len() > 1 { cap * 0.3 } else { 0.0 })
    };
    let centered = nitrogen.center().x - h_ink.center().x;
    let right = nitrogen.x1 + gap - bearing;
    let left = nitrogen.x0 - gap - width + if text.len() > 1 { 0.0 } else { font.advance("H") - h_ink.x1 };
    let below = nitrogen.y1 + gap * 1.7 + cap;
    let mut above = nitrogen.y0 - gap * 1.7;
    if text.len() > 1 {
        above -= cap * 0.3;
    }
    let mut boxes = vec![(Side::Right, row(right, baseline)), (Side::Left, row(left, baseline))];
    if text.len() == 1 || nitrogen_context(graph, builder.atom.id) == Nitrogen::Planar {
        boxes.push((Side::Above, row(centered, above)));
        boxes.push((Side::Below, row(centered, below)));
    }
    // Un NH2 se escribe en una línea, no apilado: «NH2» se lee como una
    // palabra y apilarlo sólo se justifica cuando los dos lados están
    // ocupados, como en el N-H de un anillo. El recargo deja ganar a la
    // vertical sólo si enfrente hay un enlace, que cuesta mucho más.
    let upright = if text.len() > 1 { 400.0 } else { 0.0 };
    let (x, y) = match hydrogen_side(graph, builder.atom, &boxes, upright) {
        Side::Right => (right, baseline),
        Side::Left => (left, baseline),
        Side::Above => (centered, above),
        Side::Below => (centered, below),
    };
    builder.row(&pieces, x, y);
}

/// Carga formal y electrones desapareados, donde no los cruce un enlace.
fn add_electrons(graph: &MolGraph, builder: &mut Builder<'_>, visible: bool, color: Color) {
    let (atom, font) = (builder.atom, builder.font);
    if atom.charge == 0 && atom.radical_electrons == 0 {
        return;
    }
    let bonds: Vec<Point> =
        graph.neighbors(atom.id).map(|(_, other)| Point::new(other.x - atom.x, other.y - atom.y)).collect();
    // Sin etiqueta —un carbono oculto con carga— no hay símbolo del que ser
    // exponente: el signo se escribe casi del tamaño del elemento y se
    // aparta del vértice, o queda encima de los enlaces y no se lee.
    let room = if visible { 0.0 } else { font.size * 0.5 };
    let ink = if visible { builder.ink() } else { kurbo::Rect::new(-room, -room, room, room) };
    let mut taken: Vec<kurbo::Rect> = Vec::new();
    let small = font.scaled(if visible { SCRIPT_SCALE * 1.05 } else { 0.9 });
    let pad = font.size * 0.05;
    let mut place = |size: (f64, f64)| -> kurbo::Rect {
        let (w, h) = size;
        let cap_top = ink.y0;
        // Posición y preferencia: arriba a la derecha, como en los textos.
        let candidates = [
            (ink.x1 + pad, cap_top - h * 0.45, 0.0),
            (ink.center().x - w / 2.0, ink.y0 - h - pad * 2.5, 1.0),
            (ink.x1 + pad * 2.0, ink.center().y - h / 2.0, 1.2),
            (ink.x0 - pad - w, cap_top - h * 0.45, 1.5),
            (ink.center().x - w / 2.0, ink.y1 + pad * 2.5, 3.0),
            (ink.x1 + pad, ink.y1 - h * 0.55, 3.2),
            (ink.x0 - pad - w, ink.y1 - h * 0.55, 3.5),
        ];
        let boxed = candidates.map(|(x, y, cost)| (kurbo::Rect::new(x, y, x + w, y + h), cost));
        let cost = |(rect, preference): &(kurbo::Rect, f64)| {
            let crossed = bonds.iter().filter(|end| segment_hits(*rect, Point::default(), **end)).count();
            let near = |m: f64| {
                let grown = rect.inflate(m, m);
                bonds.iter().filter(|end| segment_hits(grown, Point::default(), **end)).count() as f64
            };
            let covered = taken.iter().filter(|other| rect.intersect(**other).area() > 0.0).count();
            preference + crossed as f64 * 4.0 + near(1.2) * 0.9 + near(2.2) * 0.3 + covered as f64 * 20.0
        };
        let best = &boxed.iter().min_by(|a, b| cost(a).total_cmp(&cost(b))).expect("hay candidatos").0;
        taken.push(*best);
        *best
    };
    let radius = font.size * 0.085;
    // Un radical con carga se escribe de una pieza, el punto delante del
    // signo: NH₂•⁺. Separados, el punto se queda sobre un hidrógeno y parece
    // suyo, cuando el electrón es del nitrógeno.
    let together = atom.charge != 0 && (1..=2).contains(&atom.radical_electrons);
    if together {
        let text = charge_text(atom.charge);
        let bounds = small.ink(&text);
        let dots = atom.radical_electrons;
        let width = radius * 2.0 + f64::from(dots - 1) * radius * 3.4;
        let gap = radius * 1.2;
        let height = bounds.height().max(bounds.width().min(small.size * 0.5)).max(radius * 2.0);
        let rect = place((width + gap + bounds.width(), height));
        for i in 0..dots {
            let center = (rect.x0 + radius + f64::from(i) * radius * 3.4, rect.center().y);
            builder.prims.push((kurbo::Circle::new(center, radius).to_path(0.01), color));
        }
        let y = rect.center().y - bounds.center().y;
        builder.put(&text, small, rect.x0 + width + gap - bounds.x0, y, color);
    } else if atom.charge != 0 {
        let text = charge_text(atom.charge);
        let bounds = small.ink(&text);
        let rect = place((bounds.width(), bounds.height().max(bounds.width().min(small.size * 0.5))));
        let y = rect.center().y - bounds.center().y;
        builder.put(&text, small, rect.x0 - bounds.x0, y, color);
    }
    let mut left = if together { 0 } else { atom.radical_electrons.clamp(0, 4) };
    while left > 0 {
        let pair = left.min(2);
        left -= pair;
        let width = radius * 2.0 + f64::from(pair - 1) * radius * 3.4;
        let rect = place((width, radius * 2.0));
        for i in 0..pair {
            let center = (rect.x0 + radius + f64::from(i) * radius * 3.4, rect.center().y);
            builder.prims.push((kurbo::Circle::new(center, radius).to_path(0.01), color));
        }
    }
}

impl Label {
    fn add_outline(&mut self, path: &BezPath) {
        let mut start = kurbo::Point::ZERO;
        let mut current = kurbo::Point::ZERO;
        let p = |q: kurbo::Point| Point::new(q.x, q.y);
        kurbo::flatten(path.iter(), 0.15, |el| match el {
            PathEl::MoveTo(to) => {
                start = to;
                current = to;
            }
            PathEl::LineTo(to) => {
                self.outline.push((p(current), p(to)));
                current = to;
            }
            PathEl::ClosePath => {
                self.outline.push((p(current), p(start)));
                current = start;
            }
            _ => {}
        });
    }

    /// Caja de la tinta de la etiqueta, en coordenadas del documento.
    pub fn box_at(&self, origin: Point) -> Option<kurbo::Rect> {
        let mut edges = self.outline.iter().flat_map(|(a, b)| [a, b]);
        let first = edges.next()?;
        let mut box_of = kurbo::Rect::new(first.x, first.y, first.x, first.y);
        for point in edges {
            box_of = box_of.union(kurbo::Rect::new(point.x, point.y, point.x, point.y));
        }
        Some(box_of + kurbo::Vec2::new(origin.x, origin.y))
    }

    /// Tramo del segmento que entra en la etiqueta, de 0 a 1, o nada si pasa
    /// de largo. Se usa la caja de la tinta con un respiro alrededor: es lo
    /// que hace un buen editor químico, y recortar contra la silueta exacta
    /// dejaría dientes en el trazo.
    pub fn blocks(&self, origin: Point, from: Point, to: Point, gap: f64) -> Option<(f64, f64)> {
        blocks_box(self.box_at(origin)?, from, to, gap)
    }
}

/// Lo mismo, con la caja del rótulo ya calculada.
///
/// Calcular la caja recorre el contorno de las letras, así que al cortar los
/// enlaces de un dibujo grande contra todos los rótulos se repetía ese
/// recorrido cientos de miles de veces. La caja se calcula una vez por
/// rótulo y aquí sólo se cruza con el segmento.
pub fn blocks_box(box_of: kurbo::Rect, from: Point, to: Point, gap: f64) -> Option<(f64, f64)> {
    {
        let box_of = box_of.inflate(gap, gap);
        let (dx, dy) = (to.x - from.x, to.y - from.y);
        let mut near: f64 = 0.0;
        let mut far: f64 = 1.0;
        for (start, delta, low, high) in
            [(from.x, dx, box_of.x0, box_of.x1), (from.y, dy, box_of.y0, box_of.y1)]
        {
            if delta.abs() < 1e-9 {
                if start < low || start > high {
                    return None;
                }
                continue;
            }
            let (one, two) = ((low - start) / delta, (high - start) / delta);
            near = near.max(one.min(two));
            far = far.min(one.max(two));
        }
        (near < far).then_some((near, far))
    }
}

impl Label {
    /// Alcance de la tinta en la dirección `u` dentro de la banda lateral
    /// `[low, high]` que ocupará un enlace; `None` si no la toca.
    pub fn reach(&self, origin: Point, u: Point, low: f64, high: f64) -> Option<f64> {
        let mut best: Option<f64> = None;
        for (a, b) in &self.outline {
            let along = |p: &Point| (p.x - origin.x) * u.x + (p.y - origin.y) * u.y;
            let across = |p: &Point| -(p.x - origin.x) * u.y + (p.y - origin.y) * u.x;
            let (ta, tb, sa, sb) = (along(a), along(b), across(a), across(b));
            if (sa < low && sb < low) || (sa > high && sb > high) {
                continue;
            }
            let at = |s: f64| {
                if (sb - sa).abs() < 1e-12 {
                    ta.max(tb)
                } else {
                    ta + (tb - ta) * ((s - sa) / (sb - sa))
                }
            };
            let from = if sa < low {
                at(low)
            } else if sa > high {
                at(high)
            } else {
                ta
            };
            let to = if sb < low {
                at(low)
            } else if sb > high {
                at(high)
            } else {
                tb
            };
            let reach = from.max(to);
            best = Some(best.map_or(reach, |value: f64| value.max(reach)));
        }
        best.filter(|value| *value > 0.0)
    }
}

/// Átomos que cambian de aspecto al modificar otro: el propio y sus vecinos.
pub fn affected(graph: &MolGraph, atoms: &HashSet<AtomId>) -> HashSet<AtomId> {
    let mut result = atoms.clone();
    for id in atoms {
        result.extend(graph.neighbors(*id).map(|(_, atom)| atom.id));
    }
    result
}

/// Un enlace de coordinación no une etiquetas.
pub fn counts_as_neighbor(bond: &Bond) -> bool {
    bond.style != BondStyle::Interaction
}
