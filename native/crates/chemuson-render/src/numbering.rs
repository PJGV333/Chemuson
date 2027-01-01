//! Números de átomos y estructuras junto al dibujo.

use std::collections::BTreeMap;

use chemuson_document::numbering::level_color;
use chemuson_document::{Atom, AtomId, Document, MolGraph, Point};
use kurbo::{Affine, Rect};

use crate::font::Font;
use crate::label::{direction, segment_hits};
use crate::molecule::Layout;
use crate::scene::{Color, Node, ObjectRef, Prim};

const INK: Color = Color::rgb(0x1f, 0x29, 0x33);
const LEVEL: f64 = 35.0;

/// Hueco entre dos enlaces consecutivos de un átomo.
#[derive(Clone, Copy)]
struct Gap {
    toward: Point,
    half: f64,
    /// Una de sus paredes es un enlace doble, que ocupa más.
    double: bool,
    inside_ring: bool,
}

/// Si dos vecinos de `atom` están también unidos por otro camino corto.
fn share_ring(graph: &MolGraph, atom: AtomId, a: AtomId, b: AtomId) -> bool {
    let mut seen = vec![atom, a];
    let mut edge = vec![a];
    for _ in 0..6 {
        let mut next = Vec::new();
        for (_, other) in edge.iter().flat_map(|id| graph.neighbors(*id)) {
            if other.id == b {
                return true;
            }
            if !seen.contains(&other.id) {
                seen.push(other.id);
                next.push(other.id);
            }
        }
        edge = next;
    }
    false
}

/// Mejor hueco para el número: ancho, fuera de los anillos y sin dobles enlaces.
fn best_gap(graph: &MolGraph, atom: &Atom) -> Gap {
    let turn = std::f64::consts::TAU;
    let gap = |from: f64, width: f64| {
        let middle = from + width / 2.0;
        Gap {
            toward: Point::new(middle.cos(), middle.sin()),
            half: width / 2.0,
            double: false,
            inside_ring: false,
        }
    };
    let mut around: Vec<(f64, AtomId, bool)> = graph
        .neighbors(atom.id)
        .filter_map(|(bond, other)| {
            let u = direction(atom, other)?;
            Some((u.y.atan2(u.x), other.id, bond.shown_order() > 1))
        })
        .collect();
    around.sort_by(|a, b| a.0.total_cmp(&b.0));
    let gaps: Vec<Gap> = (0..around.len())
        .map(|i| {
            let (from, a, first) = around[i];
            let (to, b, second) =
                around.get(i + 1).copied().unwrap_or((around[0].0 + turn, around[0].1, around[0].2));
            let double = first || second;
            let inside_ring = a != b && share_ring(graph, atom.id, a, b);
            Gap { double, inside_ring, ..gap(from, to - from) }
        })
        .collect();
    let widest = gaps.iter().map(|g| g.half).fold(0.0, f64::max);
    // Entre huecos parecidos se prefiere el despejado; a igualdad, arriba a la derecha.
    let score = |g: &Gap| {
        let clear = f64::from(u8::from(!g.inside_ring)) * 4.0 + f64::from(u8::from(!g.double)) * 2.0;
        clear + (g.toward.x - g.toward.y) * 0.5
    };
    let similar = gaps.into_iter().filter(|g| g.half > widest - 0.3);
    similar.max_by(|a, b| score(a).total_cmp(&score(b))).unwrap_or_else(|| gap(-turn * 5.0 / 8.0, turn))
}

fn text(font: Font, value: &str, center: Point, color: Color) -> Prim {
    let ink = font.ink(value);
    let place = Affine::translate((center.x - ink.center().x, center.y - ink.center().y));
    Prim::fill(place * font.outline(value), color)
}

/// Dónde ha quedado: el centro de su tinta.
#[derive(Clone, Copy)]
struct Spot {
    atom: AtomId,
    center: Point,
    width: f64,
    height: f64,
}

impl Spot {
    fn area(&self) -> Rect {
        Rect::from_center_size((self.center.x, self.center.y), (self.width, self.height))
    }
}

/// Los números que se digan, que no están en el documento, dibujados con el mismo criterio que los que
/// sí.
pub fn nodes(document: &Document, tags: &[(AtomId, String, Color)], size: f64, gap: f64) -> Vec<Node> {
    let pen = crate::style::current();
    Layout::new(document, &pen).numbered(tags, size, gap)
}

/// Un tramo de lo que está dibujado, y la mitad de su grueso.
#[derive(Clone, Copy)]
struct Stroke {
    from: Point,
    to: Point,
    half: f64,
}

/// Los tramos de una figura, con las curvas hechas de rectas.
fn strokes(prim: &Prim, out: &mut Vec<Stroke>) {
    let (path, half) = match prim {
        Prim::Stroke { path, width, .. } => (path, width / 2.0),
        Prim::Fill { path, .. } => (path, 0.0),
        Prim::Image { .. } => return,
    };
    let (mut start, mut last) = (Point::new(0.0, 0.0), Point::new(0.0, 0.0));
    kurbo::flatten(path.iter(), 0.2, |element| match element {
        kurbo::PathEl::MoveTo(to) => (start, last) = (Point::new(to.x, to.y), Point::new(to.x, to.y)),
        kurbo::PathEl::LineTo(to) => {
            let to = Point::new(to.x, to.y);
            out.push(Stroke { from: last, to, half });
            last = to;
        }
        kurbo::PathEl::ClosePath => out.push(Stroke { from: last, to: start, half }),
        _ => {}
    });
}

/// Cuánto estorba lo que ya hay a un número puesto ahí: cuenta lo que pisa.
fn crowding(area: Rect, lines: &[Stroke], boxes: &[Rect]) -> f64 {
    let over_line = |line: &&Stroke| segment_hits(area.inflate(line.half, line.half), line.from, line.to);
    let hit = lines.iter().filter(over_line).count() as f64;
    let over = |other: &Rect| {
        let both = area.intersect(*other);
        // Un cruce sin área no es un cruce: `intersect` da un punto si no se tocan.
        (both.width() * both.height() / area.area().max(1e-9)).min(1.0)
    };
    hit + 2.0 * boxes.iter().map(over).sum::<f64>()
}

impl Layout<'_> {
    fn numbered(&self, tags: &[(AtomId, String, Color)], size: f64, gap: f64) -> Vec<Node> {
        let (document, ..) = self.parts();
        let font = Font::resolve(&document.settings().font_family, size, false, false);
        let said: BTreeMap<AtomId, (&str, Color)> =
            tags.iter().map(|(id, text, color)| (*id, (text.as_str(), *color))).collect();
        let node = |spot: Spot| {
            let (value, color) = said[&spot.atom];
            let opacity = document.graph().atom(spot.atom).map_or(1.0, |atom| self.atom_opacity(atom));
            let prims = vec![text(font, value, spot.center, color)];
            Node::new(ObjectRef::Number(spot.atom), LEVEL, opacity, prims)
        };
        self.place(tags, size, gap).into_iter().map(node).collect()
    }

    /// El sitio de siempre si está libre; si no, el más despejado de alrededor.
    fn place(&self, tags: &[(AtomId, String, Color)], size: f64, gap: f64) -> Vec<Spot> {
        let (document, style, labels) = self.parts();
        let graph = document.graph();
        let font = Font::resolve(&document.settings().font_family, size, false, false);
        let atoms: Vec<&Atom> = graph.atoms().collect();
        // Lo que se dibuja de verdad: las dos rayas de un doble, la cuña entera y no su eje.
        let mut lines: Vec<Stroke> = Vec::new();
        for node in graph.bonds().filter_map(|bond| self.bond_node(bond)).chain(self.ring_nodes()) {
            node.prims.iter().for_each(|prim| strokes(prim, &mut lines));
        }
        let inks: Vec<Rect> = labels.values().filter_map(|label| label.ink_box()).collect();
        let mut spots: Vec<Spot> = Vec::new();
        for (id, text, _) in tags {
            let Some(atom) = graph.atom(*id) else { continue };
            let ink = font.ink(text);
            let origin = Point::new(atom.x, atom.y);
            let at = |center: Point| Spot { atom: atom.id, center, width: ink.width(), height: ink.height() };
            let radius = ink.width().hypot(ink.height()) / 2.0;
            let usual = at(self.usual(atom, radius, gap));
            // Sólo cuenta lo que puede llegar a tocarlo.
            let reach = (usual.center.distance(origin) + radius) * 2.5;
            let near = |p: Point, more: f64| p.distance(origin) < reach + more;
            let close = |line: &&Stroke| {
                let middle = Point::new((line.from.x + line.to.x) / 2.0, (line.from.y + line.to.y) / 2.0);
                near(middle, line.from.distance(line.to) / 2.0 + line.half)
            };
            let around: Vec<Stroke> = lines.iter().filter(close).copied().collect();
            let boxed =
                |r: &Rect| near(Point::new(r.center().x, r.center().y), r.width().hypot(r.height()) / 2.0);
            let mut boxes: Vec<Rect> = inks.iter().copied().filter(boxed).collect();
            boxes.extend(spots.iter().map(|spot| spot.area().inflate(0.6, 0.6)).filter(boxed));
            // Más cerca de otro átomo que del suyo se lee como el número del otro.
            let stolen = |center: Point| {
                let own = center.distance(origin);
                let taken = |other: &&Atom| {
                    other.id != atom.id && Point::new(other.x, other.y).distance(center) < own
                };
                if atoms.iter().any(taken) {
                    1.5
                } else {
                    0.0
                }
            };
            let cost = |spot: &Spot| crowding(spot.area(), &around, &boxes) + stolen(spot.center);
            let mut best = (cost(&usual), usual);
            if best.0 > 1e-3 {
                let first = usual.center.distance(origin).max(radius + style.stroke);
                for (ring, times) in [1.0, 0.8, 1.25, 1.5, 1.75].into_iter().enumerate() {
                    for step in 0..32 {
                        let angle = f64::from(step) * std::f64::consts::TAU / 32.0;
                        let far = first * times;
                        let center = Point::new(origin.x + far * angle.cos(), origin.y + far * angle.sin());
                        // Más lejos es peor.
                        let spot = at(center);
                        let total = cost(&spot) + 0.05 * ring as f64;
                        if total + 1e-9 < best.0 {
                            best = (total, spot);
                        }
                    }
                }
            }
            spots.push(best.1);
        }
        spots
    }

    /// El centro del mejor hueco entre los enlaces de un átomo.
    fn usual(&self, atom: &Atom, radius: f64, gap: f64) -> Point {
        let (document, style, labels) = self.parts();
        let Gap { toward: u, half, double, inside_ring } = best_gap(document.graph(), atom);
        // Lo justo para no tocar los enlaces que cierran el hueco.
        let line = if double && half < 1.2 {
            style.stroke * 2.0 + if inside_ring { 2.0 } else { 0.0 }
        } else {
            style.stroke / 2.0
        };
        let room = radius + line + 1.0;
        let mut far = room / half.min(std::f64::consts::FRAC_PI_2).sin().max(0.35);
        let origin = Point::new(atom.x, atom.y);
        if let Some(reach) = labels.get(&atom.id).and_then(|l| l.reach(origin, u, -radius, radius)) {
            far = far.max(reach + radius + 1.0);
        }
        let far = far + gap;
        Point::new(origin.x + u.x * far, origin.y + u.y * far)
    }

    pub fn number_nodes(&self) -> Vec<Node> {
        let (document, ..) = self.parts();
        let mode = document.settings().numbering;
        let mut nodes = Vec::new();
        if mode.is_off() {
            return nodes;
        }
        let (graph, numbers) = (document.graph(), document.numbers());
        let family = &document.settings().font_family;
        if mode.atoms() {
            let settings = document.settings();
            let (written, marks) = (document.atom_numbers(), document.number_marks());
            let stale = document.stale_numbers();
            // El número escrito manda: es el que puso el motor de nombres o el que escribió quien
            // dibuja. Si un átomo no lo tiene, no se le inventa uno por posición: la numeración escrita
            // es de la molécula, no del orden del dibujo. Y el de un nombre que ya no es el de la
            // molécula no se enseña.
            let value = |atom: &Atom| match written.get(&atom.id) {
                Some(_) if stale.contains(&atom.id) => None,
                Some(text) => Some(text.clone()),
                None if !written.is_empty() => None,
                None => Some(numbers.atoms[&atom.id].to_string()),
            };
            let color = |atom: AtomId| {
                let level = usize::from(marks.get(&atom)?.level);
                Color::parse(level_color(&settings.number_colors, level)?)
            };
            let tags: Vec<(AtomId, String, Color)> = graph
                .atoms()
                .filter_map(|atom| Some((atom.id, value(atom)?, color(atom.id).unwrap_or(INK))))
                .collect();
            nodes.extend(self.numbered(&tags, settings.number_size, settings.number_gap));
        }
        if mode.structures() {
            let font = Font::resolve(family, 11.0, true, false);
            for molecule in graph.components() {
                let atoms = || molecule.iter().filter_map(|id| graph.atom(*id));
                let Some(first) = atoms().next() else { continue };
                let (left, right) = atoms().fold((f64::MAX, f64::MIN), |(l, r), a| (l.min(a.x), r.max(a.x)));
                let bottom = atoms().map(|a| a.y).fold(f64::MIN, f64::max);
                let value = numbers.structures[&first.id].to_string();
                let gap = if mode.atoms() { 30.0 } else { 24.0 };
                let prims = vec![text(font, &value, Point::new((left + right) / 2.0, bottom + gap), INK)];
                nodes.push(Node::new(ObjectRef::Number(first.id), LEVEL, self.atom_opacity(first), prims));
            }
        }
        nodes
    }
}
