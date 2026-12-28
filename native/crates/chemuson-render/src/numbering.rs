//! Números de átomos y estructuras junto al dibujo.

use chemuson_document::{Atom, AtomId, MolGraph, Point};
use kurbo::Affine;

use crate::font::Font;
use crate::label::direction;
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

fn text(font: Font, value: &str, center: Point) -> Prim {
    let ink = font.ink(value);
    let place = Affine::translate((center.x - ink.center().x, center.y - ink.center().y));
    Prim::fill(place * font.outline(value), INK)
}

impl Layout<'_> {
    pub fn number_nodes(&self) -> Vec<Node> {
        let (document, style, labels) = self.parts();
        let mode = document.settings().numbering;
        let mut nodes = Vec::new();
        if mode.is_off() {
            return nodes;
        }
        let (graph, numbers) = (document.graph(), document.numbers());
        let family = &document.settings().font_family;
        if mode.atoms() {
            let font = Font::resolve(family, 6.5, false, false);
            let written = document.atom_numbers();
            for atom in graph.atoms() {
                // El número escrito manda: es el que puso el motor de nombres
                // o el que escribió quien dibuja. Si un átomo no lo tiene, no
                // se le inventa uno por posición: la numeración escrita es de
                // la molécula, no del orden del dibujo.
                let value = match written.get(&atom.id) {
                    Some(text) => text.clone(),
                    None if !written.is_empty() => continue,
                    None => numbers.atoms[&atom.id].to_string(),
                };
                let ink = font.ink(&value);
                let radius = ink.width().hypot(ink.height()) / 2.0;
                let Gap { toward: u, half, double, inside_ring } = best_gap(graph, atom);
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
                let center = Point::new(origin.x + u.x * far, origin.y + u.y * far);
                let prims = vec![text(font, &value, center)];
                nodes.push(Node::new(ObjectRef::Number(atom.id), LEVEL, self.atom_opacity(atom), prims));
            }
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
                let prims = vec![text(font, &value, Point::new((left + right) / 2.0, bottom + gap))];
                nodes.push(Node::new(ObjectRef::Number(first.id), LEVEL, self.atom_opacity(first), prims));
            }
        }
        nodes
    }
}
