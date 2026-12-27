//! Cambios químicos elementales sobre el documento. Cada función forma un
//! paso de deshacer, o parte del paso que ya esté abierto.

use std::collections::BTreeSet;

use chemuson_document::elements::hydrogen_group;
use chemuson_document::{Atom, AtomId, Bond, BondId, BondStereo, BondStyle, Document, Point};

use crate::angles::{self, endpoint};
use crate::placement::{donor, is_dative, position};
use crate::tool::{BondSpec, RingSpec};
use crate::{kekule, labels};

fn shape(bond: &mut Bond, spec: &BondSpec) {
    bond.order = if spec.style != BondStyle::Plain || spec.aromatic { 1 } else { spec.order };
    bond.style = spec.style;
    bond.stereo = spec.stereo;
    bond.is_aromatic = spec.aromatic;
    bond.display_order = None;
    // Quien traza un doble enlace declara su geometría.
    bond.ez_from_drawing = bond.order == 2;
}

/// Une dos átomos, o cambia el enlace que ya tuvieran.
pub fn connect(
    document: &mut Document,
    a: AtomId,
    b: AtomId,
    spec: &BondSpec,
    curve: Option<(f64, f64)>,
) -> Option<BondId> {
    if let Some(existing) = document.graph().bond_between(a, b).map(|bond| bond.id) {
        restyle(document, existing, spec, Some(a));
        return Some(existing);
    }
    let mut bond = Bond::new(a, b);
    shape(&mut bond, spec);
    if is_dative(spec.style) {
        bond.donor_atom_id = Some(donor(document.graph(), a, b, Some(a)));
    }
    if spec.style == BondStyle::Flex {
        (bond.flex_curve_1, bond.flex_curve_2) = curve.unwrap_or((0.22, 0.22)).into_options();
    }
    document.begin("Dibujar enlace");
    let id = document.add_bond(bond);
    if spec.aromatic {
        kekule::apply(document, Some(&BTreeSet::from([a, b])));
    }
    document.commit();
    id
}

trait IntoOptions {
    fn into_options(self) -> (Option<f64>, Option<f64>);
}
impl IntoOptions for (f64, f64) {
    fn into_options(self) -> (Option<f64>, Option<f64>) {
        (Some(self.0), Some(self.1))
    }
}

/// Aplica la herramienta de enlace a uno existente. `from` es el extremo por
/// el que se señaló y decide hacia dónde se abre una cuña.
pub fn restyle(document: &mut Document, id: BondId, spec: &BondSpec, from: Option<AtomId>) {
    let Some(bond) = document.graph().bond(id).cloned() else {
        return;
    };
    let ends = BTreeSet::from([bond.a1_id, bond.a2_id]);
    let graph = document.graph();
    let donated = is_dative(spec.style).then(|| donor(graph, bond.a1_id, bond.a2_id, bond.donor_atom_id));
    let was_aromatic = bond.is_aromatic;
    document.begin("Cambiar enlace");
    document.edit_bond(id, |edited| {
        let fancy = bond.style != BondStyle::Plain || bond.stereo != BondStereo::None;
        if spec.cycles && fancy {
            shape(edited, &BondSpec::plain(1));
        } else if spec.cycles {
            let order = if bond.is_aromatic { bond.shown_order() } else { bond.order };
            shape(edited, &BondSpec::plain(if order >= 3 { 1 } else { order + 1 }));
        } else {
            let directional = matches!(spec.style, BondStyle::Wedge | BondStyle::Hashed);
            let repeated = directional && bond.style == spec.style;
            // Repetir la misma cuña sobre un enlace la invierte.
            let start = from.unwrap_or(bond.a1_id);
            if directional && (start != bond.a1_id) != (repeated && from.is_none()) {
                (edited.a1_id, edited.a2_id) = (bond.a2_id, bond.a1_id);
            }
            let keep_ring = bond.is_aromatic && !spec.aromatic && spec.style != BondStyle::Plain;
            shape(edited, spec);
            if keep_ring {
                edited.is_aromatic = true;
                edited.order = bond.order;
                edited.display_order = bond.display_order;
            }
            edited.donor_atom_id = donated;
            if spec.style == BondStyle::Flex {
                edited.flex_curve_1 = bond.flex_curve_1.or(Some(0.22));
                edited.flex_curve_2 = bond.flex_curve_2.or(Some(0.22));
            }
        }
    });
    if spec.aromatic || was_aromatic {
        kekule::apply(document, Some(&ends));
    }
    document.commit();
}

pub fn set_order(document: &mut Document, id: BondId, order: i32) {
    restyle(document, id, &BondSpec { cycles: false, ..BondSpec::plain(order.clamp(1, 3)) }, None);
}

/// Añade una cadena de átomos nuevos a partir de `anchor` o de un punto libre.
pub fn chain(
    document: &mut Document,
    anchor: Option<AtomId>,
    points: &[Point],
    element: &str,
) -> Vec<AtomId> {
    let mut added = Vec::new();
    if points.len() < 2 {
        return added;
    }
    document.begin("Dibujar cadena");
    let mut last = anchor.unwrap_or_else(|| {
        let id = add_atom(document, element, points[0]);
        added.push(id);
        id
    });
    for p in &points[1..] {
        let id = add_atom(document, element, *p);
        document.add_bond(Bond::new(last, id));
        added.push(id);
        last = id;
    }
    document.commit();
    added
}

/// Añade un átomo con el elemento o el grupo indicado por su etiqueta.
pub fn add_atom(document: &mut Document, label: &str, p: Point) -> AtomId {
    let mut atom = Atom::new("C", p.x, p.y);
    if label != "C" {
        labels::assign(&mut atom, label);
    }
    document.add_atom(atom)
}

/// Construye un anillo sobre los vértices dados, aprovechando los átomos que
/// ya estén en esas posiciones.
pub fn ring(document: &mut Document, vertices: &[Point], spec: &RingSpec, element: &str) -> Vec<AtomId> {
    document.begin("Dibujar anillo");
    let tolerance = document.settings().bond_length * 0.3;
    let mut atoms: Vec<AtomId> = Vec::new();
    for p in vertices {
        let found = document
            .graph()
            .atoms()
            .filter(|a| !atoms.contains(&a.id))
            .map(|a| (p.distance(Point::new(a.x, a.y)), a.id))
            .filter(|(d, _)| *d <= tolerance)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, id)| id);
        let id = found.unwrap_or_else(|| add_atom(document, element, *p));
        atoms.push(id);
    }
    let count = atoms.len();
    for i in 0..count {
        let (a, b) = (atoms[i], atoms[(i + 1) % count]);
        match document.graph().bond_between(a, b).cloned() {
            None => {
                let mut bond = Bond::new(a, b);
                bond.is_aromatic = spec.aromatic;
                document.add_bond(bond);
            }
            // Un enlace compartido pasa a ser del anillo si no llevaba cuña.
            Some(bond)
                if spec.aromatic && bond.style == BondStyle::Plain && bond.stereo == BondStereo::None =>
            {
                document.edit_bond(bond.id, |b| b.is_aromatic = true);
            }
            Some(_) => {}
        }
    }
    if spec.aromatic {
        kekule::apply(document, Some(&atoms.iter().copied().collect()));
    }
    document.commit();
    atoms
}

/// Anillo colgado de un átomo, por un enlace del propio anillo.
pub fn ring_vertices_at_atom(document: &Document, atom: AtomId, toward: f64, size: usize) -> Vec<Point> {
    let Some(p) = position(document.graph(), atom) else {
        return Vec::new();
    };
    let length = document.settings().bond_length;
    let inner = 180.0 - 360.0 / size as f64;
    let first = endpoint(p, toward - inner / 2.0, length);
    angles::polygon_on_edge(p, first, size, 1.0)
}

pub fn ring_vertices_on_bond(document: &Document, bond: BondId, toward: Point, size: usize) -> Vec<Point> {
    let graph = document.graph();
    let ends = graph.bond(bond).and_then(|b| Some((position(graph, b.a1_id)?, position(graph, b.a2_id)?)));
    let Some((a, b)) = ends else {
        return Vec::new();
    };
    let mut side = angles::side(a, b, toward);
    if angles::point_to_segment(toward, a, b) < 4.0 {
        // Encima del enlace no hay lado señalado: se usa el más despejado.
        let ids = graph.bond(bond).map(|b| [b.a1_id, b.a2_id]).unwrap_or_default();
        let crowd: f64 = ids
            .iter()
            .flat_map(|id| graph.bonds_of(*id).filter(|b| b.id != bond).map(|b| b.other(*id)))
            .filter_map(|id| position(graph, id))
            .map(|p| angles::side(a, b, p))
            .sum();
        side = if crowd > 0.0 { -1.0 } else { 1.0 };
    }
    angles::polygon_on_edge(a, b, size, side)
}

pub fn ring_vertices_free(center: Point, toward: f64, size: usize, length: f64) -> Vec<Point> {
    let radius = length / (2.0 * (std::f64::consts::PI / size as f64).sin());
    (0..size).map(|i| endpoint(center, toward + 360.0 / size as f64 * i as f64, radius)).collect()
}

/// Cambia la etiqueta de un átomo y descarta lo que dependía de la anterior.
pub fn relabel(document: &mut Document, id: AtomId, label: &str, explicit: bool) {
    document.begin("Cambiar átomo");
    document.edit_atom(id, |atom| {
        atom.group_h_cap = None;
        atom.explicit_h = None;
        atom.no_implicit = false;
        atom.isotope = None;
        atom.is_query = false;
        atom.r_group_substituents.clear();
        atom.stereo_cip = None;
        labels::assign(atom, label);
        atom.is_explicit = explicit;
    });
    let grouped =
        document.graph().atom(id).is_some_and(|a| !chemuson_document::elements::is_element(&a.element));
    if !grouped {
        document.set_label_anchor(id, None);
    }
    document.commit();
}

pub fn set_charge(document: &mut Document, id: AtomId, charge: i32) {
    document.edit_atom(id, |atom| {
        atom.charge = charge.clamp(-9, 9);
        // «OH» fija un hidrógeno; al ionizarse vuelve a contar por valencia.
        if hydrogen_group(&atom.element).is_none() && atom.group_h_cap.is_some() {
            atom.group_h_cap = None;
            atom.no_implicit = false;
        }
    });
}
