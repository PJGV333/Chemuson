//! Qué carbonos del dibujo se leen por el convenio de Fischer: los dos enlaces de la cadena se
//! alejan de quien mira, y los otros dos se le acercan.
//!
//! Se leen dos cosas. Una cadena de cruces con algún hidrógeno dibujado, porque un CH sólo llega a
//! tener cuatro enlaces si alguien quiso dibujar ese hidrógeno. Y lo que alguien haya declarado: la
//! marca va en los enlaces de la cadena ([`Bond::projection`]), de modo que girar la figura, copiarla
//! o guardarla no cambia qué enlaces son. Todo lo demás —una cadena recta con un grupo a cada lado, dos
//! cuaternarios vecinos— también sale así de una cuadrícula, y no se adivina: se puede preguntar por
//! ello con [`candidates`].

use std::collections::{BTreeMap, BTreeSet};

use crate::perception::{self, Status};
use crate::stereo::is_directional;
use crate::{AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph};

/// Valor de [`Bond::projection`] para los enlaces de la cadena.
pub const FISCHER: &str = "fischer";

/// Cuánto puede torcerse un brazo: diez grados. Lo dibujado a mano no sale exacto.
const BENT: f64 = 0.1737;

type Vec2 = (f64, f64);

fn dot(a: Vec2, b: Vec2) -> f64 {
    a.0 * b.0 + a.1 * b.1
}

fn is_opposite(a: Vec2, b: Vec2) -> bool {
    dot(a, b) < 0.0 && (a.0 * b.1 - a.1 * b.0).abs() < BENT
}

struct Arm {
    bond: BondId,
    atom: AtomId,
    way: Vec2,
}

/// Los enlaces de un átomo que podría estar en una proyección: cuatro en cruz, o tres en T si el que
/// falta es un hidrógeno. Con una cuña propia o una línea ondulada manda ella.
fn arms(graph: &MolGraph, id: AtomId) -> Option<Vec<Arm>> {
    let here = graph.atom(id)?;
    let mut arms = Vec::new();
    for bond in graph.bonds_of(id).filter(|bond| bond.style.is_structural()) {
        let own = bond.a1_id == id
            && (is_directional(bond) || bond.style == BondStyle::Wavy || bond.stereo == BondStereo::Either);
        if own || bond.order != 1 || bond.is_aromatic || bond.style == BondStyle::Coordination {
            return None;
        }
        let atom = bond.other(id);
        let there = graph.atom(atom)?;
        let (dx, dy) = (there.x - here.x, there.y - here.y);
        let length = dx.hypot(dy);
        if !length.is_finite() || length < 1e-9 {
            return None;
        }
        arms.push(Arm { bond: bond.id, atom, way: (dx / length, dy / length) });
    }
    let whole = arms.len() == 4 || (arms.len() == 3 && graph.total_hydrogens(id) == 1);
    whole.then_some(arms)
}

/// La pareja opuesta que cumple `chain`, si todos los demás brazos son perpendiculares a ella y, si
/// son dos, opuestos.
fn axis(arms: &[Arm], chain: impl Fn(&Arm) -> bool) -> Option<[usize; 2]> {
    let mut found = (0..arms.len()).flat_map(|a| (a + 1..arms.len()).map(move |b| [a, b])).filter(|pair| {
        let [a, b] = pair.map(|index| &arms[index]);
        let rest: Vec<&Arm> =
            arms.iter().enumerate().filter(|(i, _)| !pair.contains(i)).map(|(_, arm)| arm).collect();
        chain(a)
            && chain(b)
            && is_opposite(a.way, b.way)
            && rest.iter().all(|arm| dot(arm.way, a.way).abs() < BENT)
            && (rest.len() == 1 || is_opposite(rest[0].way, rest[1].way))
    });
    let first = found.next()?;
    found.next().is_none().then_some(first)
}

fn marked(graph: &MolGraph, bond: BondId) -> bool {
    graph.bond(bond).is_some_and(|bond| bond.projection.as_deref() == Some(FISCHER))
}

/// Los centros que se leen por el convenio, con los dos átomos de su cadena.
pub fn centres(graph: &MolGraph) -> BTreeMap<AtomId, [AtomId; 2]> {
    let mut out = BTreeMap::new();
    let mut crosses = BTreeMap::new();
    for id in graph.atoms().map(|atom| atom.id) {
        let Some(arms) = arms(graph, id) else { continue };
        let pair = |[a, b]: [usize; 2]| [arms[a].atom, arms[b].atom];
        if let Some(chain) = axis(&arms, |arm| marked(graph, arm.bond)) {
            out.insert(id, pair(chain));
        } else if arms.len() == 4 {
            crosses.insert(id, arms);
        }
    }
    // La cadena de cruces da el eje: el del dibujo, esté girado como esté.
    let mut chained = BTreeMap::new();
    for (id, arms) in &crosses {
        let next: BTreeSet<AtomId> =
            arms.iter().map(|arm| arm.atom).filter(|atom| crosses.contains_key(atom)).collect();
        // Con vecinos en cruz a los dos lados del ángulo es una cuadrícula, no una cadena.
        let along = |arm: &Arm| arms.iter().any(|other| next.contains(&other.atom) && in_line(other, arm));
        if let Some([a, b]) = axis(arms, along).filter(|_| !next.is_empty()) {
            chained.insert(*id, [arms[a].atom, arms[b].atom]);
        }
    }
    let mut left: BTreeSet<AtomId> = chained.keys().copied().collect();
    while let Some(first) = left.pop_first() {
        let (mut chain, mut index) = (vec![first], 0);
        while let Some(id) = chain.get(index).copied() {
            chain.extend(chained[&id].into_iter().filter(|next| left.remove(next)));
            index += 1;
        }
        if chain.len() > 1 && chain.iter().any(|id| draws_its_hydrogen(graph, *id)) {
            out.extend(chain.into_iter().map(|id| (id, chained[&id])));
        }
    }
    out
}

fn in_line(a: &Arm, b: &Arm) -> bool {
    a.atom == b.atom || is_opposite(a.way, b.way)
}

/// Si el cruce lleva un hidrógeno dibujado. Uno: un CD₃ con sus tres deuterios también sale en cruz, y
/// no es un centro. Y sin marcar: un deuterio se dibuja siempre.
fn draws_its_hydrogen(graph: &MolGraph, id: AtomId) -> bool {
    graph.neighbors(id).filter(|(_, other)| other.element == "H" && other.isotope.is_none()).count() == 1
}

/// Los átomos que parecen centros de una proyección con la cadena vertical en la hoja y que no se
/// están leyendo como tales, con los dos enlaces de esa cadena. Que lo parezcan no dice que lo sean.
pub fn candidates(graph: &MolGraph) -> BTreeMap<AtomId, [BondId; 2]> {
    let read = centres(graph);
    let upright = |arm: &Arm| arm.way.0.abs() < BENT;
    graph
        .atoms()
        .filter(|atom| !read.contains_key(&atom.id))
        .filter_map(|atom| {
            let arms = arms(graph, atom.id)?;
            let [a, b] = axis(&arms, upright)?;
            Some((atom.id, [arms[a].bond, arms[b].bond]))
        })
        .collect()
}

/// Los centros sin configuración que, por cómo están dibujados, podrían ser de una proyección de
/// Fischer. Se ofrece leerlos así; no se hace.
pub fn unread(graph: &MolGraph, only: Option<&BTreeSet<AtomId>>) -> BTreeSet<AtomId> {
    let shaped = candidates(graph);
    if shaped.is_empty() {
        return BTreeSet::new();
    }
    let m = perception::structural(graph);
    perception::assign(graph, &m, 0)
        .into_iter()
        .filter(|one| {
            one.site.is_centre() && !matches!(one.status, Status::NotStereogenic | Status::Determined)
        })
        .map(|one| m.atom_id(one.site.atom))
        .filter(|atom| shaped.contains_key(atom) && only.is_none_or(|only| only.contains(atom)))
        .collect()
}

/// Los enlaces declarados de esos átomos.
pub fn declared(graph: &MolGraph, atoms: &BTreeSet<AtomId>) -> Vec<BondId> {
    let mine = |bond: &&Bond| atoms.contains(&bond.a1_id) || atoms.contains(&bond.a2_id);
    graph.bonds().filter(mine).filter(|bond| marked(graph, bond.id)).map(|bond| bond.id).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Atom;

    /// Una cadena vertical con lo que cuelga a izquierda y derecha de cada carbono de en medio.
    fn ladder(sides: &[(&str, &str)]) -> MolGraph {
        let mut graph = MolGraph::new();
        let mut last = graph.put_atom(Atom::new("C", 0.0, 0.0));
        for (index, (left, right)) in sides.iter().enumerate() {
            let y = 40.0 * (index + 1) as f64;
            let here = graph.put_atom(Atom::new("C", 0.0, y));
            graph.put_bond(Bond::new(last, here));
            for (symbol, x) in [(left, -40.0), (right, 40.0)] {
                if !symbol.is_empty() {
                    let arm = graph.put_atom(Atom::new(*symbol, x, y));
                    graph.put_bond(Bond::new(here, arm));
                }
            }
            last = here;
        }
        let end = graph.put_atom(Atom::new("C", 0.0, 40.0 * (sides.len() + 1) as f64));
        graph.put_bond(Bond::new(last, end));
        graph
    }

    fn declare(graph: &mut MolGraph) {
        for id in candidates(graph).into_values().flatten() {
            let bond = Bond { projection: Some(FISCHER.into()), ..graph.bond(id).unwrap().clone() };
            graph.put_bond(bond);
        }
    }

    #[test]
    fn only_a_drawn_hydrogen_or_a_declaration_makes_a_projection() {
        assert_eq!(centres(&ladder(&[("H", "O"), ("O", "H")])).len(), 2);
        for sides in [&[("F", "O"), ("O", "F")][..], &[("", "O"), ("O", "")], &[("H", "O")], &[("", "O")]] {
            let mut graph = ladder(sides);
            assert!(centres(&graph).is_empty(), "{sides:?}: nadie lo ha dicho");
            assert_eq!(candidates(&graph).len(), sides.len());
            declare(&mut graph);
            assert_eq!(centres(&graph).len(), sides.len(), "{sides:?}: declarada");
            assert!(candidates(&graph).is_empty());
        }
    }

    #[test]
    fn a_projection_says_nothing_about_another_molecule() {
        let mut graph = ladder(&[("H", "O"), ("O", "H")]);
        let other = ladder(&[("F", "O"), ("O", "F")]);
        let mut names = BTreeMap::new();
        for atom in other.atoms() {
            names.insert(atom.id, graph.put_atom(Atom { id: 0, x: atom.x + 300.0, ..atom.clone() }));
        }
        for bond in other.bonds() {
            graph.put_bond(Bond::new(names[&bond.a1_id], names[&bond.a2_id]));
        }
        assert_eq!(centres(&graph).len(), 2);
    }

    #[test]
    fn a_wedge_or_a_bent_arm_takes_it_back() {
        let mut graph = ladder(&[("", "O")]);
        declare(&mut graph);
        let id = *centres(&graph).keys().next().unwrap();
        let mut wedge = graph.bonds_of(id).find(|bond| bond.projection.is_none()).unwrap().clone();
        let arm = wedge.other(id);
        let mut bent = graph.clone();
        bent.put_atom(Atom { y: graph.atom(arm).unwrap().y + 20.0, ..graph.atom(arm).unwrap().clone() });
        assert!(centres(&bent).is_empty());
        (wedge.a1_id, wedge.a2_id, wedge.stereo) = (id, arm, BondStereo::Up);
        graph.put_bond(wedge);
        assert!(centres(&graph).is_empty());
    }
}
