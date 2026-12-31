//! El puente entre el grafo del documento y el motor de percepción.
//!
//! Aquí se toma la **foto**: una copia inmutable del grafo, con los
//! atributos químicos que el motor necesita y sin nada del dibujo. El grafo
//! mutable sigue siendo uno solo, el de este crate; la foto no se edita.

use chemuson_cpe::graph::{Atom as Seen, Bond as Link, Molecule};
pub use chemuson_cpe::graph::{Link as Connection, Policy};

/// El motor, para quien tenga el documento y no quiera nombrarlo aparte.
pub use chemuson_cpe as engine;
use chemuson_cpe::stereo;
pub use chemuson_cpe::stereo::{Assignment, Decision, Hand, Layout, Place, Side, Status, Turn};
use chemuson_cpe::stereo::{Centre, Chain, Planar};
use chemuson_cpe::AtomId;

use std::collections::BTreeSet;

use crate::graph::{Bond, BondStereo, BondStyle, MolGraph};

/// Qué clase de unión es cada estilo de enlace. El estilo es una decisión
/// gráfica; esto es lo que significa químicamente.
pub fn connection(style: BondStyle) -> Connection {
    match style {
        BondStyle::Interaction => Connection::Noncovalent,
        BondStyle::Coordination => Connection::Coordination,
        _ => Connection::Covalent,
    }
}

/// La foto del grafo, con la política que se pida.
pub fn photo(graph: &MolGraph, policy: Policy) -> Molecule {
    let atoms: Vec<Seen> = graph
        .atoms()
        .map(|atom| {
            let aromatic = graph.bonds_of(atom.id).any(|bond| bond.is_aromatic);
            Seen {
                isotope: atom.isotope,
                charge: atom.charge,
                radical: atom.radical_electrons > 0,
                hydrogens: graph.total_hydrogens(atom.id),
                aromatic,
                ..Seen::new(atom.id, atom.element.clone())
            }
        })
        .collect();
    let bonds: Vec<Link> = graph
        .bonds()
        .map(|bond| Link {
            aromatic: bond.is_aromatic,
            kind: connection(bond.style),
            ..Link::new(bond.id, bond.a1_id, bond.a2_id, bond.order)
        })
        .collect();
    Molecule::new(atoms, bonds, policy)
}

/// La foto que usan hoy los consumidores del documento: covalentes y de
/// coordinación, que es lo que `BondStyle::is_structural` venía admitiendo.
/// Las interacciones supramoleculares se quedan fuera, porque no unen
/// moléculas.
pub fn structural(graph: &MolGraph) -> Molecule {
    photo(graph, Policy::WithCoordination)
}

/// La foto de topología: la misma conectividad, **sin** hidrógenos
/// implícitos ni marcas de aromaticidad.
///
/// Contar los hidrógenos de un átomo obliga a mirar su valencia y sus
/// enlaces, y saber si es aromático obliga a recorrerlos otra vez. Quien
/// pregunta por anillos, componentes o caminos no necesita ni una cosa ni
/// la otra, y en una molécula de novecientos átomos ese trabajo de más se
/// nota en cada fotograma.
pub fn topology(graph: &MolGraph) -> Molecule {
    let atoms: Vec<Seen> = graph
        .atoms()
        .map(|atom| Seen {
            isotope: atom.isotope,
            charge: atom.charge,
            radical: atom.radical_electrons > 0,
            ..Seen::new(atom.id, atom.element.clone())
        })
        .collect();
    let bonds: Vec<Link> = graph
        .bonds()
        .map(|bond| Link {
            aromatic: bond.is_aromatic,
            kind: connection(bond.style),
            ..Link::new(bond.id, bond.a1_id, bond.a2_id, bond.order)
        })
        .collect();
    Molecule::new(atoms, bonds, Policy::WithCoordination)
}

/// Hacia dónde sale, visto desde `from`, el enlace que lleva a `to`.
///
/// El sistema es el de mano derecha que espera el motor: la `x` a la
/// derecha, la `y` hacia **arriba** —al revés que la de la hoja, que crece
/// hacia abajo— y la `z` hacia quien mira.
///
/// La cuña sólo declara la configuración del átomo del que sale, el del
/// extremo estrecho. Vista desde el otro extremo no dice nada, y aquí no se
/// le hace decir: `z` vale cero.
fn arrow(graph: &MolGraph, from: AtomId, to: AtomId, bond: &Bond) -> Option<[f64; 3]> {
    let (here, there) = (graph.atom(from)?, graph.atom(to)?);
    let z = if bond.a1_id != from {
        0.0
    } else {
        match (bond.style, bond.stereo) {
            (BondStyle::Wedge, BondStereo::Up) => 1.0,
            (BondStyle::Hashed, BondStereo::Down) => -1.0,
            // Una cuña con el sentido contrario al de su estilo es lo que
            // el documento diga: manda el sentido.
            (_, BondStereo::Up) => 1.0,
            (_, BondStereo::Down) => -1.0,
            _ => 0.0,
        }
    };
    let (dx, dy) = (there.x - here.x, -(there.y - here.y));
    let length = dx.hypot(dy);
    // Un átomo encima del centro no sale hacia ningún lado, lleve o no cuña: ahí el
    // dibujo no dice nada. Se mide contra el mayor enlace del centro, para que no
    // dependa de la escala.
    let longest = graph
        .bonds_of(from)
        .filter_map(|other| graph.atom(if other.a1_id == from { other.a2_id } else { other.a1_id }))
        .map(|other| (other.x - here.x).hypot(other.y - here.y))
        .fold(0.0, f64::max);
    if !length.is_finite() || length <= longest * 1e-3 {
        return None;
    }
    // La cuña levanta el sustituyente fuera del plano; cuánto es cosa del
    // dibujo, no de la química: basta con que sea del orden del enlace.
    Some([dx / length, dy / length, z])
}

/// Los sustituyentes de un átomo con su dirección, como los quiere el
/// motor. El hidrógeno implícito entra sin dirección: el motor lo coloca
/// donde no hay nadie. Un átomo dibujado encima del centro **no** entra, y el motor
/// contesta que el dibujo no lo dice.
pub fn places(graph: &MolGraph, m: &Molecule, center: usize) -> Vec<Place> {
    let center_id = m.atom_id(center);
    let mut out = Vec::new();
    for neighbor in m.neighbors(center) {
        let to = m.atom_id(neighbor.atom);
        let Some(bond) = graph.bond(m.bond_id(neighbor.bond)) else { continue };
        if let Some(at) = arrow(graph, center_id, to, bond) {
            out.push(Place { atom: Some(neighbor.atom), at });
        }
    }
    for _ in 0..m.atom(center).hydrogens.max(0) {
        out.push(Place { atom: None, at: [f64::NAN; 3] });
    }
    out
}

/// Lo mismo en una proyección de Fischer: la cadena se aleja y lo demás se acerca.
fn projected(graph: &MolGraph, m: &Molecule, center: usize, chain: &[AtomId; 2]) -> Vec<Place> {
    let mut places = places(graph, m, center);
    for place in &mut places {
        if let Some(atom) = place.atom {
            place.at[2] = if chain.contains(&m.atom_id(atom)) { -1.0 } else { 1.0 };
        }
    }
    places
}

/// Los dos extremos de un doble enlace y lo que cuelga de ellos, con su sitio en la hoja. La
/// `z` no pinta nada: Z y E se ven en el plano.
fn around(graph: &MolGraph, m: &Molecule, bond: usize) -> Vec<Place> {
    let (a, b) = m.ends(bond);
    let mut places = Vec::new();
    for end in [a, b] {
        for atom in std::iter::once(end).chain(m.neighbors(end).iter().map(|near| near.atom)) {
            let Some(seen) = graph.atom(m.atom_id(atom)) else { continue };
            places.push(Place { atom: Some(atom), at: [seen.x, -seen.y, 0.0] });
        }
    }
    places
}

fn is_wavy(bond: &Bond) -> bool {
    bond.style == BondStyle::Wavy || bond.stereo == BondStereo::Either
}

/// Si de este átomo sale una línea ondulada: P-91.1 la reserva para decir que la configuración no
/// se conoce.
fn wavy_from(graph: &MolGraph, atom: AtomId) -> bool {
    graph.bonds_of(atom).any(|bond| bond.order == 1 && bond.a1_id == atom && is_wavy(bond))
}

/// Si el documento dice que la geometría de este doble enlace no se conoce. Los átomos están en
/// algún sitio de la hoja, y eso no la declara.
fn says_unknown(graph: &MolGraph, m: &Molecule, bond: usize) -> bool {
    let (a, b) = m.ends(bond);
    graph.bond(m.bond_id(bond)).is_some_and(is_wavy)
        || wavy_from(graph, m.atom_id(a))
        || wavy_from(graph, m.atom_id(b))
}

/// Si las coordenadas de este doble enlace las puso el programa al colocar una estructura que no lo
/// declaraba. Lo que se ve entonces es cómo ha quedado el dibujo, no un dato.
fn placed_by_the_program(graph: &MolGraph, m: &Molecule, bond: usize) -> bool {
    let origin = graph.bond(m.bond_id(bond)).and_then(|bond| bond.ez_origin.as_deref());
    origin == Some(crate::graph::AUTOMATIC)
}

/// La geometría que el dibujo declara en toda la molécula, sin prioridades ni letras.
pub fn layout(graph: &MolGraph, m: &Molecule) -> Layout {
    let fischer = crate::fischer::centres(graph);
    // Una cuña hacia un sustituyente manda sobre la perspectiva. Las del propio anillo son su
    // borde de delante, que se afila hacia los lados.
    let mut haworth = crate::haworth::centres(graph);
    let edges: BTreeSet<AtomId> = haworth.keys().copied().collect();
    haworth.retain(|id, _| {
        let own = |b: &&Bond| b.a1_id == *id && crate::stereo::is_directional(b) && !edges.contains(&b.a2_id);
        !graph.bonds_of(*id).any(|b| own(&b))
    });
    Layout {
        centres: (0..m.atom_count())
            .map(|atom| match stereo::ligands(m, atom) {
                Some(_) if wavy_from(graph, m.atom_id(atom)) => Err(stereo::UNKNOWN),
                Some(_) => match fischer.get(&m.atom_id(atom)) {
                    Some(chain) => Centre::read(m, atom, &projected(graph, m, atom, chain)),
                    None if haworth.contains_key(&m.atom_id(atom)) => {
                        let arrows = haworth[&m.atom_id(atom)].iter();
                        let mut places: Vec<Place> =
                            arrows.map(|(to, at)| Place { atom: m.index_of(*to), at: *at }).collect();
                        places.retain(|place| place.atom.is_some());
                        Centre::read(m, atom, &places)
                    }
                    None => Centre::drawn(m, atom, &places(graph, m, atom)),
                },
                None => Err("no es un átomo que pueda ser un centro"),
            })
            .collect(),
        bonds: (0..m.bond_count())
            .map(|bond| match m.order(bond) {
                2 if says_unknown(graph, m, bond) => Err(stereo::UNKNOWN),
                2 if placed_by_the_program(graph, m, bond) => Err(stereo::AUTOMATIC),
                2 => Planar::read(m, bond, &around(graph, m, bond)),
                _ => Err("no es un doble enlace"),
            })
            .collect(),
        chains: stereo::cumulenes(m)
            .into_iter()
            .map(|atoms| {
                // Una marca de «no se sabe» en la cadena vale para toda ella.
                let unknown = atoms
                    .windows(2)
                    .any(|pair| m.bond_between(pair[0], pair[1]).is_some_and(|b| says_unknown(graph, m, b)));
                if unknown {
                    return Chain { atoms, seen: Err(stereo::UNKNOWN) };
                }
                let tip = |atom: Option<&usize>| atom.map_or_else(Vec::new, |atom| places(graph, m, *atom));
                let (one, two) = (tip(atoms.first()), tip(atoms.last()));
                Chain::read(m, &atoms, [&one, &two])
            })
            .collect(),
    }
}

/// El descriptor de cada sitio, con todas las reglas CIP, **según el dibujo**. `marks` es
/// cuántos descriptores auxiliares se quieren ver por sitio: no cambia las respuestas.
pub fn assign(graph: &MolGraph, m: &Molecule, marks: usize) -> Vec<Assignment> {
    stereo::assign(m, &layout(graph, m), marks)
}

fn decision<T>(found: Option<T>, why: Option<&'static str>) -> Decision<T> {
    match found {
        Some(found) => Decision::Is(found),
        None => Decision::No(why.unwrap_or("no se sabe")),
    }
}

/// El descriptor de cada centro tetraédrico. Donde el dibujo no lo dice, se dice que no lo
/// dice. Los que resultan no ser estereogénicos no están.
pub fn hands(graph: &MolGraph, m: &Molecule) -> Vec<(AtomId, Decision<Hand>)> {
    assign(graph, m, 0)
        .into_iter()
        .filter(|one| one.site.is_centre() && one.status != Status::NotStereogenic)
        .map(|one| (m.atom_id(one.site.atom), decision(one.hand, one.why)))
        .collect()
}

/// El descriptor de cada doble enlace, igual.
pub fn sides(graph: &MolGraph, m: &Molecule) -> Vec<(chemuson_cpe::BondId, Decision<Side>)> {
    assign(graph, m, 0)
        .into_iter()
        .filter(|one| one.status != Status::NotStereogenic)
        .filter_map(|one| Some((m.bond_id(one.site.bond?), decision(one.side, one.why))))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Atom;

    fn benzene() -> MolGraph {
        let mut graph = MolGraph::new();
        let ids: Vec<_> = (0..6).map(|i| graph.put_atom(Atom::new("C", i as f64, 0.0))).collect();
        for index in 0..6 {
            let mut bond = Bond::new(ids[index], ids[(index + 1) % 6]);
            bond.is_aromatic = true;
            graph.put_bond(bond);
        }
        graph
    }

    #[test]
    fn the_photograph_carries_the_chemistry_and_not_the_drawing() {
        let graph = benzene();
        let m = structural(&graph);
        assert_eq!((m.atom_count(), m.bond_count()), (6, 6));
        assert!(m.bonds().iter().all(|bond| bond.aromatic));
        assert!(m.atoms().iter().all(|atom| atom.aromatic && atom.z == 6));
        // Un hidrógeno por carbono, contado por el documento.
        assert!(m.atoms().iter().all(|atom| atom.hydrogens == 1));
        for atom in m.atoms() {
            assert_eq!(m.index_of(atom.id).map(|index| m.atom_id(index)), Some(atom.id));
        }
    }

    #[test]
    fn an_interaction_does_not_join_molecules() {
        let mut graph = MolGraph::new();
        let a = graph.put_atom(Atom::new("O", 0.0, 0.0));
        let b = graph.put_atom(Atom::new("N", 10.0, 0.0));
        let mut bond = Bond::new(a, b);
        bond.style = BondStyle::Interaction;
        graph.put_bond(bond);
        let m = structural(&graph);
        assert_eq!(m.bond_count(), 0, "la interacción no entra");
        assert_eq!(m.skipped().len(), 1);
        let everything = photo(&graph, Policy::Everything);
        assert_eq!(everything.bond_count(), 1, "pero se puede preguntar por ella");
    }

    #[test]
    fn a_coordination_bond_is_told_apart_from_a_covalent_one() {
        assert_eq!(connection(BondStyle::Plain), Connection::Covalent);
        assert_eq!(connection(BondStyle::Bold), Connection::Covalent);
        assert_eq!(connection(BondStyle::Coordination), Connection::Coordination);
        assert_eq!(connection(BondStyle::Interaction), Connection::Noncovalent);
        let mut graph = MolGraph::new();
        let metal = graph.put_atom(Atom::new("Fe", 0.0, 0.0));
        let donor = graph.put_atom(Atom::new("N", 10.0, 0.0));
        let mut bond = Bond::new(metal, donor);
        bond.style = BondStyle::Coordination;
        graph.put_bond(bond);
        assert_eq!(photo(&graph, Policy::Covalent).bond_count(), 0);
        assert_eq!(structural(&graph).bond_count(), 1);
    }
}
