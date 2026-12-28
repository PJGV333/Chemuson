//! El puente entre el grafo del documento y el motor de percepción.
//!
//! Aquí se toma la **foto**: una copia inmutable del grafo, con los
//! atributos químicos que el motor necesita y sin nada del dibujo. El grafo
//! mutable sigue siendo uno solo, el de este crate; la foto no se edita.

use chemuson_cpe::graph::{Atom as Seen, Bond as Link, Molecule};
pub use chemuson_cpe::graph::{Link as Connection, Policy};

use crate::graph::{BondStyle, MolGraph};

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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{Atom, Bond};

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
