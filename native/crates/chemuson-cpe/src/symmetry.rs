//! Equivalencia de átomos por refinamiento de colores.
//!
//! Dos átomos están en la misma clase si no hay forma de distinguirlos
//! mirando lo que tienen alrededor, por lejos que se mire. Es lo que hace
//! que en el tolueno haya un orto, un meta y un para, y que en el
//! adamantano sólo haya dos clases de carbono.
//!
//! **Lo que esto es y lo que no.** Es refinamiento iterativo de colores
//! —Morgan, o 1-WL—: dos átomos de la misma clase *pueden* ser
//! equivalentes, pero no está demostrado que lo sean. En grafos muy
//! regulares el método los junta sin que haya automorfismo que los lleve el
//! uno al otro. Para contar hidrógenos equivalentes en un espectro o para
//! numerar un anillo es lo que se usa; para afirmar que dos átomos son
//! idénticos hace falta un automorfismo, y eso es otra cosa.

use std::collections::BTreeMap;

use crate::graph::Molecule;

/// El reparto de los átomos en clases.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Classes {
    /// Clase de cada átomo, por índice de la foto.
    pub of_atom: Vec<usize>,
    /// Cuántas vueltas de refinamiento hicieron falta.
    pub rounds: u32,
    /// Cuántas clases distintas han salido.
    pub count: usize,
}

impl Classes {
    /// Los átomos de cada clase, en orden.
    pub fn orbits(&self) -> Vec<Vec<usize>> {
        let mut orbits = vec![Vec::new(); self.count];
        for (atom, class) in self.of_atom.iter().enumerate() {
            orbits[*class].push(atom);
        }
        orbits
    }

    pub fn same(&self, a: usize, b: usize) -> bool {
        self.of_atom[a] == self.of_atom[b]
    }

    /// Cuántos átomos hay en la clase de este átomo.
    pub fn size_of(&self, atom: usize) -> usize {
        let class = self.of_atom[atom];
        self.of_atom.iter().filter(|other| **other == class).count()
    }
}

/// Lo que distingue a un átomo antes de mirar a sus vecinos.
fn first_colour(m: &Molecule, atom: usize) -> (u8, i32, i32, i32, usize, bool) {
    let seen = &m.atoms()[atom];
    (seen.z, seen.isotope.unwrap_or(0), seen.charge, seen.hydrogens, m.degree(atom), seen.radical)
}

/// Enlaces que hay que tratar como aromáticos: los marcados en el
/// documento y los de un anillo que cumple Hückel.
///
/// Importa para la equivalencia: en un benceno escrito en forma de Kekulé
/// los órdenes alternan, y si se miran como están, los seis carbonos salen
/// en seis clases distintas. No lo son: las dos formas de Kekulé describen
/// la misma molécula.
fn aromatic_bonds(m: &Molecule) -> Vec<bool> {
    let mut aromatic: Vec<bool> = m.bonds().iter().map(|bond| bond.aromatic).collect();
    let rings = crate::cycles::perceive(m);
    for (index, answer) in crate::chemistry::aromaticity(m, &rings).into_iter().enumerate() {
        if answer.0 == crate::chemistry::Aromatic::Yes {
            for bond in &rings.rings[index].bonds {
                aromatic[*bond] = true;
            }
        }
    }
    aromatic
}

/// Clases de equivalencia de los átomos de la foto.
pub fn classes(m: &Molecule) -> Classes {
    let n = m.atom_count();
    if n == 0 {
        return Classes { of_atom: Vec::new(), rounds: 0, count: 0 };
    }
    // Primer reparto: lo que se ve del átomo mismo.
    let mut keys: BTreeMap<(u8, i32, i32, i32, usize, bool), usize> = BTreeMap::new();
    for atom in 0..n {
        let next = keys.len();
        keys.entry(first_colour(m, atom)).or_insert(next);
    }
    let mut colour: Vec<usize> = (0..n).map(|atom| keys[&first_colour(m, atom)]).collect();
    let aromatic = aromatic_bonds(m);
    let mut count = keys.len();
    let mut rounds = 0;
    // Y a partir de ahí, lo que se ve de los vecinos, hasta que deje de
    // partir clases. Cada vuelta mira un enlace más lejos.
    loop {
        let mut table: BTreeMap<(usize, Vec<(i32, usize)>), usize> = BTreeMap::new();
        let mut next_colour = vec![0; n];
        for atom in 0..n {
            let mut around: Vec<(i32, usize)> = m
                .neighbors(atom)
                .iter()
                .map(|neighbor| {
                    // Un enlace aromático no es ni sencillo ni doble: la
                    // forma de Kekulé no puede partir clases.
                    let order = if aromatic[neighbor.bond] { 0 } else { m.bonds()[neighbor.bond].order };
                    (order, colour[neighbor.atom])
                })
                .collect();
            around.sort_unstable();
            let size = table.len();
            let key = (colour[atom], around);
            next_colour[atom] = *table.entry(key).or_insert(size);
        }
        rounds += 1;
        if table.len() == count {
            // Ya no se parte más: las clases son éstas.
            return Classes { of_atom: colour, rounds, count };
        }
        count = table.len();
        colour = next_colour;
    }
}

/// Dos enlaces son equivalentes si lo son sus extremos, en algún orden.
pub fn equivalent_bonds(m: &Molecule, classes: &Classes) -> Vec<usize> {
    let mut table: BTreeMap<(usize, usize, i32, bool), usize> = BTreeMap::new();
    (0..m.bond_count())
        .map(|bond| {
            let (a, b) = m.ends(bond);
            let (low, high) =
                (classes.of_atom[a].min(classes.of_atom[b]), classes.of_atom[a].max(classes.of_atom[b]));
            let seen = &m.bonds()[bond];
            let size = table.len();
            *table.entry((low, high, seen.order, seen.aromatic)).or_insert(size)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;
    use crate::examples::*;
    use crate::graph::{Atom, Bond, Molecule, Policy};

    fn how_many_classes(m: &Molecule) -> usize {
        classes(m).count
    }

    /// Los tamaños de las clases, de menor a mayor.
    fn sizes(m: &Molecule) -> Vec<usize> {
        let mut sizes: Vec<usize> = classes(m).orbits().iter().map(Vec::len).collect();
        sizes.sort_unstable();
        sizes
    }

    #[test]
    fn a_symmetric_ring_has_a_single_class() {
        assert_eq!(how_many_classes(&benzene()), 1, "los seis carbonos del benceno");
        assert_eq!(how_many_classes(&cubane()), 1, "los ocho del cubano");
        assert_eq!(how_many_classes(&ring(5)), 1);
    }

    #[test]
    fn the_classes_are_the_ones_a_chemist_counts() {
        // Naftaleno: alfa, beta y los dos de la fusión.
        assert_eq!(sizes(&naphthalene()), vec![2, 4, 4]);
        // Antraceno: alfa, beta, los dos meso y los cuatro de fusión.
        assert_eq!(sizes(&anthracene()), vec![2, 4, 4, 4]);
        // Adamantano: cuatro CH y seis CH₂.
        assert_eq!(sizes(&adamantane()), vec![4, 6]);
        // Norbornano: el puente, los dos cabeza de puente y los cuatro del
        // resto.
        assert_eq!(sizes(&norbornane()), vec![1, 2, 4]);
        // Bifenilo: dos ipso, dos para, cuatro orto y cuatro meta.
        assert_eq!(sizes(&biphenyl()), vec![2, 2, 4, 4]);
        // Fenantreno, que no es tan simétrico: siete parejas.
        assert_eq!(sizes(&phenanthrene()), vec![2; 7]);
        // Pireno y coroneno, por lo grandes.
        assert_eq!(sizes(&pyrene()), vec![2, 2, 4, 4, 4]);
        assert_eq!(sizes(&coronene()), vec![6, 6, 12]);
    }

    #[test]
    fn a_substituent_breaks_the_ring_into_ortho_meta_and_para() {
        // Tolueno, sin hidrógenos: el metilo, el ipso, dos orto, dos meta y
        // el para.
        let m = skeleton(7, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7)]);
        let classes = classes(&m);
        assert_eq!(classes.count, 5, "metilo, ipso, orto, meta, para");
        let ipso = m.index_of(1).expect("el ipso");
        let methyl = m.index_of(7).expect("el metilo");
        let para = m.index_of(4).expect("el para");
        assert!(!classes.same(ipso, methyl));
        assert_eq!(classes.size_of(para), 1, "sólo hay un para");
        assert_eq!(classes.size_of(m.index_of(2).expect("un orto")), 2);
        assert_eq!(classes.size_of(m.index_of(3).expect("un meta")), 2);
    }

    #[test]
    fn the_element_and_the_charge_tell_atoms_apart() {
        // Piridina: el nitrógeno, los dos alfa, los dos beta y el gamma.
        let atoms: Vec<Atom> =
            (1..=6).map(|i| Atom::new(i, if i == 1 { "N" } else { "C" }.to_owned())).collect();
        let bonds: Vec<Bond> = (0..6).map(|i| Bond::new(100 + i, i + 1, (i + 1) % 6 + 1, 1)).collect();
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!(sizes(&m), vec![1, 1, 2, 2]);
    }

    #[test]
    fn the_bond_orders_count_too() {
        // Ciclohexeno: el doble enlace parte el anillo en tres clases.
        let atoms: Vec<Atom> = (1..=6).map(|i| Atom::new(i, "C".to_owned())).collect();
        let bonds: Vec<Bond> =
            (0..6).map(|i| Bond::new(100 + i, i + 1, (i + 1) % 6 + 1, if i == 0 { 2 } else { 1 })).collect();
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!(sizes(&m), vec![2, 2, 2]);
        let classes = classes(&m);
        let kinds = equivalent_bonds(&m, &classes);
        let mut distinct = kinds.clone();
        distinct.sort_unstable();
        distinct.dedup();
        // El doble, los dos contiguos, los dos siguientes y el de enfrente:
        // cuatro clases de enlace, no tres.
        assert_eq!(distinct.len(), 4, "el doble, los contiguos, los siguientes y el de enfrente");
    }

    #[test]
    fn the_kekule_form_does_not_break_the_symmetry() {
        // Benceno escrito con dobles alternados: una sola clase, no seis.
        let benzene =
            drawn(&[("C", 1, 0); 6], &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)]);
        assert_eq!(how_many_classes(&benzene), 1, "los seis carbonos son el mismo carbono");
        // Fenol: ipso, orto, meta, para y el oxígeno.
        let phenol = drawn(
            &[("C", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("O", 1, 0)],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1), (1, 7, 1)],
        );
        assert_eq!(sizes(&phenol), vec![1, 1, 1, 2, 2], "ipso, para, oxígeno, orto y meta");
    }

    #[test]
    fn two_pieces_do_not_mix() {
        let m = two_pieces();
        let classes = classes(&m);
        assert!(classes.count >= 2, "cada pieza tiene lo suyo");
        assert_eq!(classes.of_atom.len(), m.atom_count());
    }
}
