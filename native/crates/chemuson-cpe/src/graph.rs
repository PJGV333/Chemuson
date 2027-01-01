//! La foto de la molécula: átomos, enlaces y vecindades en forma compacta.

use std::collections::HashMap;
use std::sync::OnceLock;

use crate::{AtomId, BondId};

/// Qué clase de unión es. Un enlace de coordinación y una interacción
/// supramolecular no son enlaces covalentes, y meterlos en el mismo grafo
/// que los covalentes cambiaría fórmulas, cadenas y anillos.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Link {
    Covalent,
    Coordination,
    Noncovalent,
}

/// Qué uniones entran en el grafo. Toda respuesta del motor vale **para la
/// política con la que se tomó la foto**, y hay que decirlo al darla.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Default)]
pub enum Policy {
    /// Sólo enlaces covalentes. Es lo que quieren fórmulas, cadenas,
    /// anillos y nomenclatura.
    #[default]
    Covalent,
    /// Covalentes y de coordinación: la esfera de un complejo.
    WithCoordination,
    /// Todo lo que une dos átomos en el documento, interacciones incluidas.
    Everything,
}

impl Policy {
    pub fn name(self) -> &'static str {
        match self {
            Policy::Covalent => "covalente",
            Policy::WithCoordination => "covalente y de coordinación",
            Policy::Everything => "toda la conectividad",
        }
    }

    pub fn admits(self, link: Link) -> bool {
        match self {
            Policy::Covalent => link == Link::Covalent,
            Policy::WithCoordination => link != Link::Noncovalent,
            Policy::Everything => true,
        }
    }
}

/// Un átomo, con lo que de él se declaró.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Atom {
    pub id: AtomId,
    /// Símbolo tal cual se escribió: «C», «Fe», «R», «*»…
    pub element: String,
    /// Número atómico; 0 si el símbolo no es un elemento de la tabla.
    pub z: u8,
    pub isotope: Option<i32>,
    pub charge: i32,
    pub radical: bool,
    /// Hidrógenos que el documento le atribuye, explícitos o implícitos.
    pub hydrogens: i32,
    /// Aromaticidad **declarada**, no percibida.
    pub aromatic: bool,
}

impl Atom {
    pub fn new(id: AtomId, element: impl Into<String>) -> Self {
        let element = element.into();
        let z = atomic_number(&element);
        Self { id, element, z, isotope: None, charge: 0, radical: false, hydrogens: 0, aromatic: false }
    }

    /// Un pseudoátomo —grupo R, comodín, abreviatura— no es un elemento.
    pub fn is_pseudo(&self) -> bool {
        self.z == 0
    }

    pub fn is_hydrogen(&self) -> bool {
        self.z == 1
    }
}

/// Un enlace, con lo que de él se declaró.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bond {
    pub id: BondId,
    pub a: AtomId,
    pub b: AtomId,
    /// Orden escrito: 1, 2, 3… Un enlace aromático suele venir con su orden
    /// de Kekulé; `aromatic` dice aparte que se declaró aromático.
    pub order: i32,
    pub aromatic: bool,
    pub kind: Link,
}

impl Bond {
    pub fn new(id: BondId, a: AtomId, b: AtomId, order: i32) -> Self {
        Self { id, a, b, order, aromatic: false, kind: Link::Covalent }
    }
}

/// La molécula vista por el motor: índices densos, vecindades contiguas y
/// el mapeo de ida y vuelta con los identificadores del documento.
#[derive(Debug, Clone, Default)]
pub struct Molecule {
    policy: Policy,
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    by_atom: HashMap<AtomId, usize>,
    by_bond: HashMap<BondId, usize>,
    /// Extremos de cada enlace, ya en índices densos.
    ends: Vec<(usize, usize)>,
    /// Vecindades contiguas: `adjacency[offsets[i]..offsets[i + 1]]`.
    offsets: Vec<usize>,
    adjacency: Vec<Neighbor>,
    /// Uniones que la foto dejó fuera y por qué, para poder decirlo.
    skipped: Vec<(BondId, &'static str)>,
    /// Lecturas que se deducen de lo anterior y se calculan una vez, si alguien
    /// las pide. La foto no cambia, así que no hay nada que invalidar.
    kekule: OnceLock<crate::kekule::Kekule>,
    rings: OnceLock<crate::cycles::Perception>,
    mancude: OnceLock<crate::cip::Mancude>,
}

/// Un vecino: a qué átomo se va y por qué enlace.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Neighbor {
    pub atom: usize,
    pub bond: usize,
}

impl Molecule {
    /// Toma la foto. Los enlaces que la política no admite, los que van de
    /// un átomo a sí mismo, los que repiten un par ya unido y los que
    /// cuelgan de un átomo que no está se quedan fuera, anotados.
    pub fn new(atoms: Vec<Atom>, bonds: Vec<Bond>, policy: Policy) -> Self {
        let by_atom: HashMap<AtomId, usize> =
            atoms.iter().enumerate().map(|(index, atom)| (atom.id, index)).collect();
        let mut kept: Vec<Bond> = Vec::with_capacity(bonds.len());
        let mut ends: Vec<(usize, usize)> = Vec::with_capacity(bonds.len());
        let mut skipped = Vec::new();
        let mut seen: HashMap<(usize, usize), usize> = HashMap::new();
        for bond in bonds {
            if !policy.admits(bond.kind) {
                skipped.push((bond.id, "la política no lo admite"));
                continue;
            }
            let (Some(a), Some(b)) = (by_atom.get(&bond.a), by_atom.get(&bond.b)) else {
                skipped.push((bond.id, "un extremo no está en la foto"));
                continue;
            };
            let (a, b) = (*a, *b);
            if a == b {
                skipped.push((bond.id, "va de un átomo a sí mismo"));
                continue;
            }
            let pair = (a.min(b), a.max(b));
            if seen.contains_key(&pair) {
                skipped.push((bond.id, "ese par ya estaba unido"));
                continue;
            }
            seen.insert(pair, kept.len());
            ends.push((a, b));
            kept.push(bond);
        }
        let by_bond = kept.iter().enumerate().map(|(index, bond)| (bond.id, index)).collect();

        // Vecindades contiguas, construidas contando primero los grados.
        let mut degree = vec![0usize; atoms.len()];
        for (a, b) in &ends {
            degree[*a] += 1;
            degree[*b] += 1;
        }
        let mut offsets = vec![0usize; atoms.len() + 1];
        for index in 0..atoms.len() {
            offsets[index + 1] = offsets[index] + degree[index];
        }
        let mut cursor = offsets.clone();
        let mut adjacency = vec![Neighbor { atom: 0, bond: 0 }; 2 * ends.len()];
        for (bond, (a, b)) in ends.iter().enumerate() {
            adjacency[cursor[*a]] = Neighbor { atom: *b, bond };
            cursor[*a] += 1;
            adjacency[cursor[*b]] = Neighbor { atom: *a, bond };
            cursor[*b] += 1;
        }
        // Orden estable: por identificador del vecino, para que nada dependa
        // del orden en que llegaron los enlaces.
        for index in 0..atoms.len() {
            let slice = &mut adjacency[offsets[index]..offsets[index + 1]];
            slice.sort_by_key(|n| (atoms[n.atom].id, kept[n.bond].id));
        }

        Self {
            policy,
            atoms,
            bonds: kept,
            by_atom,
            by_bond,
            ends,
            offsets,
            adjacency,
            skipped,
            kekule: OnceLock::new(),
            rings: OnceLock::new(),
            mancude: OnceLock::new(),
        }
    }

    /// Foto sin átomos: el caso degenerado tiene que funcionar igual.
    pub fn empty() -> Self {
        Self::new(Vec::new(), Vec::new(), Policy::Covalent)
    }

    pub fn policy(&self) -> Policy {
        self.policy
    }

    pub fn atom_count(&self) -> usize {
        self.atoms.len()
    }

    pub fn bond_count(&self) -> usize {
        self.bonds.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    pub fn atoms(&self) -> &[Atom] {
        &self.atoms
    }

    pub fn bonds(&self) -> &[Bond] {
        &self.bonds
    }

    pub fn atom(&self, index: usize) -> &Atom {
        &self.atoms[index]
    }

    pub fn bond(&self, index: usize) -> &Bond {
        &self.bonds[index]
    }

    /// Las uniones que la foto dejó fuera, con el motivo.
    pub fn skipped(&self) -> &[(BondId, &'static str)] {
        &self.skipped
    }

    /// Del identificador del documento al índice de esta foto.
    pub fn index_of(&self, id: AtomId) -> Option<usize> {
        self.by_atom.get(&id).copied()
    }

    pub fn bond_index_of(&self, id: BondId) -> Option<usize> {
        self.by_bond.get(&id).copied()
    }

    /// Del índice de esta foto al identificador del documento.
    pub fn atom_id(&self, index: usize) -> AtomId {
        self.atoms[index].id
    }

    pub fn bond_id(&self, index: usize) -> BondId {
        self.bonds[index].id
    }

    pub fn neighbors(&self, atom: usize) -> &[Neighbor] {
        &self.adjacency[self.offsets[atom]..self.offsets[atom + 1]]
    }

    pub fn degree(&self, atom: usize) -> usize {
        self.offsets[atom + 1] - self.offsets[atom]
    }

    /// Los dos extremos de un enlace, en índices densos.
    pub fn ends(&self, bond: usize) -> (usize, usize) {
        self.ends[bond]
    }

    /// El otro extremo del enlace.
    pub fn other(&self, bond: usize, atom: usize) -> usize {
        let (a, b) = self.ends[bond];
        if a == atom {
            b
        } else {
            a
        }
    }

    /// El enlace que une dos átomos, si lo hay.
    pub fn bond_between(&self, a: usize, b: usize) -> Option<usize> {
        self.neighbors(a).iter().find(|n| n.atom == b).map(|n| n.bond)
    }

    /// La lectura de las marcas aromáticas: ver [`crate::kekule`].
    pub fn kekule(&self) -> &crate::kekule::Kekule {
        self.kekule.get_or_init(|| crate::kekule::read(self))
    }

    /// Orden **efectivo** de un enlace: el escrito, salvo en una marca aromática
    /// de orden 1 a la que se le ha encontrado reparto de Kekulé. El escrito
    /// sigue en `bond(i).order`.
    pub fn order(&self, bond: usize) -> i32 {
        if self.bonds[bond].aromatic {
            self.kekule().orders[bond]
        } else {
            self.bonds[bond].order
        }
    }

    /// Los anillos de esta foto.
    pub fn rings(&self) -> &crate::cycles::Perception {
        self.rings.get_or_init(|| crate::cycles::perceive(self))
    }

    /// Hidrógenos sin dibujar más los dibujados sin más.
    pub fn implicit_hydrogens(&self, atom: usize) -> i32 {
        let drawn = self.neighbors(atom).iter().filter(|n| self.is_drawn_hydrogen(n.atom)).count();
        self.atoms[atom].hydrogens.max(0) + drawn as i32
    }

    pub(crate) fn mancude(&self) -> &crate::cip::Mancude {
        self.mancude.get_or_init(|| crate::cip::Mancude::new(self))
    }

    /// Un deuterio o un tritio que cuelga de un átomo. Para un nombre no es un sustituyente: es una
    /// modificación de ese átomo (P-82.2.1).
    pub fn is_isotopic_hydrogen(&self, atom: usize) -> bool {
        let seen = &self.atoms[atom];
        let near = self.neighbors(atom);
        seen.z == 1
            && seen.charge == 0
            && seen.isotope.is_some_and(|mass| mass > 1)
            && near.len() == 1
            && self.order(near[0].bond) == 1
            && self.atoms[near[0].atom].z != 1
    }

    /// Las masas de los hidrógenos isotópicos de un átomo, de menor a mayor.
    pub fn isotopic_hydrogens(&self, atom: usize) -> Vec<i32> {
        let near = self.neighbors(atom).iter().filter(|near| self.is_isotopic_hydrogen(near.atom));
        let mut masses: Vec<i32> = near.filter_map(|near| self.atoms[near.atom].isotope).collect();
        masses.sort_unstable();
        masses
    }

    /// Si este átomo es un hidrógeno dibujado sin más: ni isótopo, ni carga, ni
    /// radical, y unido por un enlace sencillo a un solo átomo que no es otro
    /// hidrógeno. Dibujarlo o no es la misma molécula.
    pub fn is_drawn_hydrogen(&self, atom: usize) -> bool {
        let seen = &self.atoms[atom];
        if seen.z != 1 || seen.isotope.is_some() || seen.charge != 0 || seen.radical || seen.hydrogens != 0 {
            return false;
        }
        let [only] = self.neighbors(atom) else { return false };
        let bond = &self.bonds[only.bond];
        bond.kind == Link::Covalent && bond.order == 1 && !self.atoms[only.atom].is_hydrogen()
    }

    /// Suma de los órdenes escritos de los enlaces de un átomo. No es una
    /// valencia: no mira hidrógenos, ni carga, ni modelo.
    pub fn order_sum(&self, atom: usize) -> i32 {
        self.neighbors(atom).iter().map(|n| self.bonds[n.bond].order.max(0)).sum()
    }

    /// Subgrafo inducido por un conjunto de átomos, como otra foto. Los
    /// identificadores del documento se conservan: el mapeo sigue valiendo.
    pub fn induced(&self, atoms: &[usize]) -> Molecule {
        let keep: std::collections::HashSet<usize> = atoms.iter().copied().collect();
        let atoms: Vec<Atom> = atoms.iter().map(|index| self.atoms[*index].clone()).collect();
        let bonds: Vec<Bond> = self
            .bonds
            .iter()
            .enumerate()
            .filter(|(index, _)| {
                let (a, b) = self.ends[*index];
                keep.contains(&a) && keep.contains(&b)
            })
            .map(|(_, bond)| bond.clone())
            .collect();
        Molecule::new(atoms, bonds, self.policy)
    }

    /// Subgrafo de átomos pesados: fuera los hidrógenos. Es lo que miran
    /// casi todos los descriptores topológicos, y hay que decirlo cuando se
    /// usa.
    pub fn heavy(&self) -> Molecule {
        let atoms: Vec<usize> =
            (0..self.atoms.len()).filter(|index| !self.atoms[*index].is_hydrogen()).collect();
        self.induced(&atoms)
    }
}

/// Número atómico de un símbolo. Cero si no es un elemento: los grupos R,
/// los comodines y las abreviaturas no lo son, y conviene que se note.
pub fn atomic_number(symbol: &str) -> u8 {
    // Los de siempre, primero: en una molécula orgánica el 99 % de los
    // átomos son uno de éstos, y recorrer la tabla entera para cada uno se
    // nota al tomar la foto de una molécula grande.
    match symbol {
        "C" => return 6,
        "H" => return 1,
        "O" => return 8,
        "N" => return 7,
        "S" => return 16,
        "P" => return 15,
        "F" => return 9,
        "Cl" => return 17,
        "Br" => return 35,
        "I" => return 53,
        "Si" => return 14,
        "B" => return 5,
        _ => {}
    }
    const TABLE: [&str; 118] = [
        "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
        "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br",
        "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te",
        "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm",
        "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
        "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
        "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    TABLE.iter().position(|name| *name == symbol).map_or(0, |index| index as u8 + 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::{benzene, chain};

    #[test]
    fn the_photograph_keeps_the_document_identifiers() {
        let m = chain(&["C", "C", "O"]);
        assert_eq!(m.atom_count(), 3);
        assert_eq!(m.bond_count(), 2);
        for index in 0..m.atom_count() {
            assert_eq!(m.index_of(m.atom_id(index)), Some(index));
        }
        assert_eq!(m.index_of(999), None);
    }

    #[test]
    fn neighbours_are_contiguous_and_in_a_fixed_order() {
        let m = benzene();
        for index in 0..m.atom_count() {
            assert_eq!(m.degree(index), 2);
            let ids: Vec<_> = m.neighbors(index).iter().map(|n| m.atom_id(n.atom)).collect();
            let mut sorted = ids.clone();
            sorted.sort_unstable();
            assert_eq!(ids, sorted, "los vecinos salen ordenados");
        }
        assert_eq!(m.bond_count(), 6);
    }

    #[test]
    fn what_the_photograph_leaves_out_is_written_down() {
        let atoms = vec![Atom::new(1, "C"), Atom::new(2, "O")];
        let bonds = vec![
            Bond::new(10, 1, 2, 1),
            Bond::new(11, 1, 2, 1),                                     // repetido
            Bond::new(12, 1, 1, 1),                                     // a sí mismo
            Bond::new(13, 1, 77, 1),                                    // extremo ausente
            Bond { kind: Link::Noncovalent, ..Bond::new(14, 1, 2, 0) }, // no covalente
        ];
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!(m.bond_count(), 1);
        assert_eq!(m.skipped().len(), 4);
        assert!(m.skipped().iter().any(|(id, why)| *id == 11 && why.contains("ya estaba")));
    }

    #[test]
    fn the_policy_decides_what_is_a_bond() {
        let atoms = vec![Atom::new(1, "N"), Atom::new(2, "Cu"), Atom::new(3, "O")];
        let bonds = vec![
            Bond { kind: Link::Coordination, ..Bond::new(10, 1, 2, 0) },
            Bond { kind: Link::Noncovalent, ..Bond::new(11, 2, 3, 0) },
        ];
        let covalent = Molecule::new(atoms.clone(), bonds.clone(), Policy::Covalent);
        let sphere = Molecule::new(atoms.clone(), bonds.clone(), Policy::WithCoordination);
        let all = Molecule::new(atoms, bonds, Policy::Everything);
        assert_eq!((covalent.bond_count(), sphere.bond_count(), all.bond_count()), (0, 1, 2));
    }

    #[test]
    fn heavy_atoms_only_is_another_photograph() {
        // Metano con los cuatro hidrógenos escritos.
        let mut atoms = vec![Atom::new(1, "C")];
        let mut bonds = Vec::new();
        for n in 0..4 {
            atoms.push(Atom::new(2 + n, "H"));
            bonds.push(Bond::new(10 + n, 1, 2 + n, 1));
        }
        let m = Molecule::new(atoms, bonds, Policy::Covalent);
        assert_eq!((m.atom_count(), m.bond_count()), (5, 4));
        let heavy = m.heavy();
        assert_eq!((heavy.atom_count(), heavy.bond_count()), (1, 0));
        assert_eq!(heavy.atom_id(0), 1);
    }

    #[test]
    fn an_empty_photograph_answers_without_breaking() {
        let m = Molecule::empty();
        assert!(m.is_empty());
        assert_eq!(m.atom_count(), 0);
        assert_eq!(m.index_of(1), None);
    }

    #[test]
    fn a_pseudo_atom_is_not_an_element() {
        assert_eq!(atomic_number("C"), 6);
        assert_eq!(atomic_number("Fe"), 26);
        assert_eq!(atomic_number("R"), 0);
        assert!(Atom::new(1, "R").is_pseudo());
        assert!(!Atom::new(1, "N").is_pseudo());
    }
}
