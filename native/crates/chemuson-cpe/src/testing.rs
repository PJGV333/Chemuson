//! Infraestructura de las pruebas metamórficas: transformaciones de una foto que
//! **no** cambian la molécula, con semilla fija y con el mapa para volver.
//!
//! No es para producción: es para comprobar que ninguna decisión química depende
//! de cómo está guardada la molécula.

use crate::graph::{Atom, Bond, Molecule};
use crate::AtomId;

/// Un generador pequeño y reproducible (xorshift64*). No sirve para nada serio.
#[derive(Clone, Debug)]
pub struct Dice(u64);

impl Dice {
    pub fn new(seed: u64) -> Self {
        Dice(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }

    pub fn draw(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    pub fn below(&mut self, limit: usize) -> usize {
        ((self.draw() >> 33) as usize) % limit.max(1)
    }

    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() {
            items.swap(i, self.below(i + 1));
        }
    }
}

/// Una foto equivalente y de dónde viene cada átomo suyo.
pub struct Shuffled {
    pub m: Molecule,
    /// Índice en la foto original del átomo `i` de la nueva; `None` si es un
    /// hidrógeno que aquí se ha dibujado.
    pub from: Vec<Option<usize>>,
}

impl Shuffled {
    /// Un conjunto de átomos de la foto nueva, en índices de la original.
    pub fn back(&self, atoms: &[usize]) -> Vec<usize> {
        let mut out: Vec<usize> = atoms.iter().filter_map(|atom| self.from[*atom]).collect();
        out.sort_unstable();
        out
    }
}

/// Permuta el orden de átomos y enlaces, cambia los identificadores e invierte
/// extremos.
pub fn shuffled(m: &Molecule, dice: &mut Dice) -> Shuffled {
    let n = m.atom_count();
    let mut order: Vec<usize> = (0..n).collect();
    dice.shuffle(&mut order);
    let mut ids: Vec<AtomId> = (1..=n as AtomId).map(|id| id * 3 + 5).collect();
    dice.shuffle(&mut ids);
    let atoms: Vec<Atom> = order.iter().map(|old| Atom { id: ids[*old], ..m.atom(*old).clone() }).collect();
    let mut bonds: Vec<Bond> = (0..m.bond_count())
        .map(|bond| {
            let (a, b) = m.ends(bond);
            let (a, b) = if dice.below(2) == 0 { (a, b) } else { (b, a) };
            Bond { a: ids[a], b: ids[b], ..m.bond(bond).clone() }
        })
        .collect();
    dice.shuffle(&mut bonds);
    for (index, bond) in bonds.iter_mut().enumerate() {
        bond.id = 10_000 + index as i64;
    }
    Shuffled { m: Molecule::new(atoms, bonds, m.policy()), from: order.into_iter().map(Some).collect() }
}

/// Dibuja como átomos los hidrógenos implícitos: todos, o cada uno a suertes.
pub fn with_drawn_hydrogens(m: &Molecule, mut pick: impl FnMut() -> bool) -> Shuffled {
    let mut atoms = m.atoms().to_vec();
    let mut bonds = m.bonds().to_vec();
    let mut from: Vec<Option<usize>> = (0..m.atom_count()).map(Some).collect();
    let mut id = atoms.iter().map(|atom| atom.id).max().unwrap_or(0) + 1;
    let mut link = bonds.iter().map(|bond| bond.id).max().unwrap_or(0) + 1;
    for index in 0..m.atom_count() {
        for _ in 0..m.atom(index).hydrogens.max(0) {
            if pick() {
                atoms[index].hydrogens -= 1;
                bonds.push(Bond::new(link, atoms[index].id, id, 1));
                atoms.push(Atom::new(id, "H"));
                from.push(None);
                id += 1;
                link += 1;
            }
        }
    }
    Shuffled { m: Molecule::new(atoms, bonds, m.policy()), from }
}

/// Las otras formas de Kekulé de una molécula: gira los dobles de los ciclos
/// alternantes que encuentra. Devuelve la misma si no hay ninguno.
pub fn other_kekule(m: &Molecule, dice: &mut Dice) -> Molecule {
    let mut bonds = m.bonds().to_vec();
    let rings = crate::cycles::perceive(m).rings;
    for _ in 0..rings.len() * 2 {
        if rings.is_empty() {
            break;
        }
        let ring = &rings[dice.below(rings.len())];
        let doubles = ring.bonds.iter().filter(|bond| bonds[**bond].order == 2).count();
        if ring.size() == 2 * doubles && ring.bonds.iter().all(|bond| bonds[*bond].order <= 2) {
            for bond in &ring.bonds {
                bonds[*bond].order = 3 - bonds[*bond].order;
            }
        }
    }
    Molecule::new(m.atoms().to_vec(), bonds, m.policy())
}

/// La misma molécula con sus anillos aromáticos escritos como marca de orden 1.
pub fn marked(m: &Molecule) -> Molecule {
    let rings = crate::cycles::perceive(m);
    let parts = crate::chemistry::aromatic_parts(m, &rings);
    let mut bonds = m.bonds().to_vec();
    let mut atoms = m.atoms().to_vec();
    for ring in &parts.rings {
        for bond in &rings.rings[*ring].bonds {
            bonds[*bond].order = 1;
            bonds[*bond].aromatic = true;
        }
        for atom in &rings.rings[*ring].atoms {
            atoms[*atom].aromatic = true;
        }
    }
    Molecule::new(atoms, bonds, m.policy())
}
