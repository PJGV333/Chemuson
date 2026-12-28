//! Moléculas de juguete para las pruebas del motor, construidas a mano o
//! desde la red hexagonal. No son datos químicos de producción: son los
//! controles con los que se comprueba que la topología sale bien.

use crate::graph::{Atom, Bond, Molecule, Policy};
use crate::AtomId;

/// Cadena de átomos, cada uno unido al siguiente por un enlace sencillo.
pub fn chain(elements: &[&str]) -> Molecule {
    let atoms: Vec<Atom> = elements.iter().enumerate().map(|(i, e)| Atom::new(i as AtomId + 1, *e)).collect();
    let bonds: Vec<Bond> =
        (1..elements.len()).map(|i| Bond::new(100 + i as i64, i as AtomId, i as AtomId + 1, 1)).collect();
    Molecule::new(atoms, bonds, Policy::Covalent)
}

/// Anillo de `size` carbonos.
pub fn ring(size: usize) -> Molecule {
    let atoms: Vec<Atom> = (0..size).map(|i| Atom::new(i as AtomId + 1, "C")).collect();
    let bonds: Vec<Bond> = (0..size)
        .map(|i| {
            let next = (i + 1) % size;
            Bond::new(100 + i as i64, i as AtomId + 1, next as AtomId + 1, 1)
        })
        .collect();
    Molecule::new(atoms, bonds, Policy::Covalent)
}

/// Molécula desde pares de índices 1..n, todos carbonos.
pub fn skeleton(size: usize, edges: &[(AtomId, AtomId)]) -> Molecule {
    let atoms: Vec<Atom> = (0..size).map(|i| Atom::new(i as AtomId + 1, "C")).collect();
    let bonds: Vec<Bond> =
        edges.iter().enumerate().map(|(i, (a, b))| Bond::new(100 + i as i64, *a, *b, 1)).collect();
    Molecule::new(atoms, bonds, Policy::Covalent)
}

/// Una molécula escrita a mano: `(elemento, hidrógenos, carga)` por átomo,
/// numerados desde 1, y `(a, b, orden)` por enlace.
///
/// Es la forma corta de escribir los casos de prueba sin inventar un
/// analizador de SMILES dentro del motor.
pub fn drawn(atoms: &[(&str, i32, i32)], bonds: &[(AtomId, AtomId, i32)]) -> Molecule {
    let atoms: Vec<Atom> = atoms
        .iter()
        .enumerate()
        .map(|(i, (element, hydrogens, charge))| Atom {
            hydrogens: *hydrogens,
            charge: *charge,
            ..Atom::new(i as AtomId + 1, *element)
        })
        .collect();
    let bonds: Vec<Bond> = bonds
        .iter()
        .enumerate()
        .map(|(i, (a, b, order))| Bond::new(100 + i as i64, *a, *b, *order))
        .collect();
    Molecule::new(atoms, bonds, Policy::Covalent)
}

/// Hexágonos fusionados de una red hexagonal: `centers` en coordenadas de
/// la red, donde (1,0) es el hexágono de al lado y (0,1) el de arriba a la
/// derecha. Así salen exactos el naftaleno, el antraceno, el fenantreno, el
/// pireno y el coroneno, sin escribir treinta enlaces a mano.
pub fn fused(centers: &[(i32, i32)]) -> Molecule {
    let root3 = 3.0_f64.sqrt();
    let key = |x: f64, y: f64| ((x * 1000.0).round() as i64, (y * 1000.0).round() as i64);
    let mut places: Vec<(i64, i64)> = Vec::new();
    let mut hexagons: Vec<Vec<usize>> = Vec::new();
    for (a, b) in centers {
        let cx = *a as f64 * root3 + *b as f64 * root3 / 2.0;
        let cy = *b as f64 * 1.5;
        let mut corners = Vec::new();
        for step in 0..6 {
            let angle = std::f64::consts::PI / 6.0 + std::f64::consts::PI / 3.0 * step as f64;
            let point = key(cx + angle.cos(), cy + angle.sin());
            let index = places.iter().position(|p| *p == point).unwrap_or_else(|| {
                places.push(point);
                places.len() - 1
            });
            corners.push(index);
        }
        hexagons.push(corners);
    }
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for corners in &hexagons {
        for step in 0..6 {
            let (a, b) = (corners[step], corners[(step + 1) % 6]);
            let pair = (a.min(b), a.max(b));
            if !edges.contains(&pair) {
                edges.push(pair);
            }
        }
    }
    let atoms: Vec<Atom> = (0..places.len()).map(|i| Atom::new(i as AtomId + 1, "C")).collect();
    let bonds: Vec<Bond> = edges
        .iter()
        .enumerate()
        .map(|(i, (a, b))| {
            let mut bond = Bond::new(100 + i as i64, *a as AtomId + 1, *b as AtomId + 1, 1);
            bond.aromatic = true;
            bond
        })
        .collect();
    Molecule::new(atoms, bonds, Policy::Covalent)
}

pub fn benzene() -> Molecule {
    fused(&[(0, 0)])
}

pub fn naphthalene() -> Molecule {
    fused(&[(0, 0), (1, 0)])
}

pub fn anthracene() -> Molecule {
    fused(&[(0, 0), (1, 0), (2, 0)])
}

pub fn phenanthrene() -> Molecule {
    fused(&[(0, 0), (1, 0), (1, 1)])
}

pub fn pyrene() -> Molecule {
    fused(&[(0, 0), (1, 0), (0, 1), (1, 1)])
}

pub fn coronene() -> Molecule {
    fused(&[(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)])
}

/// Cubano: ocho vértices, doce aristas.
pub fn cubane() -> Molecule {
    skeleton(
        8,
        &[(1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5), (1, 5), (2, 6), (3, 7), (4, 8)],
    )
}

/// Adamantano: diez carbonos, doce enlaces, tres ciclos independientes.
pub fn adamantane() -> Molecule {
    skeleton(
        10,
        &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7), (3, 8), (5, 9), (7, 10), (8, 10), (9, 10)],
    )
}

/// Norbornano: biciclo[2.2.1]heptano.
pub fn norbornane() -> Molecule {
    skeleton(7, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7), (7, 4)])
}

/// Espiro[4.5]decano: dos anillos que comparten **un solo átomo**.
pub fn spiro() -> Molecule {
    skeleton(10, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 1), (1, 6), (6, 7), (7, 8), (8, 9), (9, 10), (10, 1)])
}

/// Bifenilo: dos anillos unidos por un enlace, no fusionados.
pub fn biphenyl() -> Molecule {
    let a = fused(&[(0, 0)]);
    let mut atoms: Vec<Atom> = a.atoms().to_vec();
    let mut bonds: Vec<Bond> = a.bonds().to_vec();
    let shift = atoms.len() as AtomId;
    for atom in a.atoms() {
        atoms.push(Atom::new(atom.id + shift, "C"));
    }
    for (index, bond) in a.bonds().iter().enumerate() {
        let mut copy = Bond::new(1000 + index as i64, bond.a + shift, bond.b + shift, 1);
        copy.aromatic = true;
        bonds.push(copy);
    }
    bonds.push(Bond::new(2000, 1, 1 + shift, 1));
    Molecule::new(atoms, bonds, Policy::Covalent)
}

/// Macrociclo de 18 miembros con seis oxígenos: el 18-corona-6.
pub fn crown_ether() -> Molecule {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    for unit in 0..6 {
        let base = unit * 3;
        atoms.push(Atom::new(base + 1, "O"));
        atoms.push(Atom::new(base + 2, "C"));
        atoms.push(Atom::new(base + 3, "C"));
    }
    for unit in 0..6 {
        let base = unit * 3;
        bonds.push(Bond::new(100 + base, base + 1, base + 2, 1));
        bonds.push(Bond::new(101 + base, base + 2, base + 3, 1));
        let next = if unit == 5 { 1 } else { base + 4 };
        bonds.push(Bond::new(102 + base, base + 3, next, 1));
    }
    Molecule::new(atoms, bonds, Policy::Covalent)
}

/// Dos moléculas en la misma hoja, sin nada que las una.
pub fn two_pieces() -> Molecule {
    let a = benzene();
    let mut atoms: Vec<Atom> = a.atoms().to_vec();
    let mut bonds: Vec<Bond> = a.bonds().to_vec();
    atoms.push(Atom::new(500, "O"));
    atoms.push(Atom::new(501, "H"));
    atoms.push(Atom::new(502, "H"));
    bonds.push(Bond::new(600, 500, 501, 1));
    bonds.push(Bond::new(601, 500, 502, 1));
    Molecule::new(atoms, bonds, Policy::Covalent)
}
