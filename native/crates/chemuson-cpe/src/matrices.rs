//! Matrices del grafo molecular, construidas **bajo demanda**.
//!
//! Ninguna de éstas vive en el documento ni se recalcula al editar: se piden
//! cuando hacen falta y se tiran. Las filas y las columnas van siempre en el
//! orden de los índices densos de la foto, y [`Matrix::ids`] dice a qué
//! átomo del documento corresponde cada una, para que nadie confunda una
//! posición con una identidad.

use crate::graph::Molecule;
use crate::topology::{self, Walk};
use crate::AtomId;

/// Más de esto no se construye: una matriz densa de 2000×2000 son 32 MiB, y
/// a partir de ahí hay que usar las consultas del grafo, que no la
/// materializan.
pub const LIMIT_CELLS: usize = 4_000_000;

/// Por qué no se pudo construir.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TooBig {
    /// Celdas que habría necesitado.
    Cells(usize),
}

/// Matriz densa con el significado de sus filas escrito al lado.
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub columns: usize,
    pub values: Vec<f64>,
    /// Identificador del documento de cada fila, en orden.
    pub ids: Vec<AtomId>,
    /// Qué es esta matriz, en una línea.
    pub about: &'static str,
}

impl Matrix {
    pub fn at(&self, row: usize, column: usize) -> f64 {
        self.values[row * self.columns + column]
    }

    fn set(&mut self, row: usize, column: usize, value: f64) {
        self.values[row * self.columns + column] = value;
    }

    fn new(rows: usize, columns: usize, ids: Vec<AtomId>, about: &'static str) -> Result<Self, TooBig> {
        let cells = rows.saturating_mul(columns);
        if cells > LIMIT_CELLS {
            return Err(TooBig::Cells(cells));
        }
        Ok(Self { rows, columns, values: vec![0.0; cells], ids, about })
    }

    /// La misma matriz, sólo con lo que no es cero: (fila, columna, valor).
    pub fn sparse(&self) -> Vec<(usize, usize, f64)> {
        let mut out = Vec::new();
        for row in 0..self.rows {
            for column in 0..self.columns {
                let value = self.at(row, column);
                if value != 0.0 {
                    out.push((row, column, value));
                }
            }
        }
        out
    }

    pub fn is_symmetric(&self) -> bool {
        self.rows == self.columns
            && (0..self.rows).all(|row| (0..row).all(|column| self.at(row, column) == self.at(column, row)))
    }
}

fn ids_of(m: &Molecule) -> Vec<AtomId> {
    (0..m.atom_count()).map(|index| m.atom_id(index)).collect()
}

/// Adyacencia **A**: un uno donde hay enlace. No dice el orden.
pub fn adjacency(m: &Molecule) -> Result<Matrix, TooBig> {
    let mut matrix = Matrix::new(m.atom_count(), m.atom_count(), ids_of(m), "adyacencia")?;
    for bond in 0..m.bond_count() {
        let (a, b) = m.ends(bond);
        matrix.set(a, b, 1.0);
        matrix.set(b, a, 1.0);
    }
    Ok(matrix)
}

/// Órdenes de enlace: el orden **escrito**. Un enlace declarado aromático
/// lleva aquí su orden de Kekulé, no 1,5: la escritura aromática no es una
/// medida física del orden del enlace.
pub fn bond_orders(m: &Molecule) -> Result<Matrix, TooBig> {
    let mut matrix = Matrix::new(m.atom_count(), m.atom_count(), ids_of(m), "órdenes de enlace")?;
    for bond in 0..m.bond_count() {
        let (a, b) = m.ends(bond);
        let order = m.bond(bond).order as f64;
        matrix.set(a, b, order);
        matrix.set(b, a, order);
    }
    Ok(matrix)
}

/// Grados **D**: diagonal con el número de enlaces de cada átomo.
pub fn degrees(m: &Molecule) -> Result<Matrix, TooBig> {
    let mut matrix = Matrix::new(m.atom_count(), m.atom_count(), ids_of(m), "grados")?;
    for atom in 0..m.atom_count() {
        matrix.set(atom, atom, m.degree(atom) as f64);
    }
    Ok(matrix)
}

/// Laplaciana **L = D − A**.
pub fn laplacian(m: &Molecule) -> Result<Matrix, TooBig> {
    let mut matrix = Matrix::new(m.atom_count(), m.atom_count(), ids_of(m), "laplaciana")?;
    for atom in 0..m.atom_count() {
        matrix.set(atom, atom, m.degree(atom) as f64);
    }
    for bond in 0..m.bond_count() {
        let (a, b) = m.ends(bond);
        matrix.set(a, b, -1.0);
        matrix.set(b, a, -1.0);
    }
    Ok(matrix)
}

/// Incidencia orientada **B**, de átomos por enlaces: −1 en el primer
/// extremo del enlace y +1 en el segundo, con «primero» y «segundo» tomados
/// del orden en que el enlace guarda sus extremos. La orientación es
/// arbitraria pero **fija y documentada**: con ella se cumple B·Bᵀ = L.
pub fn incidence(m: &Molecule) -> Result<Matrix, TooBig> {
    let mut matrix = Matrix::new(m.atom_count(), m.bond_count(), ids_of(m), "incidencia orientada")?;
    for bond in 0..m.bond_count() {
        let (a, b) = m.ends(bond);
        matrix.set(a, bond, -1.0);
        matrix.set(b, bond, 1.0);
    }
    Ok(matrix)
}

/// Producto **B·Bᵀ**, para comprobar la identidad con la laplaciana.
pub fn times_transpose(b: &Matrix) -> Matrix {
    let mut out = Matrix {
        rows: b.rows,
        columns: b.rows,
        values: vec![0.0; b.rows * b.rows],
        ids: b.ids.clone(),
        about: "B por B transpuesta",
    };
    for row in 0..b.rows {
        for column in 0..b.rows {
            let value: f64 = (0..b.columns).map(|k| b.at(row, k) * b.at(column, k)).sum();
            out.set(row, column, value);
        }
    }
    out
}

/// Distancias topológicas: número de enlaces del camino más corto.
/// **`None` donde no se llega**, que no es lo mismo que cero.
pub fn distances(m: &Molecule) -> Result<Vec<Vec<Option<u32>>>, TooBig> {
    let cells = m.atom_count().saturating_mul(m.atom_count());
    if cells > LIMIT_CELLS {
        return Err(TooBig::Cells(cells));
    }
    Ok((0..m.atom_count()).map(|atom| topology::distances(m, &[atom], &Walk::anywhere())).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::*;
    use crate::graph::{Atom, Bond, Molecule, Policy};

    /// Metano con los cuatro hidrógenos escritos.
    fn methane() -> Molecule {
        let mut atoms = vec![Atom::new(1, "C")];
        let mut bonds = Vec::new();
        for n in 0..4 {
            atoms.push(Atom::new(2 + n, "H"));
            bonds.push(Bond::new(10 + n, 1, 2 + n, 1));
        }
        Molecule::new(atoms, bonds, Policy::Covalent)
    }

    fn ethene() -> Molecule {
        let atoms = vec![Atom::new(1, "C"), Atom::new(2, "C")];
        Molecule::new(atoms, vec![Bond::new(10, 1, 2, 2)], Policy::Covalent)
    }

    fn ethyne() -> Molecule {
        let atoms = vec![Atom::new(1, "C"), Atom::new(2, "C")];
        Molecule::new(atoms, vec![Bond::new(10, 1, 2, 3)], Policy::Covalent)
    }

    #[test]
    fn the_adjacency_is_symmetric_and_the_degrees_add_up() {
        for (name, m) in [
            ("metano", methane()),
            ("eteno", ethene()),
            ("ciclohexano", ring(6)),
            ("benceno", benzene()),
            ("naftaleno", naphthalene()),
            ("piridina", ring(6)),
            ("dos piezas", two_pieces()),
        ] {
            let a = adjacency(&m).expect("cabe");
            assert!(a.is_symmetric(), "{name}: la adyacencia es simétrica");
            let total: f64 = a.values.iter().sum();
            assert_eq!(total, 2.0 * m.bond_count() as f64, "{name}: Σ grados = 2E");
            assert!((0..m.atom_count()).all(|i| a.at(i, i) == 0.0), "{name}: sin lazos");
        }
    }

    #[test]
    fn the_laplacian_rows_add_to_zero() {
        for m in [methane(), ring(6), benzene(), naphthalene(), cubane(), two_pieces()] {
            let l = laplacian(&m).expect("cabe");
            for row in 0..l.rows {
                let sum: f64 = (0..l.columns).map(|column| l.at(row, column)).sum();
                assert_eq!(sum, 0.0, "cada fila de la laplaciana suma cero");
            }
        }
    }

    #[test]
    fn incidence_times_its_transpose_is_the_laplacian() {
        for (name, m) in [
            ("metano", methane()),
            ("etino", ethyne()),
            ("ciclohexano", ring(6)),
            ("benceno", benzene()),
            ("naftaleno", naphthalene()),
            ("norbornano", norbornane()),
            ("dos piezas", two_pieces()),
        ] {
            let b = incidence(&m).expect("cabe");
            let product = times_transpose(&b);
            let l = laplacian(&m).expect("cabe");
            assert_eq!(product.values, l.values, "{name}: B·Bᵀ = L");
        }
    }

    #[test]
    fn the_orders_are_what_was_written() {
        let m = ethyne();
        let orders = bond_orders(&m).expect("cabe");
        assert_eq!(orders.at(0, 1), 3.0);
        let aromatic = benzene();
        let orders = bond_orders(&aromatic).expect("cabe");
        let (a, b) = aromatic.ends(0);
        assert_eq!(orders.at(a, b), 1.0, "la escritura aromática no vale 1,5 aquí");
        assert!(aromatic.bond(0).aromatic, "pero la aromaticidad declarada está");
    }

    #[test]
    fn unreachable_is_not_zero() {
        let m = two_pieces();
        let table = distances(&m).expect("cabe");
        let pieces = topology::components(&m);
        let (here, there) = (pieces[0][0], pieces[1][0]);
        assert_eq!(table[here][here], Some(0));
        assert_eq!(table[here][there], None, "entre piezas no hay distancia, y no es cero");
    }

    #[test]
    fn distances_in_benzene_are_the_ones_of_the_hexagon() {
        let m = benzene();
        let table = distances(&m).expect("cabe");
        let mut counts = [0usize; 4];
        for row in &table {
            for value in row.iter().flatten() {
                counts[*value as usize] += 1;
            }
        }
        assert_eq!(counts, [6, 12, 12, 6], "cada átomo: uno a 0, dos a 1, dos a 2, uno a 3");
    }

    #[test]
    fn a_matrix_too_big_is_refused_instead_of_eating_the_memory() {
        let elements = vec!["C"; 2500];
        let m = crate::examples::chain(&elements);
        assert_eq!(adjacency(&m), Err(TooBig::Cells(6_250_000)));
        assert!(distances(&m).is_err());
        // Pero las consultas del grafo siguen funcionando sin materializarla.
        let far = topology::distances(&m, &[0], &Walk::anywhere());
        assert_eq!(far[2499], Some(2499));
    }

    #[test]
    fn the_rows_say_which_atom_they_are() {
        let m = naphthalene();
        let a = adjacency(&m).expect("cabe");
        assert_eq!(a.ids.len(), m.atom_count());
        for (row, id) in a.ids.iter().enumerate() {
            assert_eq!(*id, m.atom_id(row));
        }
    }
}
