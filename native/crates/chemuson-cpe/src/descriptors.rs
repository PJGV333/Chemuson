//! Descriptores topológicos, con su definición al lado.
//!
//! Todos los de aquí se calculan sobre el **subgrafo de átomos pesados**
//! salvo que se diga otra cosa, que es la convención de la literatura; la
//! función que los calcula lo recibe explícitamente para que nadie tenga
//! que adivinarlo. Son descriptores **topológicos**: salen del grafo y de
//! nada más. No son propiedades fisicoquímicas medidas ni calculadas.

use crate::cycles;
use crate::graph::Molecule;
use crate::topology::{self, Walk};

/// Lo que se puede decir de una molécula mirando sólo su grafo.
#[derive(Debug, Clone, PartialEq)]
pub struct Descriptors {
    /// Átomos de la foto, hidrógenos incluidos si estaban.
    pub atoms: usize,
    /// Átomos que no son hidrógeno.
    pub heavy_atoms: usize,
    pub bonds: usize,
    /// Trozos independientes.
    pub fragments: usize,
    /// Cuántos átomos tienen grado 1, 2, 3… `degrees[k]` es cuántos de
    /// grado `k`.
    pub degrees: Vec<usize>,
    /// μ = E − V + C: ciclos independientes.
    pub cyclomatic: usize,
    /// Anillos de la base mínima.
    pub rings: usize,
    /// Sistemas de anillos.
    pub ring_systems: usize,
    /// Σ de las distancias topológicas entre pares, contando cada par una
    /// vez. Sólo tiene sentido en una molécula de una pieza: con varias,
    /// los pares inalcanzables no se cuentan y se avisa.
    pub wiener: Option<u64>,
    /// Primer índice de Zagreb: Σ d(v)².
    pub zagreb_first: u64,
    /// Segundo índice de Zagreb: Σ_{uv ∈ E} d(u)·d(v).
    pub zagreb_second: u64,
    /// Índice de Randić: Σ_{uv ∈ E} 1/√(d(u)·d(v)).
    pub randic: f64,
    /// Enlaces sencillos, fuera de anillo, entre dos átomos que no son
    /// terminales. Es la definición topológica corriente; **no** descuenta
    /// amidas ni otros enlaces con barrera alta, que ya es modelo químico.
    pub rotatable: usize,
    /// El camino más largo entre dos átomos de la misma pieza.
    pub diameter: Option<u32>,
    /// Si algo se ha dejado de contar y por qué.
    pub notes: Vec<String>,
}

/// Calcula los descriptores. `heavy_only` dice si se mira el subgrafo de
/// átomos pesados, que es lo que hace la literatura.
pub fn of(m: &Molecule, heavy_only: bool) -> Descriptors {
    let full = m;
    let owned;
    let m = if heavy_only {
        owned = m.heavy();
        &owned
    } else {
        m
    };

    let pieces = topology::components(m);
    let mut degrees = Vec::new();
    for atom in 0..m.atom_count() {
        let degree = m.degree(atom);
        if degrees.len() <= degree {
            degrees.resize(degree + 1, 0);
        }
        degrees[degree] += 1;
    }

    let perception = cycles::perceive(m);
    let mut notes = Vec::new();

    let (wiener, diameter) = {
        let cells = m.atom_count().saturating_mul(m.atom_count());
        if cells > crate::matrices::LIMIT_CELLS {
            notes.push("la molécula es demasiado grande para recorrer todos los pares".into());
            (None, None)
        } else {
            let mut sum: u64 = 0;
            let mut longest = 0u32;
            let mut unreachable = false;
            for atom in 0..m.atom_count() {
                let found = topology::distances(m, &[atom], &Walk::anywhere());
                for (other, step) in found.iter().enumerate() {
                    match step {
                        Some(step) if other > atom => {
                            sum += u64::from(*step);
                            longest = longest.max(*step);
                        }
                        None if other > atom => unreachable = true,
                        _ => {}
                    }
                }
            }
            if unreachable {
                notes.push(
                    "hay más de una pieza: el índice de Wiener no se da, porque habría pares sin distancia"
                        .into(),
                );
                (None, Some(longest))
            } else {
                (Some(sum), Some(longest))
            }
        }
    };

    let zagreb_first: u64 = (0..m.atom_count()).map(|atom| (m.degree(atom) as u64).pow(2)).sum();
    let zagreb_second: u64 = (0..m.bond_count())
        .map(|bond| {
            let (a, b) = m.ends(bond);
            (m.degree(a) * m.degree(b)) as u64
        })
        .sum();
    let randic: f64 = (0..m.bond_count())
        .map(|bond| {
            let (a, b) = m.ends(bond);
            1.0 / ((m.degree(a) * m.degree(b)) as f64).sqrt()
        })
        .sum();

    let rotatable = (0..m.bond_count())
        .filter(|bond| {
            let (a, b) = m.ends(*bond);
            m.bond(*bond).order == 1
                && !m.bond(*bond).aromatic
                && !perception.bond_in_ring[*bond]
                && m.degree(a) > 1
                && m.degree(b) > 1
        })
        .count();

    if heavy_only && full.atom_count() != m.atom_count() {
        notes.push(format!(
            "calculado sobre {} átomos pesados; la foto traía {}",
            m.atom_count(),
            full.atom_count()
        ));
    }

    Descriptors {
        atoms: m.atom_count(),
        heavy_atoms: m.atoms().iter().filter(|atom| !atom.is_hydrogen()).count(),
        bonds: m.bond_count(),
        fragments: pieces.len(),
        degrees,
        cyclomatic: perception.cyclomatic,
        rings: perception.rings.len(),
        ring_systems: perception.systems.len(),
        wiener,
        zagreb_first,
        zagreb_second,
        randic,
        rotatable,
        diameter,
        notes,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::*;

    #[test]
    fn the_wiener_index_of_small_chains_is_the_one_on_paper() {
        // Cadena de n átomos: W = n(n² − 1)/6.
        for n in 2..=8usize {
            let elements = vec!["C"; n];
            let d = of(&chain(&elements), true);
            let expected = (n * (n * n - 1) / 6) as u64;
            assert_eq!(d.wiener, Some(expected), "cadena de {n}");
        }
    }

    #[test]
    fn the_wiener_index_of_a_ring_is_the_one_on_paper() {
        // Ciclo par de n átomos: W = n³/8.
        for n in [4usize, 6, 8, 10] {
            let d = of(&ring(n), true);
            assert_eq!(d.wiener, Some((n * n * n / 8) as u64), "ciclo de {n}");
        }
        // Benceno, a mano: seis pares a 1, seis a 2, tres a 3 → 6+12+9 = 27.
        assert_eq!(of(&benzene(), true).wiener, Some(27));
    }

    #[test]
    fn zagreb_and_randic_on_benzene() {
        let d = of(&benzene(), true);
        assert_eq!(d.zagreb_first, 24, "seis átomos de grado dos: 6·4");
        assert_eq!(d.zagreb_second, 24, "seis enlaces 2·2");
        assert!((d.randic - 3.0).abs() < 1e-12, "seis enlaces a 1/2");
    }

    #[test]
    fn a_ring_has_no_rotatable_bonds_and_a_chain_has_the_inner_ones() {
        assert_eq!(of(&ring(6), true).rotatable, 0);
        // Butano: tres enlaces, y sólo el del medio es rotable.
        let d = of(&chain(&["C", "C", "C", "C"]), true);
        assert_eq!(d.rotatable, 1);
        // Bifenilo: el enlace entre los anillos.
        assert_eq!(of(&biphenyl(), true).rotatable, 1);
    }

    #[test]
    fn hydrogens_are_left_out_when_that_is_what_was_asked() {
        let mut atoms = vec![crate::graph::Atom::new(1, "C"), crate::graph::Atom::new(2, "C")];
        let mut bonds = vec![crate::graph::Bond::new(10, 1, 2, 1)];
        for n in 0..6 {
            atoms.push(crate::graph::Atom::new(3 + n, "H"));
            bonds.push(crate::graph::Bond::new(20 + n, if n < 3 { 1 } else { 2 }, 3 + n, 1));
        }
        let ethane = crate::graph::Molecule::new(atoms, bonds, crate::graph::Policy::Covalent);
        let heavy = of(&ethane, true);
        let everything = of(&ethane, false);
        assert_eq!((heavy.atoms, heavy.bonds), (2, 1));
        assert_eq!((everything.atoms, everything.bonds), (8, 7));
        assert_eq!(heavy.wiener, Some(1));
        assert!(heavy.notes.iter().any(|note| note.contains("pesados")));
    }

    #[test]
    fn with_two_pieces_the_wiener_index_is_not_invented() {
        let d = of(&two_pieces(), true);
        assert_eq!(d.fragments, 2);
        assert_eq!(d.wiener, None);
        assert!(d.notes.iter().any(|note| note.contains("más de una pieza")));
    }

    #[test]
    fn rings_and_systems_are_counted_apart() {
        let d = of(&coronene(), true);
        assert_eq!((d.rings, d.ring_systems, d.cyclomatic), (7, 1, 7));
        let d = of(&biphenyl(), true);
        assert_eq!((d.rings, d.ring_systems, d.cyclomatic), (2, 2, 2));
    }
}
