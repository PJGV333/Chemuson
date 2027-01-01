//! Los centros con carga o con electrones desapareados de un esqueleto, y la operación que los da a
//! partir de su hidruro (P-70.3): sumar o quitar H⁺, H⁻ o H•.
//!
//! Lo que decide es cuántos enlaces tiene el átomo frente a los de su hidruro neutro. No se mira cómo se
//! dibujó: un N⁺ con cuatro enlaces es «-io», con dos «-ilio», y con tres no es ninguno de los dos.

use crate::graph::Molecule;

/// La operación, en el orden en que se citan sus sufijos (P-70.3.3.1).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    /// +H⁺
    Ium,
    /// −H⁻
    Ylium,
    /// −H⁺
    Ide,
    /// +H⁻
    Uide,
    /// −H•
    Yl,
    Ylidene,
    Ylidyne,
}

impl Kind {
    pub fn is_cation(self) -> bool {
        matches!(self, Kind::Ium | Kind::Ylium)
    }

    pub fn is_anion(self) -> bool {
        matches!(self, Kind::Ide | Kind::Uide)
    }

    pub fn is_radical(self) -> bool {
        matches!(self, Kind::Yl | Kind::Ylidene | Kind::Ylidyne)
    }
}

/// Un centro: qué se le hizo y cuántas veces.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Center {
    pub kind: Kind,
    pub times: usize,
    /// El número de enlaces del hidruro, si no es el normal (P-73.3.1, P-72.8.1).
    pub lambda: Option<i32>,
    /// Los que le quedan después de la operación.
    pub valence: i32,
}

/// Los enlaces de un átomo neutro en su hidruro.
pub fn standard(z: u8) -> Option<i32> {
    Some(match z {
        6 | 14 | 32 | 50 | 82 => 4,
        5 | 13 | 31 | 49 | 81 | 7 | 15 | 33 | 51 | 83 => 3,
        8 | 16 | 34 | 52 => 2,
        9 | 17 | 35 | 53 => 1,
        _ => return None,
    })
}

/// Lo que es este átomo, o nada si es neutro y completo o no se sabe decir con un solo sufijo.
pub fn center(m: &Molecule, atom: usize) -> Option<Center> {
    let seen = m.atom(atom);
    let normal = standard(seen.z)?;
    let drawn = m.neighbors(atom).iter().filter(|n| m.is_drawn_hydrogen(n.atom)).count() as i32;
    let bound = m.order_sum(atom) + m.implicit_hydrogens(atom) - drawn;
    let (charge, missing) = (seen.charge, normal - bound);
    let of = |kind, times: i32, lambda: Option<i32>| {
        Some(Center { kind, times: times.unsigned_abs() as usize, lambda, valence: bound })
    };
    if charge == 0 {
        return match missing {
            1 => of(Kind::Yl, 1, None),
            2 if normal > 2 => of(Kind::Ylidene, 1, None),
            3 if normal > 3 => of(Kind::Ylidyne, 1, None),
            _ => None,
        };
    }
    if missing == charge.abs() {
        return of(if charge > 0 { Kind::Ylium } else { Kind::Ide }, charge, None);
    }
    if charge.abs() != 1 || seen.radical {
        return None;
    }
    let high = matches!(seen.z, 15..=17 | 33..=35 | 51..=53 | 83);
    match (charge, -missing) {
        // Un enlace más de los que puede tener en el anillo neutro: «1λ⁴-benzopiran-1-ilio».
        (1, 1) if skeletal(m, atom) > normal => of(Kind::Ylium, 1, Some(normal + 2)),
        (1, 1) if seen.z != 6 && normal < 4 => of(Kind::Ium, 1, None),
        (-1, 1) if !matches!(seen.z, 6..=9) => of(Kind::Uide, 1, None),
        (1, 3 | 5) if high => of(Kind::Ium, 1, Some(bound - 1)),
        (-1, 3 | 5) if high || seen.z == 14 => of(Kind::Uide, 1, Some(bound - 1)),
        _ => None,
    }
}

/// Los enlaces que tiene dentro de sus anillos.
fn skeletal(m: &Molecule, atom: usize) -> i32 {
    if !m.rings().atom_in_ring[atom] {
        return 0;
    }
    let near = m.neighbors(atom).iter().filter(|n| m.rings().bond_in_ring[n.bond]);
    near.map(|n| m.order(n.bond)).sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;

    /// Un solo átomo con sus hidrógenos y su carga.
    fn alone(element: &'static str, hydrogens: i32, charge: i32) -> Option<(Kind, usize, i32)> {
        let m = drawn(&[(element, hydrogens, charge)], &[]);
        center(&m, 0).map(|one| (one.kind, one.times, one.valence))
    }

    #[test]
    fn the_operation_comes_from_the_bonds_and_the_charge_together() {
        for (element, hydrogens, charge, expected) in [
            ("N", 4, 1, Kind::Ium),
            ("N", 2, 1, Kind::Ylium),
            ("C", 3, 1, Kind::Ylium),
            ("C", 3, -1, Kind::Ide),
            ("B", 4, -1, Kind::Uide),
            ("P", 4, -1, Kind::Uide),
            ("C", 3, 0, Kind::Yl),
            ("C", 2, 0, Kind::Ylidene),
            ("C", 1, 0, Kind::Ylidyne),
            ("O", 1, 0, Kind::Yl),
            ("Cl", 2, 1, Kind::Ium),
        ] {
            assert_eq!(
                alone(element, hydrogens, charge),
                Some((expected, 1, hydrogens)),
                "{element}{hydrogens}"
            );
        }
        assert_eq!(alone("C", 2, -2), Some((Kind::Ide, 2, 2)));
    }

    /// Lo neutro y completo no es un centro, y lo que es ion y radical a la vez no se dice con uno solo.
    #[test]
    fn what_is_whole_or_double_is_not_one() {
        for (element, hydrogens, charge) in
            [("C", 4, 0), ("N", 3, 0), ("S", 6, 0), ("N", 3, 1), ("C", 5, 1), ("C", 2, 1)]
        {
            assert_eq!(alone(element, hydrogens, charge), None, "{element}{hydrogens} {charge}");
        }
    }
}
