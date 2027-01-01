//! Que un dibujo hecho aquí no deje la cuña donde no se lee.
//!
//! RDKit pone a veces la única cuña de un centro en medio de otros dos enlaces alineados, una «T».
//! Ahí la configuración depende de un convenio suyo: InChI se niega a leerla y nuestro motor
//! también. En vez de quitarla, se dice lo mismo desde uno de los otros dos enlaces, donde los
//! tres leen igual.

use std::collections::BTreeMap;

use chemuson_document::perception::{self, engine::stereo::NO_SENSE};
use chemuson_document::{AtomId, Bond, BondId, BondStereo, BondStyle, MolGraph};

use crate::redraw::set_wedge;

/// Hasta dónde RDKit da por rectos dos enlaces: el cuadrado del seno, un grado. Es el valor de su
/// `tShapeTol`, y tiene que ser el mismo para entender lo que él dibujó.
const STRAIGHT: f64 = 0.00031;

/// El seno de un grado: dos enlaces más juntos que eso se dibujan uno encima del otro.
const STACKED: f64 = 0.0175;

/// Los cambios de cuña que hacen falta en `graph`; ninguno si todas se leen.
pub(crate) fn readable(graph: &MolGraph) -> BTreeMap<BondId, Option<(AtomId, BondStereo)>> {
    let mut out = BTreeMap::new();
    if !graph.bonds().any(|bond| matches!(bond.stereo, BondStereo::Up | BondStereo::Down)) {
        return out;
    }
    let m = perception::structural(graph);
    let rings = graph.ring_bonds();
    let mut now = graph.clone();
    for (index, centre) in perception::layout(graph, &m).centres.iter().enumerate() {
        if !matches!(centre, Err(why) if *why == NO_SENSE) {
            continue;
        }
        let atom = m.atom_id(index);
        let bonds: Vec<Bond> = now.bonds_of(atom).cloned().collect();
        let marked = |bond: &&Bond| bond.a1_id == atom && bond.stereo != BondStereo::None;
        let (Some(from), 3) = (bonds.iter().find(marked), bonds.len()) else { continue };
        let far = |bond: &Bond| if bond.a1_id == atom { bond.a2_id } else { bond.a1_id };
        let toward = |bond: &Bond| {
            let (here, there) = (graph.atom(atom)?, graph.atom(far(bond))?);
            let (x, y) = (there.x - here.x, there.y - here.y);
            Some((x / x.hypot(y), y / x.hypot(y)))
        };
        let others: Vec<&Bond> = bonds.iter().filter(|bond| bond.id != from.id).collect();
        let (Some(mark), Some(one), Some(two)) = (toward(from), toward(others[0]), toward(others[1])) else {
            continue;
        };
        let cross = |a: (f64, f64), b: (f64, f64)| a.0 * b.1 - a.1 * b.0;
        // Uno encima del otro no son una «T»: RDKit tampoco sabe qué lado es cuál, y darle un sentido a esa
        // cuña sería inventarlo.
        if cross(one, two).abs() < STACKED && one.0 * two.0 + one.1 * two.1 > 0.0 {
            continue;
        }
        let onto = others
            .iter()
            .enumerate()
            .filter(|(_, bond)| {
                bond.style == BondStyle::Plain && bond.order == 1 && bond.stereo == BondStereo::None
            })
            .min_by_key(|(_, bond)| (rings.contains(&bond.id), now.bonds_of(far(bond)).count(), bond.id));
        let Some((place, onto)) = onto else { continue };
        // Lo que quería decir quien la puso: el sentido de girar por los otros dos, con la marca delante.
        // Rectos, RDKit los toma por doblados hacia la marca. Puesta en otro, el giro es el de los dos
        // que quedan: si los tres caen en media vuelta, en el de en medio la marca se invierte.
        let was = match cross(one, two) {
            turn if turn.powi(2) < STRAIGHT => -cross(two, mark).signum(),
            turn => turn.signum(),
        };
        let is = if place == 0 { cross(two, mark) } else { cross(mark, one) }.signum();
        let way = match (from.stereo, was == is) {
            (BondStereo::Up, true) | (BondStereo::Down, false) => BondStereo::Up,
            _ => BondStereo::Down,
        };
        for (bond, wedge) in [(from, None), (onto, Some((atom, way)))] {
            let mut bond = bond.clone();
            out.insert(bond.id, wedge);
            set_wedge(&mut bond, wedge);
            now.put_bond(bond);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use chemuson_document::Atom;

    /// Un centro con dos enlaces lisos a `bend` grados de la recta, doblados al lado contrario de
    /// la marca si es positivo.
    fn tee(bend: f64, way: BondStereo) -> MolGraph {
        let mut graph = MolGraph::new();
        let centre = graph.put_atom(Atom::new("C", 0.0, 0.0));
        for (element, angle) in [("F", bend / 2.0), ("Cl", 180.0 - bend / 2.0), ("Br", 270.0)] {
            let (sin, cos) = f64::to_radians(angle).sin_cos();
            let to = graph.put_atom(Atom::new(element, 40.0 * cos, -40.0 * sin));
            let mut bond = Bond::new(centre, to);
            if element == "Br" {
                set_wedge(&mut bond, Some((centre, way)));
            }
            graph.put_bond(bond);
        }
        graph
    }

    /// Las letras son las de RDKit para el mismo dibujo, medidas aparte. A 0,5° aplica su convenio;
    /// a 3°, la geometría.
    #[test]
    fn the_wedge_moves_and_says_what_rdkit_meant() {
        for (bend, way, letter) in [
            (3.0, BondStereo::Up, "R"),
            (0.5, BondStereo::Up, "S"),
            (0.0, BondStereo::Up, "S"),
            (0.0, BondStereo::Down, "R"),
            (-3.0, BondStereo::Up, "S"),
            (3.0, BondStereo::Down, "S"),
        ] {
            let mut graph = tee(bend, way);
            let letters = |graph: &MolGraph| -> Vec<&'static str> {
                let m = perception::structural(graph);
                perception::assign(graph, &m, 0).iter().filter_map(|one| one.letter()).collect()
            };
            assert!(letters(&graph).is_empty(), "a {bend}° no se lee");
            let changes = readable(&graph);
            assert_eq!(changes.len(), 2);
            for (id, wedge) in changes {
                let mut bond = graph.bond(id).unwrap().clone();
                set_wedge(&mut bond, wedge);
                graph.put_bond(bond);
            }
            assert_eq!(letters(&graph), [letter], "a {bend}°, {way:?}");
            assert!(readable(&graph).is_empty(), "ya no hace falta tocarla");
        }
        assert!(readable(&tee(20.0, BondStereo::Up)).is_empty(), "un centro corriente no se toca");
    }

    /// Con los otros dos uno encima del otro no hay giro que leer: ni se mueve ni se adivina.
    #[test]
    fn a_wedge_opposite_two_stacked_bonds_says_nothing() {
        let mut graph = MolGraph::new();
        let centre = graph.put_atom(Atom::new("C", 0.0, 0.0));
        for (element, x, y) in [("F", 40.0, 0.0), ("Cl", 120.0, 0.0), ("Br", 0.0, 40.0)] {
            let to = graph.put_atom(Atom::new(element, x, y));
            let mut bond = Bond::new(centre, to);
            if element == "Br" {
                set_wedge(&mut bond, Some((centre, BondStereo::Up)));
            }
            graph.put_bond(bond);
        }
        assert!(readable(&graph).is_empty());
    }

    /// Los tres enlaces en media vuelta, y dos casi encima uno del otro: la marca del de fuera dice lo
    /// contrario puesta en el de en medio. Así es como un alcaloide con puente cambiaba de configuración.
    #[test]
    fn three_bonds_on_one_side_keep_their_sense() {
        let star = |marked: usize, way: BondStereo| {
            let mut graph = MolGraph::new();
            let centre = graph.put_atom(Atom::new("C", 0.0, 0.0));
            for (at, (element, angle)) in [("F", 22.0), ("Cl", 140.0), ("Br", 143.0)].into_iter().enumerate()
            {
                let (sin, cos) = f64::to_radians(angle).sin_cos();
                let to = graph.put_atom(Atom::new(element, 40.0 * cos, -40.0 * sin));
                let mut bond = Bond::new(centre, to);
                if at == marked {
                    set_wedge(&mut bond, Some((centre, way)));
                }
                graph.put_bond(bond);
            }
            graph
        };
        let letters = |graph: &MolGraph| -> Vec<&'static str> {
            let m = perception::structural(graph);
            perception::assign(graph, &m, 0).iter().filter_map(|one| one.letter()).collect()
        };
        for (way, other) in [(BondStereo::Up, BondStereo::Down), (BondStereo::Down, BondStereo::Up)] {
            let mut graph = star(0, way);
            for (id, wedge) in readable(&graph) {
                let mut bond = graph.bond(id).unwrap().clone();
                set_wedge(&mut bond, wedge);
                graph.put_bond(bond);
            }
            // En el de fuera, igual; en el de en medio, al revés.
            assert_eq!(letters(&graph), letters(&star(2, way)));
            assert_eq!(letters(&graph), letters(&star(1, other)));
            assert_eq!(letters(&graph).len(), 1);
        }
    }
}
