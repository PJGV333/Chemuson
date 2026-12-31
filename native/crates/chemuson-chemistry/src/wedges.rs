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
        let others: Option<Vec<_>> = bonds.iter().filter(|bond| bond.id != from.id).map(toward).collect();
        let (Some(mark), Some(others)) = (toward(from), others) else { continue };
        let ((ax, ay), (bx, by)) = (others[0], others[1]);
        // Lo que quería decir quien la puso. Con los otros dos doblados hacia el lado contrario
        // es un centro corriente, y la misma marca vale en cualquiera de los tres. Rectos, o
        // doblados hacia la marca, los otros van hacia el lado contrario que ella.
        let bent_away =
            (ax * by - ay * bx).powi(2) >= STRAIGHT && (ax + bx) * mark.0 + (ay + by) * mark.1 < 0.0;
        let way = match (from.stereo, bent_away) {
            (BondStereo::Up, true) | (BondStereo::Down, false) => BondStereo::Up,
            _ => BondStereo::Down,
        };
        let onto = bonds
            .iter()
            .filter(|bond| {
                bond.style == BondStyle::Plain && bond.order == 1 && bond.stereo == BondStereo::None
            })
            .min_by_key(|bond| (rings.contains(&bond.id), now.bonds_of(far(bond)).count(), bond.id));
        let Some(onto) = onto else { continue };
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
}
