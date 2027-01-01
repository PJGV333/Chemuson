//! Los ejes y los cumulenos leídos del dibujo: la cuña de una punta dice el giro.
use chemuson_document::perception::{self, Side, Status, Turn};
use chemuson_document::{Atom, Bond, BondStereo, BondStyle, MolGraph};

/// Una cadena recta de `n` carbonos con un cloro arriba y un metilo abajo a la izquierda. A la
/// derecha, un cloro arriba y un metilo abajo, con cuña (1), trazos (−1) o nada en cada uno.
fn drawn(n: usize, left: [i32; 2], right: [i32; 2]) -> MolGraph {
    let mut graph = MolGraph::new();
    let line: Vec<_> = (0..n).map(|i| graph.put_atom(Atom::new("C", 40.0 * i as f64, 0.0))).collect();
    for pair in line.windows(2) {
        graph.put_bond(Bond::new(pair[0], pair[1]).with_order(2));
    }
    // La `y` de la hoja crece hacia abajo.
    for (tip, x, wedges) in [(line[0], -20.0, left), (line[n - 1], 40.0 * (n - 1) as f64 + 20.0, right)] {
        for (element, y, wedge) in [("Cl", -35.0, wedges[0]), ("C", 35.0, wedges[1])] {
            let atom = graph.put_atom(Atom::new(element, x, y));
            let mut bond = Bond::new(tip, atom);
            (bond.style, bond.stereo) = match wedge {
                1 => (BondStyle::Wedge, BondStereo::Up),
                -1 => (BondStyle::Hashed, BondStereo::Down),
                _ => (BondStyle::Plain, BondStereo::None),
            };
            graph.put_bond(bond);
        }
    }
    graph
}

fn turn(graph: &MolGraph) -> Result<Turn, &'static str> {
    let m = perception::structural(graph);
    let found = perception::assign(graph, &m, 0);
    let axis = found.iter().find(|one| one.site.chain.is_some()).expect("un eje");
    axis.turn.ok_or_else(|| axis.why.expect("un motivo"))
}

/// A mano: el cloro de la izquierda, arriba; el de la derecha, hacia quien mira. Desde la
/// izquierda y con la cadena alejándose, «arriba en la hoja» queda a la izquierda y «hacia quien
/// mira», arriba: de la izquierda a arriba se va como las agujas del reloj, y eso es P.
#[test]
fn the_wedge_on_one_tip_gives_the_turn() {
    assert_eq!(turn(&drawn(3, [0, 0], [1, 0])), Ok(Turn::P));
    assert_eq!(turn(&drawn(3, [0, 0], [1, -1])), Ok(Turn::P));
    assert_eq!(turn(&drawn(3, [0, 0], [0, -1])), Ok(Turn::P), "el otro hacia atrás es lo mismo");
    assert_eq!(turn(&drawn(3, [0, 0], [-1, 0])), Ok(Turn::M));
    // Con las cuñas en la izquierda se mira desde la otra punta y el giro no cambia.
    assert_eq!(turn(&drawn(3, [1, 0], [0, 0])), Ok(Turn::M));
    assert_eq!(turn(&drawn(3, [-1, 0], [0, 0])), Ok(Turn::P));
    assert_eq!(turn(&drawn(5, [0, 0], [1, 0])), Ok(Turn::P), "con cuatro dobles enlaces, igual");
}

#[test]
fn what_the_drawing_does_not_say_is_not_said() {
    let why = |graph: &MolGraph| turn(graph).expect_err("no hay giro");
    assert!(why(&drawn(3, [0, 0], [0, 0])).contains("falta una cuña"));
    assert!(why(&drawn(3, [0, 0], [1, 1])).contains("falta una cuña"), "los dos hacia el mismo lado");
    assert!(why(&drawn(3, [1, 0], [1, 0])).contains("se contradicen"));
    // Una punta con un ligando encima.
    let mut graph = drawn(3, [0, 0], [1, 0]);
    let (tip, chlorine) = (graph.atom(1).unwrap().clone(), graph.atom(4).unwrap().clone());
    graph.put_atom(Atom { x: tip.x, y: tip.y, ..chlorine });
    assert!(turn(&graph).is_err());
}

#[test]
fn an_odd_chain_is_read_in_the_plane() {
    let side = |graph: &MolGraph| {
        let m = perception::structural(graph);
        let found = perception::assign(graph, &m, 0);
        let one = found.iter().find(|one| one.site.chain.is_some()).expect("un cumuleno").clone();
        assert!(one.turn.is_none());
        (one.side, one.status)
    };
    let mut graph = drawn(4, [0, 0], [0, 0]);
    assert_eq!(side(&graph), (Some(Side::Z), Status::Determined));
    // Se cambian de sitio los dos de la derecha.
    let ids: Vec<_> = graph.atoms().map(|atom| atom.id).collect();
    for id in &ids[6..8] {
        let atom = graph.atom(*id).unwrap().clone();
        graph.put_atom(Atom { y: -atom.y, ..atom });
    }
    assert_eq!(side(&graph), (Some(Side::E), Status::Determined));
}

/// Girar la hoja no cambia el giro del eje; reflejarla sin tocar las cuñas, sí.
#[test]
fn turning_the_sheet_keeps_the_axis_and_a_mirror_inverts_it() {
    let source = drawn(3, [0, 0], [1, 0]);
    let moved = |change: &dyn Fn(f64, f64) -> (f64, f64)| {
        let mut graph = source.clone();
        let atoms: Vec<_> = graph.atoms().cloned().collect();
        for atom in atoms {
            let (x, y) = change(atom.x, atom.y);
            graph.put_atom(Atom { x, y, ..atom });
        }
        turn(&graph)
    };
    for step in 0..24 {
        let (sin, cos) = (f64::from(step) * 0.2618).sin_cos();
        assert_eq!(moved(&|x, y| (x * cos - y * sin + 7.0, x * sin + y * cos)), Ok(Turn::P), "{step}");
    }
    assert_eq!(moved(&|x, y| (-x, y)), Ok(Turn::M));
    assert_eq!(moved(&|x, y| (x, -y)), Ok(Turn::M));
}
