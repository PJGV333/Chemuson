//! Lo que se le hace a un dibujo sin cambiar la molécula —girarlo, escalarlo, guardarlo,
//! copiarlo, deshacer— no cambia lo que se percibe. Reflejarlo sí, y como debe: R por S,
//! y Z y E igual. Y percibir no toca el documento.
use chemuson_document::document::{Document, Selection};
use chemuson_document::fragment::Fragment;
use chemuson_document::perception::{self, engine, Decision, Hand, Side};
use chemuson_document::{persistence, Atom, Bond, BondStereo, BondStyle, MolGraph};

type Line = (usize, usize, i32, i32);

/// Un documento con `(elemento, x, y)` y `(de, a, orden, cuña)`: cuña 1 llena, −1 de trazos.
fn document(atoms: &[(&str, f64, f64)], bonds: &[Line]) -> Document {
    let mut out = Document::new();
    out.begin("Dibujar");
    let ids: Vec<_> = atoms.iter().map(|(e, x, y)| out.add_atom(Atom::new(*e, *x, *y))).collect();
    for (a, b, order, wedge) in bonds {
        let mut bond = Bond::new(ids[*a], ids[*b]).with_order(*order);
        match wedge {
            1 => (bond.style, bond.stereo) = (BondStyle::Wedge, BondStereo::Up),
            -1 => (bond.style, bond.stereo) = (BondStyle::Hashed, BondStereo::Down),
            _ => {}
        }
        bond.ez_from_drawing = *order == 2;
        out.add_bond(bond);
    }
    out.commit();
    out
}

/// CHFClBr con la cuña dada en el flúor.
fn halide(wedge: i32) -> Document {
    document(
        &[("C", 0.0, 0.0), ("Br", 0.0, -40.0), ("Cl", 34.6, 20.0), ("F", -34.6, 20.0)],
        &[(0, 1, 1, 0), (0, 2, 1, 0), (0, 3, 1, wedge)],
    )
}

/// 4-cloropent-2-eno: un doble enlace y un centro en la misma molécula.
fn alkene(wedge: i32, up: bool) -> Document {
    let y = if up { -34.6 } else { 34.6 };
    document(
        &[
            ("C", -20.0, y),
            ("C", 0.0, 0.0),
            ("C", 40.0, 0.0),
            ("C", 60.0, -34.6),
            ("Cl", 40.0, -69.2),
            ("C", 100.0, -34.6),
        ],
        &[(0, 1, 1, 0), (1, 2, 2, 0), (2, 3, 1, 0), (3, 4, 1, wedge), (3, 5, 1, 0)],
    )
}

/// Pentano-2,3,4-triol, el meso: el centro de en medio es pseudoasimétrico (regla 5).
fn triol(wedge: i32) -> Document {
    document(
        &[
            ("C", 0.0, 0.0),
            ("C", 34.6, -20.0),
            ("C", 69.2, 0.0),
            ("C", 103.8, -20.0),
            ("C", 138.4, 0.0),
            ("O", 34.6, -60.0),
            ("O", 69.2, 40.0),
            ("O", 103.8, -60.0),
        ],
        &[
            (0, 1, 1, 0),
            (1, 2, 1, 0),
            (2, 3, 1, 0),
            (3, 4, 1, 0),
            (1, 5, 1, wedge),
            (2, 6, 1, 1),
            (3, 7, 1, wedge),
        ],
    )
}

/// Hepta-2,5-dien-4-ol con un doble enlace Z y otro E: el centro depende de ellos (regla 3).
fn dienol() -> Document {
    document(
        &[
            ("C", 0.0, 0.0),
            ("O", 0.0, -40.0),
            ("C", -34.6, 20.0),
            ("C", -69.2, 0.0),
            ("C", -103.8, 20.0),
            ("C", 34.6, 20.0),
            ("C", 69.2, 0.0),
            ("C", 69.2, -40.0),
        ],
        &[(0, 1, 1, 1), (0, 2, 1, 0), (2, 3, 2, 0), (3, 4, 1, 0), (0, 5, 1, 0), (5, 6, 2, 0), (6, 7, 1, 0)],
    )
}

type Seen = (Vec<Hand>, Vec<Side>, usize, Vec<String>);

fn see(graph: &MolGraph) -> Seen {
    let m = perception::structural(graph);
    let is = |d: Decision<Hand>| if let Decision::Is(hand) = d { Some(hand) } else { None };
    let mut hands: Vec<Hand> = perception::hands(graph, &m).into_iter().filter_map(|(_, d)| is(d)).collect();
    hands.sort_by_key(|hand| hand.letter());
    let mut sides: Vec<Side> = perception::sides(graph, &m)
        .into_iter()
        .filter_map(|(_, d)| if let Decision::Is(side) = d { Some(side) } else { None })
        .collect();
    sides.sort_by_key(|side| side.letter());
    let aromatic = engine::chemistry::aromatic_parts(&m, m.rings()).atoms.len();
    let mut groups: Vec<String> =
        engine::groups::find(&m).iter().map(|group| group.kind.key().to_owned()).collect();
    groups.sort();
    (hands, sides, aromatic, groups)
}

fn moved(source: &Document, change: impl Fn(f64, f64) -> (f64, f64)) -> Document {
    let mut out = persistence::from_slice(persistence::to_string(source).as_bytes()).expect("se relee");
    out.begin("Mover");
    let places: Vec<_> = out.graph().atoms().map(|atom| (atom.id, atom.x, atom.y)).collect();
    for (id, x, y) in places {
        let (x, y) = change(x, y);
        out.move_atom(id, x, y);
    }
    out.commit();
    out
}

fn cases() -> Vec<(&'static str, Document)> {
    let marked = {
        let mut out = Document::new();
        out.begin("Anillo");
        let corner = |i: i32| f64::from(i) * std::f64::consts::FRAC_PI_3;
        let ids: Vec<_> = (0..6)
            .map(|i| out.add_atom(Atom::new("C", 40.0 * corner(i).cos(), 40.0 * corner(i).sin())))
            .collect();
        for i in 0..6 {
            let mut bond = Bond::new(ids[i], ids[(i + 1) % 6]);
            bond.is_aromatic = true;
            out.add_bond(bond);
        }
        out.commit();
        out
    };
    vec![
        ("CHFClBr con cuña", halide(1)),
        ("CHFClBr con trazos", halide(-1)),
        ("alqueno Z", alkene(1, true)),
        ("alqueno E", alkene(-1, false)),
        ("benceno marcado", marked),
        ("triol meso", triol(1)),
        ("triol meso, epímero", triol(-1)),
        ("dienol", dienol()),
        (
            "acético con el H del OH dibujado",
            document(
                &[
                    ("C", 0.0, 0.0),
                    ("C", 40.0, 0.0),
                    ("O", 60.0, -34.6),
                    ("O", 60.0, 34.6),
                    ("H", 100.0, 34.6),
                ],
                &[(0, 1, 1, 0), (1, 2, 2, 0), (1, 3, 1, 0), (3, 4, 1, 0)],
            ),
        ),
    ]
}

#[test]
fn the_cases_are_what_they_say() {
    let seen: Vec<Seen> = cases().iter().map(|(_, d)| see(d.graph())).collect();
    assert_eq!((seen[0].0.len(), seen[1].0.len()), (1, 1));
    assert_ne!(seen[0].0, seen[1].0, "las dos cuñas son enantiómeros");
    assert_eq!((&seen[2].1[..], &seen[3].1[..]), (&[Side::Z][..], &[Side::E][..]));
    assert_eq!((seen[2].0.len(), seen[3].0.len()), (1, 1));
    assert_eq!(seen[4].2, 6);
    let hands = |index: usize| seen[index].0.iter().map(|hand| hand.letter()).collect::<Vec<_>>();
    assert!(matches!(hands(5)[..], ["R", "S", "r" | "s"]), "{:?}", hands(5));
    assert!(matches!(hands(6)[..], ["R", "S", "r" | "s"]), "{:?}", hands(6));
    assert_ne!(hands(5)[2], hands(6)[2], "cambiar los dos centros de fuera cambia el de en medio");
    assert_eq!(hands(7).len(), 1, "el del dienol se decide por sus dos dobles enlaces");
    assert_eq!(seen[8].3, ["carboxylic-acid"]);
}

#[test]
fn moving_saving_copying_and_undoing_change_nothing() {
    for (name, source) in cases() {
        let want = see(source.graph());
        for turn in 0..24 {
            let angle = f64::from(turn) * 0.2618 + 0.01;
            for scale in [0.05, 1.0, 30.0] {
                let other = moved(&source, |x, y| {
                    let (c, s) = (angle.cos() * scale, angle.sin() * scale);
                    (c * x - s * y + 1234.5, s * x + c * y - 77.0)
                });
                assert_eq!(see(other.graph()), want, "{name}: giro {angle}, escala {scale}");
            }
        }
        // Copiar y pegar en otro documento, y otra vez en el mismo: el doble de todo.
        let copy = Fragment::capture(&source, &Selection::all(&source)).expect("hay qué copiar");
        let copy = Fragment::from_json(copy.to_json().as_bytes()).expect("se relee");
        let mut target = Document::new();
        copy.insert_into(&mut target, 500.0, 300.0);
        assert_eq!(see(target.graph()), want, "{name}: pegado");
        copy.insert_into(&mut target, 900.0, 300.0);
        assert_eq!(see(target.graph()).0.len(), 2 * want.0.len(), "{name}: pegado dos veces");
        // Borrar un enlace, deshacer, rehacer y deshacer.
        let mut edited =
            persistence::from_slice(persistence::to_string(&source).as_bytes()).expect("se relee");
        let victim = edited.graph().bonds().nth(1).expect("hay dos").id;
        edited.begin("Borrar");
        edited.remove_bond(victim);
        edited.commit();
        let broken = see(edited.graph());
        assert_ne!(broken, want, "{name}: sin ese enlace es otra molécula");
        edited.undo();
        assert_eq!(see(edited.graph()), want, "{name}: deshecho");
        edited.redo();
        assert_eq!(see(edited.graph()), broken, "{name}: rehecho");
    }
}

/// Un espejo cambia R por S y deja Z y E. Con las cuñas cambiadas a la vez, vuelve.
#[test]
fn a_mirror_swaps_the_hands_and_keeps_the_sides() {
    let swap = |hands: &[Hand]| -> Vec<Hand> {
        let mut out: Vec<Hand> = hands
            .iter()
            .map(|hand| match hand {
                Hand::R => Hand::S,
                Hand::S => Hand::R,
                small => *small,
            })
            .collect();
        out.sort_by_key(|hand| hand.letter());
        out
    };
    for (name, source) in cases() {
        let want = see(source.graph());
        let mut mirror = moved(&source, |x, y| (-x, y));
        let got = see(mirror.graph());
        assert_eq!(got.0, swap(&want.0), "{name}");
        assert_eq!((&got.1, got.2, &got.3), (&want.1, want.2, &want.3), "{name}");
        mirror.begin("Cuñas");
        let ids: Vec<_> = mirror.graph().bonds().map(|bond| bond.id).collect();
        for id in ids {
            mirror.edit_bond(id, |bond| {
                (bond.style, bond.stereo) = match bond.stereo {
                    BondStereo::Up => (BondStyle::Hashed, BondStereo::Down),
                    BondStereo::Down => (BondStyle::Wedge, BondStereo::Up),
                    _ => return,
                }
            });
        }
        mirror.commit();
        assert_eq!(see(mirror.graph()), want, "{name}: espejo y cuñas cambiadas");
    }
}

/// ST-02 desde el documento: un átomo encima del centro no sale hacia ningún lado, a
/// ninguna escala, aunque su enlace lleve cuña.
#[test]
fn an_atom_on_top_of_the_centre_leaves_it_undecided() {
    for scale in [0.01, 1.0, 100.0] {
        for (which, wedge) in [(1, 0), (2, 0), (3, 1), (3, -1)] {
            let mut source =
                moved(&halide(if wedge == 0 { 1 } else { wedge }), |x, y| (x * scale, y * scale));
            let id = source.graph().atoms().nth(which).expect("está").id;
            source.begin("Encima");
            source.move_atom(id, 0.0, 0.0);
            source.commit();
            let m = perception::structural(source.graph());
            let hands = perception::hands(source.graph(), &m);
            assert!(matches!(hands[..], [(_, Decision::No(_))]), "{which} {wedge} {scale}: {hands:?}");
        }
    }
}

#[test]
fn looking_does_not_touch_the_document() {
    for (name, source) in cases() {
        let before = persistence::to_string(&source);
        let _ = see(source.graph());
        let m = perception::structural(source.graph());
        let _ = (engine::symmetry::orbits(&m), engine::priorities::principal_structure(&m));
        assert_eq!(persistence::to_string(&source), before, "{name}");
    }
}
