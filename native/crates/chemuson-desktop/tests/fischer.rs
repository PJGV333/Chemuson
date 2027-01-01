//! Una proyección de Fischer sin sus hidrógenos no se adivina: se declara, y entonces dice lo mismo
//! que dicen los libros. Las letras de cada molécula son las de su nombre.
#![cfg(feature = "rdkit")]

use std::collections::{BTreeMap, BTreeSet};

use chemuson_chemistry::{cml, formats, redraw, worker, Service};
use chemuson_document::fischer::{self, unread};
use chemuson_document::{perception, Atom, AtomId, Bond, Document, Fragment, MolGraph, Selection};
use chemuson_editor::projections::read_as_fischer;

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Las letras de los centros, de arriba abajo.
fn letters(graph: &MolGraph) -> String {
    let m = perception::structural(graph);
    let found: BTreeMap<AtomId, &str> = perception::assign(graph, &m, 0)
        .iter()
        .filter_map(|one| Some((m.atom_id(one.site.atom), one.letter()?)))
        .collect();
    found.into_values().collect()
}

fn sorted(text: &str) -> String {
    let mut letters: Vec<char> = text.chars().collect();
    letters.sort_unstable();
    letters.into_iter().collect()
}

/// Lo que cuelga en un sitio: nada, un átomo, o un carbono con lo suyo.
fn group(d: &mut Document, name: &str, at: (f64, f64), up: f64) -> AtomId {
    let mut atom = |symbol: &str, x: f64, y: f64| d.add_atom(Atom::new(symbol, x, y));
    let (x, y) = at;
    let (first, more): (AtomId, Vec<(AtomId, i32)>) = match name {
        "CHO" => (atom("C", x, y), vec![(atom("O", x + 34.0, y + up * 20.0), 2)]),
        "COOH" => (
            atom("C", x, y),
            vec![(atom("O", x + 34.0, y + up * 20.0), 2), (atom("O", x - 34.0, y + up * 20.0), 1)],
        ),
        "CH2OH" => (atom("C", x, y), vec![(atom("O", x + 34.0, y + up * 20.0), 1)]),
        "CH2SH" => (atom("C", x, y), vec![(atom("S", x + 34.0, y + up * 20.0), 1)]),
        "CH3" => (atom("C", x, y), vec![]),
        symbol => (atom(symbol, x, y), vec![]),
    };
    for (other, order) in more {
        let mut bond = Bond::new(first, other).with_order(order);
        bond.ez_from_drawing = order == 2;
        d.add_bond(bond);
    }
    first
}

/// Una cadena vertical con lo que lleva cada centro a izquierda y derecha; `""` es que no se dibuja.
fn chain(top: &str, sides: &[(&str, &str)], bottom: &str) -> Document {
    let mut d = Document::new();
    let centres: Vec<AtomId> =
        (0..sides.len()).map(|i| d.add_atom(Atom::new("C", 200.0, 100.0 + 40.0 * i as f64))).collect();
    let mut last = group(&mut d, top, (200.0, 60.0), -1.0);
    for (index, centre) in centres.iter().enumerate() {
        d.add_bond(Bond::new(last, *centre));
        for (name, x) in [(sides[index].0, 160.0), (sides[index].1, 240.0)] {
            if !name.is_empty() {
                let arm = group(&mut d, name, (x, 100.0 + 40.0 * index as f64), 0.0);
                d.add_bond(Bond::new(*centre, arm));
            }
        }
        last = *centre;
    }
    let end = group(&mut d, bottom, (200.0, 100.0 + 40.0 * sides.len() as f64), 1.0);
    d.add_bond(Bond::new(last, end));
    d.clear_history();
    d
}

/// El OH a la derecha donde pone `r`, y a la izquierda donde `l`.
fn sugar(sides: &str, hydrogens: bool) -> Document {
    let h = if hydrogens { "H" } else { "" };
    let sides: Vec<_> = sides.chars().map(|side| if side == 'r' { (h, "O") } else { ("O", h) }).collect();
    chain("CHO", &sides, "CH2OH")
}

fn declare(d: &mut Document) {
    assert!(read_as_fischer(d, &BTreeSet::new()).unwrap().starts_with("Se lee"));
}

#[test]
fn a_declared_projection_says_what_the_books_say() {
    let service = service();
    let mut cases: Vec<(&str, Document, &str)> = Vec::new();
    for (name, sides, want) in [
        ("D-gliceraldehído", "r", "R"),
        ("L-gliceraldehído", "l", "S"),
        ("D-eritrosa", "rr", "RR"),
        ("D-treosa", "lr", "SR"),
        ("D-ribosa", "rrr", "RRR"),
        ("D-glucosa", "rlrr", "RSRR"),
        ("D-manosa", "llrr", "SSRR"),
        ("D-galactosa", "rllr", "RSSR"),
        ("L-glucosa", "lrll", "SRSS"),
    ] {
        cases.push((name, sugar(sides, false), want));
        cases.push((name, sugar(sides, true), want));
    }
    for hydrogen in ["", "H"] {
        cases.extend([
            ("ácido L-láctico", chain("COOH", &[("O", hydrogen)], "CH3"), "S"),
            ("ácido D-láctico", chain("COOH", &[(hydrogen, "O")], "CH3"), "R"),
            ("L-alanina", chain("COOH", &[("N", hydrogen)], "CH3"), "S"),
            ("L-serina", chain("COOH", &[("N", hydrogen)], "CH2OH"), "S"),
            ("L-cisteína", chain("COOH", &[("N", hydrogen)], "CH2SH"), "R"),
            ("ácido meso-tartárico", chain("COOH", &[(hydrogen, "O"), (hydrogen, "O")], "COOH"), "RS"),
            ("ácido L-tartárico", chain("COOH", &[(hydrogen, "O"), ("O", hydrogen)], "COOH"), "RR"),
        ]);
    }
    // F > O > CHO > CH₃: el último está abajo y lejos, y de izquierda a derecha y arriba se va al revés
    // que el reloj.
    cases.push(("un cuaternario declarado", chain("CHO", &[("F", "O")], "CH3"), "S"));
    for (name, mut d, want) in cases {
        let drawn = d.graph().atoms().any(|atom| atom.element == "H");
        // Con hidrógenos dibujados y dos centros o más ya se lee sola. Sin ellos, nada.
        if drawn && want.len() > 1 {
            assert_eq!(letters(d.graph()), want, "{name}: con hidrógenos");
        } else {
            assert_eq!(letters(d.graph()), "", "{name}: nadie lo ha dicho");
            assert!(!formats::to_smiles(&service, d.graph()).unwrap().contains('@'), "{name}");
            assert_eq!(unread(d.graph(), None).len(), want.len(), "{name}: se ofrece");
            declare(&mut d);
            assert_eq!(letters(d.graph()), want, "{name}: declarada");
        }
        // Y el motor de producción y los demás formatos dicen lo mismo que el CPE.
        let graph = d.graph();
        let smiles = formats::to_smiles(&service, graph).unwrap();
        let mol = formats::to_mol(&service, graph).unwrap();
        for (route, read) in [
            ("SMILES", formats::from_smiles(&service, &smiles).unwrap()),
            ("MOL", formats::from_mol(&service, &mol).unwrap()),
            ("CML", cml::read(&service, &cml::write(&service, graph)).unwrap().graph),
        ] {
            assert_eq!(sorted(&letters(&read)), sorted(want), "{name}: {route} {smiles}");
            if !drawn {
                assert_eq!(formats::to_smiles(&service, &read).unwrap(), smiles, "{name}: {route}");
            }
        }
        let molecule: BTreeSet<AtomId> = graph.atoms().map(|atom| atom.id).collect();
        assert!(redraw::is_projection(graph, &molecule), "{name}: Clean 2D la destruiría");
    }
}

#[test]
fn turning_the_figure_is_not_reading_it_again() {
    let turned = |d: &Document, place: fn(f64, f64) -> (f64, f64)| {
        let mut out = d.graph().clone();
        for atom in d.graph().atoms() {
            let (x, y) = place(atom.x, atom.y);
            out.put_atom(Atom { x, y, ..atom.clone() });
        }
        out
    };
    let mut d = sugar("rlrr", false);
    declare(&mut d);
    // Como objeto: la cadena es la que es, esté como esté la hoja.
    for (name, place) in [
        ("90°", (|x, y| (-y, x)) as fn(f64, f64) -> (f64, f64)),
        ("180°", |x, y| (-x, -y)),
        ("37°", |x, y| (0.8 * x - 0.6 * y, 0.6 * x + 0.8 * y)),
    ] {
        assert_eq!(letters(&turned(&d, place)), "RSRR", "{name}");
    }
    assert_eq!(letters(&turned(&d, |x, y| (-x, y))), "SRSS", "el espejo es el enantiómero");
    // Leer otra vez la hoja girada un cuarto de vuelta es otra cosa: ahora la cadena vertical son los
    // que eran brazos, y sale el enantiómero. Es la razón de que un cuarto de vuelta esté prohibido
    // en el papel, y de que aquí la declaración viaje con los enlaces.
    let mut d = chain("CHO", &[("H", "O")], "CH2OH");
    declare(&mut d);
    assert_eq!(letters(d.graph()), "R");
    let mut quarter = Document::new();
    for atom in turned(&d, |x, y| (-y, x)).atoms() {
        quarter.add_atom(Atom { id: 0, ..atom.clone() });
    }
    for bond in d.graph().bonds() {
        quarter.add_bond(Bond { projection: None, ..bond.clone() });
    }
    declare(&mut quarter);
    assert_eq!(letters(quarter.graph()), "S");
}

#[test]
fn a_straight_drawing_is_not_a_projection() {
    let service = service();
    for d in [
        // Dos cuaternarios vecinos, una cadena recta con sustituyentes en ángulo recto, y las dos.
        chain("CH3", &[("F", "O"), ("F", "Cl")], "CH3"),
        chain("CH3", &[("", "O"), ("O", "")], "CH2OH"),
        chain("CH3", &[("", "O"), ("F", "Cl"), ("Br", "")], "CH2OH"),
    ] {
        assert_eq!(letters(d.graph()), "");
        assert!(!formats::to_smiles(&service, d.graph()).unwrap().contains('@'));
        assert!(!unread(d.graph(), None).is_empty(), "pero se ofrece");
    }
    // Donde no hay configuración que declarar, ni se ofrece.
    assert!(unread(chain("CH3", &[("F", "F")], "CH2OH").graph(), None).is_empty());
    assert!(unread(chain("CH3", &[("O", "")], "CH3").graph(), None).is_empty());
}

#[test]
fn the_declaration_goes_with_the_drawing() {
    let mut d = sugar("rlrr", false);
    declare(&mut d);
    d.undo().unwrap();
    assert_eq!(letters(d.graph()), "");
    d.redo().unwrap();
    assert_eq!(letters(d.graph()), "RSRR");
    // Guardar y volver a abrir.
    let file = std::env::temp_dir().join(format!("chemuson-fischer-{}.cmsn", std::process::id()));
    chemuson_document::save_file(&file, &d).unwrap();
    let again = chemuson_document::load_file(&file);
    std::fs::remove_file(&file).unwrap();
    assert_eq!(letters(again.unwrap().graph()), "RSRR");
    // Copiar entera; y media: el centro que se queda sin un enlace de la cadena deja de leerse.
    let atoms: BTreeSet<AtomId> = d.graph().atoms().map(|atom| atom.id).collect();
    let copy = |atoms: &BTreeSet<AtomId>| {
        let mut chosen = Selection { atoms: atoms.clone(), ..Selection::default() };
        chosen.close_bonds(d.graph());
        Fragment::capture(&d, &chosen).unwrap().document().graph().clone()
    };
    assert_eq!(letters(&copy(&atoms)), "RSRR");
    let half: BTreeSet<AtomId> =
        d.graph().atoms().filter(|atom| atom.y < 150.0).map(|atom| atom.id).collect();
    assert_eq!(fischer::centres(&copy(&half)).len(), 1);
    // La orden, otra vez, la quita.
    assert!(read_as_fischer(&mut d, &BTreeSet::new()).unwrap().starts_with("Ya no"));
    assert_eq!(letters(d.graph()), "");
    assert!(d.graph().bonds().all(|bond| bond.projection.is_none()));
}
