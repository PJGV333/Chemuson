//! Servicio químico de extremo a extremo, con su proceso auxiliar.
#![cfg(feature = "rdkit")]

use std::time::{Duration, Instant};

use chemuson_chemistry::stereo::{self, Change};
use chemuson_chemistry::{abbreviations, cml, formats, molfile, prepare, Cancel, Fault, Format, Service};
use chemuson_document::{Atom, Bond, BondStereo, BondStyle, MolGraph};
use serde_json::{json, Value};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-servicio").into(), Vec::new())
}

fn same(a: &Value, b: &Value) -> bool {
    match (a, b) {
        (Value::Number(a), Value::Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            (a - b).abs() <= 2e-3 * a.abs().max(1.0)
        }
        (Value::Array(a), Value::Array(b)) => a.len() == b.len() && a.iter().zip(b).all(|(a, b)| same(a, b)),
        (Value::Object(a), Value::Object(b)) => {
            a.iter().all(|(key, value)| b.get(key).is_some_and(|other| same(value, other)))
        }
        _ => a == b,
    }
}

/// Respuestas comprobadas una a una con el servicio de la versión en Python.
#[test]
fn answers_match_the_reference() {
    let service = service();
    let mut wrong = Vec::new();
    for line in include_str!("data/referencia.jsonl").lines() {
        let case: Value = serde_json::from_str(line).unwrap();
        let answer = match service.request(&case["request"], Duration::from_secs(20)) {
            Ok(answer) => answer,
            Err(Fault::Refused(error, detail)) => {
                let mut value = json!({"ok": false, "error": error});
                if !detail.is_empty() {
                    value["detail"] = detail.into();
                }
                value
            }
            Err(fault) => panic!("{fault}"),
        };
        if !same(&case["answer"], &answer) {
            wrong.push(format!("{}\n  {}\n  {answer}", case["request"], case["answer"]));
        }
    }
    assert!(wrong.is_empty(), "{} respuestas distintas:\n{}", wrong.len(), wrong.join("\n"));
}

/// Peptoide grande: su modelo 3D tarda mucho más que las esperas de la prueba.
fn slow_request(service: &Service) -> Value {
    let smiles = "CC(C)C[C@@H](C(=O)NCC(=O)N[C@@H](Cc1ccccc1)C(=O)O)NC(=O)".to_owned()
        + &"[C@H](CCCCN)NC(=O)[C@H](Cc1ccc(O)cc1)NC(=O)".repeat(6)
        + "C";
    let graph = formats::from_smiles(service, &smiles).unwrap();
    prepare::payload(&graph, "graph_conformer3d")
}

#[test]
fn cancelling_and_timeouts_stop_the_process_at_once() {
    let service = service();
    let request = slow_request(&service);
    let start = Instant::now();
    assert_eq!(service.request(&request, Duration::from_millis(60)), Err(Fault::Timeout));
    assert!(start.elapsed() < Duration::from_millis(400), "{:?}", start.elapsed());

    let cancel = Cancel::new();
    let (other, handle) = (cancel.clone(), service.clone());
    let start = Instant::now();
    let worker = std::thread::spawn(move || {
        handle.request_with(&request, Duration::from_secs(60), &other, |_| {}).map(|_| start.elapsed())
    });
    std::thread::sleep(Duration::from_millis(80));
    cancel.cancel();
    assert_eq!(worker.join().unwrap(), Err(Fault::Cancelled));
    assert!(start.elapsed() < Duration::from_millis(400), "{:?}", start.elapsed());
    // La siguiente petición funciona con otro proceso.
    assert_eq!(formats::to_smiles(&service, &formats::from_smiles(&service, "OCC").unwrap()).unwrap(), "CCO");
}

#[test]
fn a_missing_or_broken_service_is_reported() {
    let missing = Service::new("/no/existe".into(), Vec::new());
    assert!(matches!(missing.request(&json!({}), Duration::from_secs(1)), Err(Fault::Start(_))));
    #[cfg(unix)]
    {
        let broken = Service::new("/bin/true".into(), Vec::new());
        assert_eq!(broken.request(&json!({}), Duration::from_secs(2)), Err(Fault::Crashed));
    }
    let refused = service().request(&json!({"mode": "nada"}), Duration::from_secs(2));
    assert_eq!(refused, Err(Fault::Refused("unknown_mode".into(), String::new())));
}

fn graph(atoms: &[(&str, f64, f64)], bonds: &[(i64, i64, i32, BondStyle)]) -> MolGraph {
    let mut graph = MolGraph::new();
    for (element, x, y) in atoms {
        graph.put_atom(Atom::new(*element, *x, *y));
    }
    for (a, b, order, style) in bonds {
        let mut bond = Bond::new(*a, *b).with_order(*order);
        bond.style = *style;
        bond.stereo = match style {
            BondStyle::Wedge => BondStereo::Up,
            BondStyle::Hashed => BondStereo::Down,
            _ => BondStereo::None,
        };
        graph.put_bond(bond);
    }
    graph
}

/// Alanina con el N en cuña desde el centro.
fn alanine() -> MolGraph {
    let plain = BondStyle::Plain;
    graph(
        &[
            ("C", 0., 0.),
            ("N", 0., -40.),
            ("C", -34.6, 20.),
            ("C", 34.6, 20.),
            ("O", 34.6, 60.),
            ("O", 69., 0.),
        ],
        &[
            (1, 2, 1, BondStyle::Wedge),
            (1, 3, 1, plain),
            (1, 4, 1, plain),
            (4, 5, 2, plain),
            (4, 6, 1, plain),
        ],
    )
}

#[test]
fn drawing_rules_over_saved_labels() {
    let service = service();
    let mut graph = alanine();
    let drawn = stereo::derive(&service, &graph, &Cancel::new()).unwrap();
    let label = drawn.cip[&1].clone();
    let opposite = if label == "R" { "S" } else { "R" }.to_owned();
    let all = graph.component(1);
    let set = |graph: &mut MolGraph, cip: Option<String>| {
        let atom = Atom { stereo_cip: cip, ..graph.atom(1).unwrap().clone() };
        graph.put_atom(atom);
    };
    // Lo que nadie declaró no se rellena.
    assert!(stereo::changes(&graph, &drawn, &all, &Default::default()).is_empty());
    set(&mut graph, Some(opposite.clone()));
    let expected = vec![Change::Cip(1, Some(label.clone()))];
    assert_eq!(stereo::changes(&graph, &drawn, &all, &Default::default()), expected);
    assert_eq!(stereo::contradictions(&graph, &drawn)[0]["drawn"], json!(label));
    // Reflejar el dibujo cambia la configuración que muestra.
    let mirror = stereo::reflected(&graph, &all);
    assert_eq!(stereo::derive(&service, &mirror, &Cancel::new()).unwrap().cip[&1], opposite);
    // Sin cuña, el dibujo no puede contradecir; al quitarla, el R/S se va.
    let bond = Bond { style: BondStyle::Plain, stereo: BondStereo::None, ..graph.bond(1).unwrap().clone() };
    graph.put_bond(bond);
    let drawn = stereo::derive(&service, &graph, &Cancel::new()).unwrap();
    assert!(stereo::changes(&graph, &drawn, &all, &Default::default()).is_empty());
    assert_eq!(stereo::changes(&graph, &drawn, &all, &[1].into()), vec![Change::Cip(1, None)]);
}

#[test]
fn every_format_keeps_the_same_molecule() {
    let service = service();
    for smiles in [
        "C[C@H](N)C(=O)O",
        "C/C=C/C(=O)N1CCC[C@@H]1c1ccccc1",
        "CS(=O)c1ccccc1",
        "C[S@](=O)c1ccccc1",
        "C[P@](CC)c1ccccc1",
        "[2H]/C=C/C",
        "F/C=C\\F",
        "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O",
        "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
        "[13CH3]C([O-])=O",
        "[CH3]",
    ] {
        let graph = formats::from_smiles(&service, smiles).unwrap();
        let expected = formats::to_smiles(&service, &graph).unwrap();
        let mol = formats::export(&service, &graph, Format::Mol).unwrap();
        assert!(mol.losses.none(), "{smiles}: {:?}", mol.losses);
        let back = formats::from_mol(&service, &mol.text).unwrap();
        assert_eq!(formats::to_smiles(&service, &back).unwrap(), expected, "MOL de {smiles}");
        let exported = formats::export(&service, &graph, Format::Cml).unwrap();
        assert!(exported.losses.none(), "{smiles}: {:?}", exported.losses);
        let back = cml::read(&service, &exported.text).unwrap();
        assert_eq!((back.unread_stereo, back.legacy), (0, false));
        assert_eq!(formats::to_smiles(&service, &back.graph).unwrap(), expected, "CML de {smiles}");
    }
}

#[test]
fn abbreviations_count_as_their_atoms() {
    let service = service();
    // El metoxilo tiene prioridad sobre el etilo aunque se dibuje como etiqueta.
    let build = |label: &str| {
        graph(
            &[("C", 0., 0.), (label, 0., -40.), ("Et", -34.6, 20.), ("Ph", 34.6, 20.)],
            &[(1, 2, 1, BondStyle::Wedge), (1, 3, 1, BondStyle::Plain), (1, 4, 1, BondStyle::Plain)],
        )
    };
    let short = build("OMe");
    let smiles = formats::to_smiles(&service, &short).unwrap();
    assert_eq!(formats::from_smiles(&service, &smiles).unwrap().atoms().len(), 11);
    let drawn = stereo::derive(&service, &short, &Cancel::new()).unwrap();
    let written = formats::from_smiles(&service, &smiles).unwrap();
    let saved: Vec<_> = written.atoms().filter_map(|atom| atom.stereo_cip.clone()).collect();
    assert_eq!(saved, [drawn.cip[&1].clone()]);
    let mol = formats::export(&service, &short, Format::Mol).unwrap();
    assert!(mol.losses.none());
    let back = formats::from_mol(&service, &mol.text).unwrap();
    assert_eq!(formats::to_inchi(&service, &back).unwrap(), formats::to_inchi(&service, &short).unwrap());
    // Una etiqueta desconocida se conserva como alias.
    let odd = molfile::read(&formats::to_mol(&service, &build("Polímero")).unwrap()).unwrap();
    assert!(odd.atoms().any(|atom| atom.element == "Polímero"));
    assert!(abbreviations::labels().all(abbreviations::is_known));
}

#[test]
fn overlapping_atoms_join_only_when_it_is_certain() {
    let plain = BondStyle::Plain;
    // Un anillo dibujado como cadena cuyo final cae sobre el principio.
    let angle = |i: usize| ((i % 6) as f64 * std::f64::consts::FRAC_PI_3).sin_cos();
    let atoms: Vec<_> = (0..7).map(|i| ("C", 40. * angle(i).1, 40. * angle(i).0)).collect();
    let bonds: Vec<_> = (1..7).map(|i| (i, i + 1, 1, plain)).collect();
    assert_eq!(prepare::merge_overlapping(&graph(&atoms, &bonds)).atoms().len(), 6);
    // Dos copias superpuestas son dos moléculas.
    let twice: Vec<_> = [("C", 0., 0.), ("C", 40., 0.), ("C", 0., 1.), ("C", 40., 1.)].into();
    let two = graph(&twice, &[(1, 2, 1, plain), (3, 4, 1, plain)]);
    assert_eq!(prepare::merge_overlapping(&two).atoms().len(), 4);
}

#[test]
fn chemdraw_and_sdf_files() {
    let service = service();
    let cdxml = r#"<?xml version="1.0"?><CDXML BondLength="14.4"><page><fragment>
        <n id="1" p="100 100"/><n id="2" p="112 93"/><n id="3" p="124 100" Element="8" NumHydrogens="1"/>
        <b B="1" E="2"/><b B="2" E="3"/></fragment></page></CDXML>"#;
    let found = formats::from_chemdraw(&service, cdxml.as_bytes()).unwrap();
    assert_eq!(formats::to_smiles(&service, &found[0]).unwrap(), "CCO");
    let mol = formats::to_mol(&service, &found[0]).unwrap();
    let sdf = format!("{mol}> <nombre>\netanol\n\n$$$$\n{mol}$$$$\n");
    let blocks = molfile::split_sdf(&sdf);
    assert_eq!(blocks.len(), 2);
    for block in blocks {
        assert_eq!(
            formats::to_smiles(&service, &formats::from_mol(&service, &block).unwrap()).unwrap(),
            "CCO"
        );
    }
}

#[test]
fn damaged_files_are_refused() {
    let service = service();
    for text in ["", "hola", "\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n"] {
        assert!(formats::from_mol(&service, text).is_err());
    }
    for text in ["", "<cml", "<cml/>", "<!DOCTYPE a [<!ENTITY b 'c'>]><cml/>"] {
        assert!(cml::read(&service, text).is_err());
    }
    assert!(formats::from_smiles(&service, "C1CC").is_err());
    assert!(formats::from_chemdraw(&service, b"VjCD0100basura").is_err());
}

/// Fórmula de cada grupo unido a un metilo, comprobada a mano.
#[test]
fn abbreviations_mean_what_chemists_write() {
    let service = service();
    let cases = [
        ("CH2OH", "C2H6O"),
        ("nPr", "C4H10"),
        ("nBu", "C5H12"),
        ("iBu", "C5H12"),
        ("Cy", "C7H14"),
        ("CF3", "C2H3F3"),
        ("Bn", "C8H10"),
        ("Bz", "C8H8O"),
        ("CO2Me", "C3H6O2"),
        ("CO2Et", "C4H8O2"),
        ("CONH2", "C2H5NO"),
        ("OAc", "C3H6O2"),
        ("OBn", "C8H10O"),
        ("OPh", "C7H8O"),
        ("OtBu", "C5H12O"),
        ("NMe2", "C3H9N"),
        ("NHMe", "C2H7N"),
        ("NHAc", "C3H7NO"),
        ("NHBoc", "C6H13NO2"),
        ("N3", "CH3N3"),
        ("Ms", "C2H6O2S"),
        ("Tf", "C2H3F3O2S"),
        ("OMs", "C2H6O3S"),
        ("OTf", "C2H3F3O3S"),
        ("OTs", "C8H10O3S"),
        ("Cbz", "C9H10O2"),
        ("TMS", "C4H12Si"),
        ("OTMS", "C4H12OSi"),
        ("OTBS", "C7H18OSi"),
        ("TIPS", "C10H24Si"),
        ("MOM", "C3H8O"),
        ("PMB", "C9H12O"),
        ("Bpin", "C7H15BO2"),
        ("Boc", "C6H12O2"),
        ("Ts", "C8H10O2S"),
        ("TBS", "C7H18Si"),
        ("Ph", "C7H8"),
        ("NO2", "CH3NO2"),
        ("CN", "C2H3N"),
        ("SO3H", "CH4O3S"),
    ];
    for (label, formula) in cases {
        let mut graph = MolGraph::new();
        let a = graph.put_atom(Atom::new("C", 0.0, 0.0));
        let b = graph.put_atom(Atom::new(label, 40.0, 0.0));
        graph.put_bond(Bond::new(a, b));
        let value = formats::summary(&service, &graph, &Cancel::new()).unwrap();
        assert_eq!(value["formula"], formula, "{label}");
    }
}

/// El modelo 3D respeta la configuración, se ajusta donde se pide y se relaja.
#[test]
fn a_model_is_built_adjusted_and_relaxed() {
    use chemuson_chemistry::model3d::{generate, Field};
    let service = service();
    let cancel = Cancel::new();
    let mut graph = MolGraph::new();
    let places = [("C", 0.0, 0.0), ("C", 35.0, -20.0), ("C", 70.0, 0.0), ("O", 105.0, -20.0)];
    for (element, x, y) in places {
        let atom = Atom::new(element, x, y);
        graph.put_atom(atom);
    }
    for a in 1..4 {
        graph.put_bond(Bond::new(a, a + 1));
    }
    let mut model = generate(&service, &graph, Field::Mmff94, &cancel).unwrap();
    assert_eq!((model.atoms.len(), model.bonds.len()), (12, 11));
    assert!((model.measure(&[0, 1]).unwrap() - 1.52).abs() < 0.03);
    assert_eq!(model.xyz("propanol").lines().count(), 14);
    assert!(model.molfile("propanol").unwrap().contains(" 12 11  0"));
    let best = model.energy.unwrap();

    for (picked, target) in [(&[0, 1, 2, 3][..], -60.0), (&[1, 2, 3], 120.0), (&[2, 3], 1.6)] {
        model.adjust(picked, target).unwrap();
        assert!((model.measure(picked).unwrap() - target).abs() < 1e-6);
    }
    assert!((model.measure(&[0, 1, 2, 3]).unwrap() + 60.0).abs() < 1e-6);
    assert_eq!(model.energy, None);
    assert!(model.adjust(&[0, 3], 2.0).is_err());

    let mut frames = 0;
    let relaxed = model.relax(&service, &graph, Field::Mmff94, &cancel, |_| frames += 1).unwrap();
    assert!(frames > 1);
    assert!((relaxed.measure(&[2, 3]).unwrap() - 1.42).abs() < 0.03);
    // Sigue en el confórmero elegido, no salta al inicial.
    assert!((relaxed.measure(&[0, 1, 2, 3]).unwrap() + 62.0).abs() < 8.0);
    assert!((relaxed.energy.unwrap() - best).abs() < 5.0);

    // Aunque se fuerce un ángulo, relajar devuelve el mismo enantiómero o avisa.
    let mut drawn = MolGraph::new();
    for (element, x, y) in [("C", 0.0, 0.0), ("F", 0.0, -40.0), ("Cl", 35.0, 20.0), ("Br", -35.0, 20.0)] {
        drawn.put_atom(Atom::new(element, x, y));
    }
    for a in 2..5 {
        let mut bond = Bond::new(1, a);
        if a == 2 {
            (bond.style, bond.stereo) = (BondStyle::Wedge, BondStereo::Up);
        }
        drawn.put_bond(bond);
    }
    let start = generate(&service, &drawn, Field::Mmff94, &cancel).unwrap();
    let side = |model: &chemuson_chemistry::model3d::Model| model.measure(&[1, 2, 3, 4]).unwrap() > 0.0;
    for angle in [25.0, 60.0, 150.0, 179.0] {
        let mut forced = start.clone();
        forced.adjust(&[1, 0, 2], angle).unwrap();
        match forced.relax(&service, &drawn, Field::Mmff94, &cancel, |_| {}) {
            Ok(model) => assert_eq!(side(&model), side(&start), "{angle}"),
            Err(fault) => assert_eq!(fault.code(), "configuration_changed"),
        }
    }
}

/// Cada cálculo usa un hilo distinto: el proceso no puede morir con el primero.
#[test]
fn the_process_outlives_the_thread_that_asked_first() {
    let service = service();
    let ask = || {
        let own = service.clone();
        std::thread::spawn(move || {
            own.request(&json!({"mode": "diagnostics"}), Duration::from_secs(20)).unwrap();
        })
        .join()
        .unwrap();
        std::thread::sleep(Duration::from_millis(60));
        service.waiting()
    };
    let first = ask();
    assert_eq!(first.len(), 1);
    for _ in 0..3 {
        assert_eq!(ask(), first);
    }
}
