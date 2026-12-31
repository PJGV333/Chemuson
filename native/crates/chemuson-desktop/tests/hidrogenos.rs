//! Los hidrógenos que la entrada declara no se pierden por el camino.
//!
//! La fórmula de cada caso está escrita contando átomos en su nombre, no preguntándosela al
//! programa. Un óxido de fosfina primario perdía sus dos hidrógenos al leerse y la fórmula
//! salía mal sin ningún aviso.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{cml, formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{perception, Atom, Bond, MolGraph};

/// Qué es, SMILES, fórmula con carga e hidrógenos en el átomo que importa (el índice).
const CASES: &[(&str, &str, &str, usize, i32)] = &[
    ("metilfosfina", "CP", "CH5P", 1, 2),
    ("óxido de metilfosfina", "C[PH2]=O", "CH5OP", 1, 2),
    ("óxido de dimetilfosfina", "C[PH](C)=O", "C2H7OP", 1, 1),
    ("óxido de trimetilfosfina", "CP(C)(C)=O", "C3H9OP", 1, 0),
    ("sulfuro de dimetilfosfina", "C[PH](C)=S", "C2H7PS", 1, 1),
    ("ácido hipofosforoso", "O[PH2]=O", "H3O2P", 1, 2),
    ("hipofosfito", "[O-][PH2]=O", "H2O2P-", 1, 2),
    ("ácido fosforoso", "O[PH](=O)O", "H3O3P", 1, 1),
    ("su tautómero P(III)", "OP(O)O", "H3O3P", 1, 0),
    ("fosfonato de dimetilo", "CO[PH](=O)OC", "C2H7O3P", 2, 1),
    ("ácido fosfórico", "OP(=O)(O)O", "H3O4P", 1, 0),
    ("metilfosfonio", "C[PH3+]", "CH6P+", 1, 3),
    ("fosforano", "[PH5]", "H5P", 0, 5),
    ("dimetil-λ⁴-sulfano", "C[SH2]C", "C2H8S", 1, 2),
    ("sulfuro de dimetilo", "CSC", "C2H6S", 1, 0),
    ("λ⁴-sulfano", "[SH4]", "H4S", 0, 4),
    ("DMSO", "CS(C)=O", "C2H6OS", 1, 0),
    ("metanosulfonamida", "CS(N)(=O)=O", "CH5NO2S", 1, 0),
    ("sulfoximina", "CS(C)(=N)=O", "C2H7NOS", 1, 0),
    ("deuterado en el fósforo", "[2H]P(C)(C)=O", "C2H7OP", 1, 0),
    ("cloro atómico", "[Cl]", "Cl", 0, 0),
    ("catión cloro", "[Cl+]", "Cl+", 0, 0),
    ("cloruro de hidrógeno", "Cl", "HCl", 0, 0),
    ("sodio", "[Na]", "Na", 0, 0),
    ("metino", "[CH]", "CH", 0, 1),
    ("carbono atómico", "[C]", "C", 0, 0),
    ("borohidruro", "[BH4-]", "H4B-", 0, 4),
    ("ácido metilborónico", "CB(O)O", "CH5BO2", 1, 0),
    ("metilsilano", "C[SiH3]", "CH6Si", 1, 3),
    ("cisplatino", "[NH3][Pt]([NH3])(Cl)Cl", "H6Cl2N2Pt", 0, 3),
];

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

fn bench() -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-hidrogenos-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service = service();
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..3 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }

    fn graph(&self) -> MolGraph {
        self.h.app.tab().unwrap().editor.document.graph().clone()
    }
}

/// Lo que importa: la fórmula que da el análisis, los hidrógenos del documento uno a uno, el
/// SMILES canónico y si el documento se queja.
fn seen(service: &Service, graph: &MolGraph) -> (String, Vec<(String, i32)>, String, usize) {
    let value = formats::summary(service, graph, &Cancel::default()).expect("resumen");
    let mut atoms: Vec<_> =
        graph.atoms().map(|atom| (atom.element.clone(), graph.total_hydrogens(atom.id))).collect();
    atoms.sort();
    let smiles = value["smiles"].as_str().unwrap_or_default().to_owned();
    (value["formula"].as_str().unwrap_or_default().to_owned(), atoms, smiles, graph.valence_issues().len())
}

#[test]
fn the_declared_hydrogens_survive_every_road() {
    let mut b = bench();
    let service = service();
    let mut wrong = Vec::new();
    for (index, (name, smiles, formula, at, hydrogens)) in CASES.iter().enumerate() {
        b.run("file.new");
        b.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        b.settle();
        b.h.app.editor(|e| e.select(Default::default()));
        let graph = b.graph();
        let first = seen(&service, &graph);
        if first.0 != *formula || first.3 != 0 {
            wrong.push(format!("{name}: {first:?}, y es {formula}"));
        }
        let atom = graph.atoms().nth(*at).unwrap();
        if graph.total_hydrogens(atom.id) != *hydrogens {
            wrong.push(format!("{name}: {} hidrógenos en {}", graph.total_hydrogens(atom.id), atom.element));
        }
        // El motor de percepción cuenta los mismos.
        let m = perception::structural(&graph);
        let counted: i32 = m.atoms().iter().map(|a| a.hydrogens).sum();
        assert_eq!(counted, first.1.iter().map(|(_, n)| n).sum::<i32>(), "{name}: el motor");

        let mut roads = vec![
            ("MOL", formats::from_mol(&service, &formats::to_mol(&service, &graph).unwrap()).unwrap()),
            ("CML", cml::read(&service, &cml::write(&service, &graph)).unwrap().graph),
            ("SMILES", formats::from_smiles(&service, &first.2).unwrap()),
        ];
        b.h.key("Ctrl+A");
        b.h.key("Ctrl+C");
        b.run("file.new");
        b.h.key("Ctrl+V");
        b.settle();
        roads.push(("copiar y pegar", b.graph()));
        b.run("edit.undo");
        assert!(b.graph().is_empty(), "{name}: deshacer el pegado");
        b.run("edit.redo");
        roads.push(("deshacer y rehacer", b.graph()));
        let file = b.folder.join(format!("caso-{index}.cmsn"));
        b.h.app.tab_mut().unwrap().path = Some(file.clone());
        b.h.key("Ctrl+S");
        b.settle();
        b.h.key("Ctrl+W");
        b.settle();
        b.h.app.open_path(&file);
        b.settle();
        roads.push(("guardar y abrir", b.graph()));
        for (road, graph) in roads {
            let now = seen(&service, &graph);
            if now != first {
                wrong.push(format!("{name} por {road}:\n  {first:?}\n  {now:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Un CML de otro programa dice los hidrógenos con el atributo de la norma.
#[test]
fn a_foreign_cml_declares_them_with_the_standard_attribute() {
    let service = service();
    let graph = formats::from_smiles(&service, "C[PH2]=O").unwrap();
    let text = cml::write(&service, &graph);
    assert!(text.contains("hydrogenCount=\"2\""), "{text}");
    let plain = "<molecule xmlns=\"http://www.xml-cml.org/schema\"><atomArray>\
        <atom id=\"a1\" elementType=\"C\" x2=\"0\" y2=\"0\"/>\
        <atom id=\"a2\" elementType=\"P\" x2=\"1\" y2=\"0\" hydrogenCount=\"2\"/>\
        <atom id=\"a3\" elementType=\"O\" x2=\"2\" y2=\"0\"/></atomArray><bondArray>\
        <bond atomRefs2=\"a1 a2\" order=\"1\"/><bond atomRefs2=\"a2 a3\" order=\"2\"/></bondArray></molecule>";
    let read = cml::read(&service, plain).unwrap().graph;
    assert_eq!(seen(&service, &read).0, "CH5OP");
}

/// Nadie ha dicho nada: ni se le ponen hidrógenos por llevar `P=O`, ni se deja pasar.
#[test]
fn an_undeclared_drawing_is_asked_about_and_not_completed() {
    for element in ["P", "S"] {
        let mut graph = MolGraph::new();
        let center = graph.put_atom(Atom::new(element, 0.0, 0.0));
        for (index, (other, order)) in [("O", 2), ("C", 1), ("C", 1), ("C", 1)].into_iter().enumerate() {
            let wanted = if element == "P" { 3 } else { 4 };
            if index == wanted {
                break;
            }
            let angle = index as f64 * 2.1;
            let atom = graph.put_atom(Atom::new(other, 40.0 * angle.cos(), 40.0 * angle.sin()));
            graph.put_bond(Bond::new(center, atom).with_order(order));
        }
        assert_eq!(graph.total_hydrogens(center), 0, "{element}: nadie los declaró");
        assert_eq!(graph.valence_issues().len(), 1, "{element}: hay que preguntar");
    }
}

/// Lo que se fija en la ficha del átomo manda en el análisis: antes RDKit decidía por su cuenta.
#[test]
fn the_count_fixed_by_hand_reaches_the_analysis() {
    let service = service();
    let mut graph = formats::from_smiles(&service, "CP(C)=O").unwrap();
    let mut phosphorus = graph.atoms().find(|atom| atom.element == "P").unwrap().clone();
    (phosphorus.explicit_h, phosphorus.no_implicit) = (Some(1), true);
    graph.put_atom(phosphorus.clone());
    assert_eq!(seen(&service, &graph).0, "C2H7OP");
    let mut carbon = graph.atoms().find(|atom| atom.element == "C").unwrap().clone();
    (carbon.explicit_h, carbon.no_implicit) = (Some(2), true);
    graph.put_atom(carbon);
    assert_eq!(seen(&service, &graph).0, "C2H6OP", "un CH₂ fijado a mano es un radical, no un metilo");
}

/// Lo que un SMILES deja implícito también lo dice: el P de «CP(=O)C» lleva un hidrógeno.
#[test]
fn a_hydrogen_the_smiles_leaves_unsaid_is_declared_in_the_document() {
    let service = service();
    for (smiles, formula) in [
        ("CP(=O)C", "C2H7OP"),
        ("COP(=O)OC", "C2H7O3P"),
        ("CS(=O)=O", "CH4O2S"),
        ("CP(C)C", "C3H9P"),
        ("CP(=O)(C)C", "C3H9OP"),
        ("CS(=O)C", "C2H6OS"),
    ] {
        let graph = chemuson_chemistry::formats::from_smiles(&service, smiles).unwrap();
        let ids: Vec<_> = graph.atoms().map(|atom| atom.id).collect();
        let hydrogens: i32 = ids.iter().map(|id| graph.total_hydrogens(*id)).sum();
        let wanted: String =
            formula.split('H').nth(1).unwrap().chars().take_while(char::is_ascii_digit).collect();
        assert_eq!(hydrogens, wanted.parse::<i32>().unwrap(), "{smiles}");
        assert!(graph.valence_issues().is_empty(), "{smiles}");
    }
}
