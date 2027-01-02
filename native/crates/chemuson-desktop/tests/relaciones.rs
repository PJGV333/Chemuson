//! Sal, hidrato, solvato, aducto, mezcla o piezas independientes: lo que se declara en la interfaz manda en el
//! nombre, la fórmula y las masas, y sin declararlo no se supone nada.

#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{formats, naming, worker, Cancel, Service};
use chemuson_desktop::analysis::Freshness;
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::relation::Kind;
use chemuson_document::{persistence, Document, Selection};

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

fn document(smiles: &str) -> Document {
    let graph = formats::from_smiles(&service(), smiles).expect("se lee");
    let mut document = Document::new();
    document.begin("Montar");
    let new: std::collections::BTreeMap<_, _> =
        graph.atoms().map(|atom| (atom.id, document.add_atom(atom.clone()))).collect();
    for bond in graph.bonds() {
        let (a1_id, a2_id) = (new[&bond.a1_id], new[&bond.a2_id]);
        document.add_bond(chemuson_document::Bond { a1_id, a2_id, ..bond.clone() });
    }
    document.commit();
    document
}

fn bench(smiles: &str) -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-relaciones-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service = service();
    app.add_tab(document(smiles), None, "Prueba".into());
    let mut b = Bench { h: Harness::new(app, 1366.0, 900.0, 1.0), folder };
    b.h.app.run(chemuson_desktop::commands::find("panel.analysis"));
    b.wait();
    b
}

impl Bench {
    fn wait(&mut self) {
        for _ in 0..6 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
        assert_eq!(self.h.app.analysis_freshness(), Freshness::Current);
    }

    fn name(&self) -> Option<String> {
        let report = self.h.app.analysis.name().expect("buscado").as_ref().expect("sin error");
        report.name.as_ref().map(|name| name.text.clone())
    }

    fn relate(&mut self, kind: Option<Kind>) {
        self.h.app.relate(kind);
        self.wait();
    }

    fn shows(&mut self, text: &str) -> bool {
        self.h.labels().iter().any(|label| label.contains(text))
    }

    fn formulas(&self) -> Vec<String> {
        self.h.app.analysis.substances().iter().map(|one| one.formula().expect("definida")).collect()
    }
}

/// Cafeína y dos aguas.
const CAFFEINE: &str = "Cn1c(=O)c2c(ncn2C)n(C)c1=O.O.O";

#[test]
fn two_neutral_molecules_are_nothing_together_until_declared() {
    let mut b = bench(CAFFEINE);
    assert_eq!(b.name(), None);
    assert_eq!(b.formulas(), ["C8H14N4O4"]);
    assert!(b.shows("Juntas son"));
    b.relate(Some(Kind::Hydrate));
    let name = b.name().expect("ya es una cosa");
    assert!(name.ends_with("—water (1/2)"), "{name}");
    assert_eq!(b.formulas(), ["C8H10N4O2·2H2O"]);
    assert!(b.shows("Copiar Fórmula: C8H10N4O2·2H2O"));
    assert!(b.shows("Copiar Masa molar (g/mol): 230.22"));
    b.h.key("Ctrl+Z");
    b.wait();
    assert_eq!(b.name(), None, "deshacer retira la declaración");
    b.h.key("Ctrl+Y");
    b.wait();
    assert_eq!(b.name(), Some(name));
}

#[test]
fn a_mixture_has_no_formula_nor_mass_of_its_own() {
    let mut b = bench("CCO.c1ccccc1");
    b.relate(Some(Kind::Mixture));
    assert_eq!(b.name(), None);
    assert_eq!(b.formulas(), ["C2H6O", "C6H6"]);
    assert!(b.shows("Copiar Nombre: ethanol") && b.shows("Copiar Nombre: benzene"));
    assert!(!b.shows("monoisotópica"), "no hay una masa del conjunto");
    // La ventana de análisis elemental tampoco la inventa.
    b.h.app.open_elemental();
    for _ in 0..3 {
        b.h.frame();
        b.h.app.wait_for_jobs();
    }
    assert!(matches!(&b.h.app.elemental.drawn, Some(Err(why)) if why.contains("partes separadas")));
}

#[test]
fn what_cannot_be_is_said_and_not_declared() {
    let mut b = bench("CCO.c1ccccc1");
    b.h.app.relate(Some(Kind::Hydrate));
    b.h.frame();
    assert!(b.h.app.tab().unwrap().editor.document.relations().is_empty());
    assert!(b.shows("Un hidrato necesita agua"));
}

#[test]
fn a_salt_drawn_neutral_keeps_its_protons_and_says_so() {
    let mut b = bench("CN.Cl");
    b.relate(Some(Kind::Salt));
    assert_eq!(b.name().as_deref(), Some("methanamine—hydrogen chloride (1/1)"));
    assert!(b.shows("sin mover protones"));
    let mut b = bench("C[NH3+].[Cl-].O");
    b.relate(Some(Kind::Hydrate));
    assert_eq!(b.name().as_deref(), Some("methanaminium chloride—water (1/1)"));
    assert_eq!(b.formulas(), ["CH6ClN·H2O"]);
}

#[test]
fn a_selection_is_declared_and_read_apart_from_the_rest() {
    let mut b = bench("CCO.O.c1ccccc1");
    let pieces = b.h.app.tab().unwrap().editor.document.graph().components();
    let atoms = pieces.iter().filter(|one| one.len() < 6).flatten().copied().collect();
    b.h.app.editor(|editor| editor.select(Selection { atoms, ..Selection::default() }));
    b.relate(Some(Kind::Hydrate));
    assert_eq!(b.name().as_deref(), Some("ethanol—water (1/1)"));
    b.h.app.editor(|editor| editor.select(Selection::default()));
    b.wait();
    assert_eq!(b.formulas(), ["C2H6O·H2O", "C6H6"]);
    assert!(b.shows("PARTE 1 · HIDRATO"));
    // Con el archivo de vuelta, lo mismo.
    let text = persistence::to_string(&b.h.app.tab().unwrap().editor.document);
    let opened = persistence::from_slice(text.as_bytes()).unwrap();
    let (groups, stale) =
        naming::describe_related(&service(), opened.graph(), opened.relations(), &Cancel::new()).unwrap();
    let names: Vec<_> = groups.iter().map(|one| one.report.name.as_ref().unwrap().text.as_str()).collect();
    assert_eq!((names, stale), (vec!["ethanol—water (1/1)", "benzene"], 0));
}

#[test]
fn a_declaration_out_of_date_is_told_and_can_be_dropped() {
    let mut b = bench("CCO.O");
    b.relate(Some(Kind::Hydrate));
    let water = {
        let graph = b.h.app.tab().unwrap().editor.document.graph();
        *graph.components().iter().find(|one| one.len() == 1).unwrap().first().unwrap()
    };
    b.h.app.change(|document, _| {
        document.edit_atom(water, |atom| atom.element = "S".into());
    });
    b.wait();
    assert_eq!(b.name(), None);
    assert!(b.shows("ya no describe el dibujo"));
    assert!(b.h.press_button("Retirarla"));
    b.wait();
    assert!(b.h.app.tab().unwrap().editor.document.relations().is_empty());
}

#[test]
fn a_complex_says_its_ligands_and_only_the_state_it_can_know() {
    let mut b = bench("N1CCN->[Pt]<-1(Cl)Cl");
    assert_eq!(b.name().as_deref(), Some("dichlorido(ethane-1,2-diamine)platinum(II)"));
    assert!(b.shows("Pt: ligandos, 2 monodentados, 1 bidentado"));
    assert!(b.shows("Copiar Pt: oxidación: II"));
    let mut b = bench("O=[N][Fe](=C=O)(=C=O)=C=O");
    // El nombre no supone ningún estado: con la carga neta basta (IR-10.2.1.4).
    assert_eq!(b.name().as_deref(), Some("tricarbonylnitrosyliron"));
    assert!(b.shows("No se determina: un ligando admite más de una carga formal"));
    assert!(!bench("CCO").shows("COORDINACIÓN"));
}
