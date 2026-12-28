//! La ventana de análisis elemental: de dónde sale la fórmula, lo que pesa,
//! lo que se encontró en el laboratorio y los solvatos que lo explicarían.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::elemental::Source;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn bench() -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-elemental-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 1600.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..6 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn draw(&mut self, smiles: &str) {
        self.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn open(&mut self) {
        self.h.app.run(chemuson_desktop::commands::find("analysis.elemental"));
        self.settle();
    }

    /// Escribe una fórmula a mano en la ventana.
    fn typed(&mut self, formula: &str) {
        self.h.app.elemental.source = Source::Typed;
        self.h.app.elemental.typed = formula.to_owned();
        self.settle();
    }

    fn says(&mut self, text: &str) -> bool {
        self.h.labels().iter().any(|label| label.contains(text))
    }
}

#[test]
fn the_window_shows_the_formula_of_what_is_drawn() {
    let mut b = bench();
    b.draw("OCC1OC(O)C(O)C(O)C1O");
    b.open();
    // La fórmula la da el motor químico, no la cuenta la ventana por su lado.
    assert!(b.says("C6H12O6"), "{:?}", b.h.labels());
    // Masa molar y masa monoisotópica, que no son el mismo número.
    assert!(b.says("180.16 g/mol"), "{:?}", b.h.labels());
    assert!(b.says("180.0634 Da"), "{:?}", b.h.labels());
}

#[test]
fn a_formula_written_by_hand_may_carry_solvates_and_brackets() {
    let mut b = bench();
    b.open();
    b.typed("CuSO4·5H2O");
    assert!(b.says("H10CuO9S"), "{:?}", b.h.labels());
    assert!(b.says("249.69 g/mol"), "{:?}", b.h.labels());
    // Las agrupaciones entre corchetes de un complejo de coordinación.
    b.typed("K4[Fe(CN)6]");
    assert!(b.says("C6FeK4N6"), "{:?}", b.h.labels());
    assert!(b.says("368.34 g/mol"), "{:?}", b.h.labels());
    // Y una fórmula imposible se dice, no se calla.
    b.typed("C6H6)");
    assert!(b.says("paréntesis"), "{:?}", b.h.labels());
}

#[test]
fn an_empty_field_is_not_a_zero() {
    let mut b = bench();
    b.open();
    b.typed("C6H6");
    // Sin nada escrito no hay diferencia que enseñar.
    assert!(!b.says("+0.00"), "{:?}", b.h.labels());
    assert!(b.says("Escribe los porcentajes"), "{:?}", b.h.labels());
    // Un cero sí es un dato: un 0,00 % de carbono es un disparate que se ve.
    b.h.app.elemental.found.insert("C".to_owned(), "0".to_owned());
    b.settle();
    assert!(b.says("-92.26"), "{:?}", b.h.labels());
    // Y un dato de verdad, con su diferencia.
    b.h.app.elemental.found.insert("C".to_owned(), "92.10".to_owned());
    b.settle();
    assert!(b.says("-0.16"), "{:?}", b.h.labels());
}

#[test]
fn the_tolerance_is_the_chemists_to_set() {
    let mut b = bench();
    b.open();
    b.typed("C10H12N2O");
    // Calculado: C 68,16 %. Con 67,80 la diferencia es de 0,36 puntos.
    b.h.app.elemental.found.insert("C".to_owned(), "67.80".to_owned());
    b.settle();
    assert!(b.says("Todo dentro de ±0.40"), "{:?}", b.h.labels());
    b.h.app.elemental.tolerance = 0.30;
    b.settle();
    assert!(b.says("C se sale por"), "{:?}", b.h.labels());
    // La diferencia se juzga con el número entero, no con lo que se enseña:
    // con la tolerancia justa en 0,36 todavía entra.
    b.h.app.elemental.tolerance = 0.36;
    b.settle();
    assert!(b.says("Todo dentro de ±0.36"), "{:?}", b.h.labels());
}

#[test]
fn the_search_proposes_a_hemihydrate_and_does_not_call_it_proof() {
    let mut b = bench();
    b.open();
    b.typed("C10H12N2O");
    // Lo que daría el análisis de C10H12N2O·0,5H2O.
    for (element, value) in [("C", "64.84"), ("H", "7.07"), ("N", "15.12")] {
        b.h.app.elemental.found.insert(element.to_owned(), value.to_owned());
    }
    // Sólo agua en la biblioteca de disolventes.
    for (name, _, on) in &mut b.h.app.elemental.solvents {
        *on = name == "H2O";
    }
    b.settle();
    assert!(b.h.press_button("Buscar candidatos"), "no hay botón de buscar");
    b.settle();
    assert!(b.says("C10H12N2O·0.5H2O"), "{:?}", b.h.labels());
    assert!(b.says("un análisis elemental no identifica un solvato"), "{:?}", b.h.labels());
}

#[test]
fn the_solvent_library_takes_what_the_chemist_adds() {
    let mut b = bench();
    b.open();
    b.typed("C10H12N2O");
    b.h.app.elemental.found.insert("C".to_owned(), "64.84".to_owned());
    b.h.app.elemental.adding = "C3H8O".to_owned();
    b.settle();
    assert!(b.h.press_button("Añadir"), "no hay botón de añadir");
    b.settle();
    assert!(b.h.app.elemental.solvents.iter().any(|(_, f, on)| f == "C3H8O" && *on));
    // Y una fórmula que no es fórmula no entra en la biblioteca.
    b.h.app.elemental.adding = "Xx9".to_owned();
    b.settle();
    assert!(b.h.press_button("Añadir"), "no hay botón de añadir");
    b.settle();
    assert_eq!(b.h.app.elemental.solvents.iter().filter(|(_, f, _)| f == "Xx9").count(), 0);
}

#[test]
fn what_is_copied_is_the_line_a_paper_carries() {
    let mut b = bench();
    b.open();
    b.typed("C10H12N2O");
    for (element, value) in [("C", "68.10"), ("H", "6.90"), ("N", "15.80")] {
        b.h.app.elemental.found.insert(element.to_owned(), value.to_owned());
    }
    b.settle();
    assert!(b.h.press_button("Copiar para un artículo"), "no hay botón de copiar");
    b.settle();
    let text = b.h.app.clip_text().expect("algo se copió");
    assert!(text.starts_with("Anal. Calcd for C10H12N2O:"), "{text}");
    assert!(text.contains("Found: C, 68.10; H, 6.90; N, 15.80."), "{text}");
}
