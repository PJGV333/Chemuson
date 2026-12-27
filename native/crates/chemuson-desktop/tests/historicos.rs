//! Documentos de la campaña estereoquímica, abiertos por la aplicación nativa.
//!
//! Son los mismos archivos que guardó y comprobó la versión en Python: aquí se
//! mira que la nativa los entienda igual, que no invente nada donde el archivo
//! calla, que avise de lo que no cuadra y que no toque el archivo al abrirlo.
#![cfg(feature = "rdkit")]

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::Document;
use serde_json::Value;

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
    let folder = std::env::temp_dir().join(format!("chemuson-historicos-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures")
}

/// Huella del archivo, para comprobar que abrirlo no lo reescribe.
fn fingerprint(path: &Path) -> (u64, Vec<u8>) {
    let bytes = std::fs::read(path).expect("leer el documento histórico");
    (bytes.len() as u64, bytes)
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..4 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn open(&mut self, name: &str) -> (u64, Vec<u8>) {
        let path = fixtures().join(name);
        let before = fingerprint(&path);
        self.h.app.open_path(&path);
        self.settle();
        let after = fingerprint(&path);
        assert_eq!(before, after, "{name}: abrirlo cambió el archivo");
        before
    }

    fn document(&self) -> &Document {
        &self.h.app.tab().unwrap().editor.document
    }

    fn contradictions(&self) -> &[Value] {
        &self.document().stereo().contradictions
    }

    fn inchi(&mut self) -> String {
        self.h.app.run(chemuson_desktop::commands::find("copy.inchi"));
        self.settle();
        self.h.app.clip_text().unwrap_or_default().trim().to_owned()
    }
}

#[test]
fn a_saved_descriptor_against_the_drawing_is_reported_and_the_file_is_left_alone() {
    let mut b = bench();
    b.open("cmsn_beta4_dichlorobutane.cmsn");
    let found = b.contradictions().to_vec();
    assert_eq!(found.len(), 2, "se esperaban dos centros en desacuerdo");
    for entry in &found {
        assert_eq!(entry["kind"], "cip");
        assert_eq!(entry["saved"], "S");
        assert_eq!(entry["drawn"], "R");
    }
}

#[test]
fn every_molecule_of_a_document_is_reviewed() {
    let mut b = bench();
    b.open("cmsn_beta4_two_molecules.cmsn");
    let cip: Vec<&Value> = b.contradictions().iter().filter(|entry| entry["kind"] == "cip").collect();
    assert_eq!(cip.len(), 3, "la segunda molécula también cuenta");
    let ids: Vec<i64> = cip.iter().filter_map(|entry| entry["id"].as_i64()).collect();
    for wanted in [4, 6, 12] {
        assert!(ids.contains(&wanted), "falta el centro {wanted}: {ids:?}");
    }
}

#[test]
fn a_hand_drawing_without_descriptors_is_left_in_silence() {
    let mut b = bench();
    b.open("cmsn_handdrawn_no_cip.cmsn");
    assert!(b.contradictions().is_empty(), "no hay nada que contradecir");
    // Tiene una cuña de una versión antigua: se pregunta de dónde viene, pero
    // no se deduce ningún descriptor mientras no se conteste.
    assert_eq!(b.document().stereo().pending_reviews.len(), 1, "debería preguntar por la convención");
    let labels: Vec<String> =
        b.document().graph().atoms().filter_map(|atom| atom.stereo_cip.clone()).collect();
    assert!(labels.is_empty(), "se inventaron descriptores: {labels:?}");
}

#[test]
fn old_wedges_ask_where_they_come_from_and_current_files_ask_nothing() {
    let mut b = bench();
    b.open("cml_chemuson_legacy_lactico.cml");
    assert_eq!(b.document().stereo().pending_reviews.len(), 1, "debería preguntar por la convención");

    b.open("cml_openbabel_lactico.cml");
    assert!(b.document().stereo().pending_reviews.is_empty(), "un archivo estándar no se pregunta");
    assert!(b.contradictions().is_empty(), "ni contradice nada");
}

#[test]
fn the_historical_documents_keep_their_identity_when_saved_again() {
    let mut b = bench();
    let names = [
        "cml_openbabel_lactico.cml",
        "cml_openbabel_fumarico.cml",
        "cml_openbabel_maleico.cml",
        "cml_openbabel_artemisinina.cml",
        "cmsn_beta4_fumarico_dibujado.cmsn",
        "cmsn_beta4_maleico_dibujado.cmsn",
        "cmsn_beta4_difluoroeteno_importado.cmsn",
        "cmsn_r3_base_handdrawn.cmsn",
        "cmsn_r3_base_mol.cmsn",
        "cmsn_r3_base_smiles.cmsn",
        "cmsn_r4s2_base_two_smiles.cmsn",
        "cmsn_r4s2_branch_pending_b.cmsn",
    ];
    for (index, name) in names.iter().enumerate() {
        b.open(name);
        let before = b.inchi();
        assert!(!before.is_empty(), "{name}: no se pudo identificar");

        let copy = b.folder.join(format!("copia-{index}.cmsn"));
        b.h.app.tab_mut().unwrap().path = Some(copy.clone());
        b.h.key("Ctrl+S");
        b.settle();
        b.h.key("Ctrl+W");
        b.settle();
        b.h.app.open_path(&copy);
        b.settle();
        assert_eq!(b.inchi(), before, "{name}: cambió al guardarlo y volver a abrirlo");

        // Y el mismo documento, visto por el camino de intercambio.
        let service = b.h.app.jobs.service.clone();
        let graph = b.document().graph().clone();
        let mol =
            formats::export(&service, &graph, chemuson_chemistry::Format::Mol).expect("escribir MOL").text;
        let again = formats::from_mol(&service, &mol).expect("leer MOL");
        let (inchi, _) = formats::to_inchi(&service, &again).expect("InChI");
        assert_eq!(inchi, before, "{name}: cambió al pasar por MOL");
    }
}

/// Lo que un archivo deja sin decir sigue sin decirse al volver a guardarlo.
#[test]
fn what_the_file_does_not_say_stays_unsaid() {
    let mut b = bench();
    b.open("cmsn_r4s2_branch_pending_b.cmsn");
    let before: Vec<Option<String>> = b.document().graph().atoms().map(|a| a.stereo_cip.clone()).collect();
    let copy = b.folder.join("pendiente.cmsn");
    b.h.app.tab_mut().unwrap().path = Some(copy.clone());
    b.h.key("Ctrl+S");
    b.settle();
    b.h.key("Ctrl+W");
    b.settle();
    b.h.app.open_path(&copy);
    b.settle();
    let after: Vec<Option<String>> = b.document().graph().atoms().map(|a| a.stereo_cip.clone()).collect();
    assert_eq!(before, after, "se completó algún descriptor por su cuenta");
}

/// Un archivo con el formato antiguo: sin convenio escrito, se tiene por
/// heredado y sus cuñas se preguntan.
fn legacy_file(
    folder: &Path,
    name: &str,
    atoms: &[(&str, f64, f64)],
    bonds: &[(i64, i64, i32, &str)],
) -> PathBuf {
    let atoms: Vec<Value> = atoms
        .iter()
        .enumerate()
        .map(|(i, (element, x, y))| {
            serde_json::json!({"id": i as i64 + 1, "element": element, "x": x, "y": y, "charge": 0})
        })
        .collect();
    let bonds: Vec<Value> = bonds
        .iter()
        .enumerate()
        .map(|(i, (a, b, order, style))| {
            serde_json::json!({
                "id": i as i64 + 1, "a1_id": a, "a2_id": b, "order": order,
                "style": style, "stereo": if *style == "wedge" { "up" } else { "none" },
            })
        })
        .collect();
    let path = folder.join(name);
    let text = serde_json::json!({
        "application": "Chemuson",
        "version": "0.1.0",
        "model": {"atoms": atoms, "bonds": bonds},
        "canvas": {},
    });
    std::fs::write(&path, serde_json::to_vec_pretty(&text).unwrap()).expect("escribir");
    path
}

#[test]
fn a_wedge_without_any_stereocenter_asks_nothing() {
    let mut b = bench();
    // Un ciclohexano dibujado en perspectiva: tiene cuñas, pero ningún centro.
    let ring: Vec<(&str, f64, f64)> = (0..6)
        .map(|i| {
            let angle = f64::from(i) * std::f64::consts::TAU / 6.0;
            ("C", 300.0 + 40.0 * angle.cos(), 300.0 + 40.0 * angle.sin())
        })
        .collect();
    let mut bonds: Vec<(i64, i64, i32, &str)> =
        (0..6).map(|i| (i + 1, (i + 1) % 6 + 1, 1, "plain")).collect();
    bonds[3].3 = "wedge";
    let folder = b.folder.clone();
    let path = legacy_file(&folder, "ciclohexano.cmsn", &ring, &bonds);
    b.h.app.open_path(&path);
    b.settle();
    assert_eq!(b.document().graph().atoms().len(), 6, "no se abrió el dibujo");
    assert!(
        b.document().stereo().pending_reviews.is_empty(),
        "preguntó por el convenio de una molécula sin ningún centro"
    );
    assert!(b.document().stereo().contradictions.is_empty(), "y tampoco contradice nada");

    // En cambio, una cuña sobre un centro de verdad sí se pregunta.
    let centre = [
        ("C", 300.0, 300.0),
        ("F", 340.0, 300.0),
        ("Cl", 260.0, 300.0),
        ("Br", 300.0, 340.0),
        ("O", 300.0, 260.0),
    ];
    let arms: Vec<(i64, i64, i32, &str)> =
        vec![(1, 2, 1, "plain"), (1, 3, 1, "plain"), (1, 4, 1, "wedge"), (1, 5, 1, "plain")];
    let path = legacy_file(&folder, "centro.cmsn", &centre, &arms);
    b.h.app.open_path(&path);
    b.settle();
    assert_eq!(
        b.document().stereo().pending_reviews.len(),
        1,
        "una cuña sobre un centro de verdad sí debe preguntarse"
    );
}
