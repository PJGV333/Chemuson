//! El nombre sistemático en el panel de análisis.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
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
    let folder = std::env::temp_dir().join(format!("chemuson-nombres-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..6 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    /// Abre el panel de análisis y devuelve lo que se lee en él.
    fn analysed(&mut self, smiles: &str) -> String {
        self.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
        self.h.app.run(chemuson_desktop::commands::find("panel.analysis"));
        self.settle();
        // El nombre se busca en su propio trabajo: hace falta otro repaso.
        self.settle();
        self.settle();
        self.h.labels().join("\n")
    }
}

/// Lo que faltaba de Q6: el motor de nombres existía, con veintidós mil
/// nombres comprobados, pero no había dónde verlos.
#[test]
fn the_panel_shows_the_name_of_the_structure() {
    let mut b = bench();
    let shown = b.analysed("CCO");
    assert!(shown.contains("Nombre: ethanol"), "{shown}");

    // Y uno con sustituyentes, numerado.
    let mut b = bench();
    let shown = b.analysed("CC(C)CC(C)O");
    assert!(shown.contains("Nombre: 4-methylpentan-2-ol"), "{shown}");
}

/// Lo que el panel enseña sale del motor tal cual: ni se inventa un nombre
/// cuando no lo hay, ni se calla lo que el nombre deja fuera.
#[test]
fn the_engine_says_when_it_cannot_name_or_cannot_say_it_all() {
    let service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    let cancel = chemuson_chemistry::Cancel::new();
    let named = |smiles: &str| {
        let graph = chemuson_chemistry::formats::from_smiles(&service, smiles).expect("se pudo leer");
        chemuson_chemistry::naming::name(&service, &graph, &cancel).expect("se pudo buscar")
    };

    // Lo largo no es difícil: se nombra, y entero. Hasta N.1 se paraba en ciento veinte átomos.
    let long = named(&format!("C{}O", "C".repeat(200))).expect("tiene nombre");
    assert_eq!((long.text.as_str(), long.omits.len()), ("hendictan-1-ol", 0));

    // Dos moléculas sueltas tampoco tienen un nombre conjunto.
    assert!(named("CCO.CCO").is_none());

    // El ion lleva la carga en el nombre. Antes salía «ethan-1-amine» con un aviso al lado.
    let charged = named("CC[NH3+]").expect("tiene nombre");
    assert_eq!((charged.text.as_str(), charged.omits.len()), ("ethanaminium", 0));

    // Y donde no se sabe decir, no hay nombre.
    assert!(named("CC[Mg]Br").is_none());
}

/// D3: el panel nombra lo que el propietario dibuja, y lo que escribe en la
/// hoja lleva el nombre además de la fórmula.
#[test]
fn the_panel_names_the_owners_molecules() {
    for (smiles, name) in [
        ("c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "coronene"),
        ("O=C(Nc1ccccc1)Nc1ccccc1", "N,N'-diphenylurea"),
        ("S=C(Nc1ccccc1)Nc1ccccc1", "N,N'-diphenylthiourea"),
        ("Nc1nc(N)nc(N)n1", "1,3,5-triazine-2,4,6-triamine"),
    ] {
        let mut b = bench();
        let shown = b.analysed(smiles);
        assert!(shown.contains(&format!("Nombre: {name}")), "{smiles}: {shown}");
    }
}

#[test]
fn what_goes_on_the_sheet_carries_the_name() {
    let mut b = bench();
    b.analysed("c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61");
    // El botón de escribir en la hoja deja una anotación con el análisis.
    assert!(b.h.press_button("Escribir en la hoja"), "no está el botón");
    b.settle();
    let mut text = String::new();
    b.h.app.editor(|editor| {
        for item in editor.document.annotations() {
            if let chemuson_document::AnnotationKind::Text(written) = &item.kind {
                text.push_str(&written.content.text());
                text.push('\n');
            }
        }
    });
    assert!(text.contains("coronene"), "lo escrito en la hoja no lleva el nombre: {text}");
    assert!(text.contains("C24H12"), "ni la fórmula: {text}");
}
