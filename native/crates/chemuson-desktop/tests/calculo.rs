//! Las entradas de cálculo cuántico: lo que Python dejaba elegir y aquí
//! salía fijo.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::model3d::{Calculation, Task};
use chemuson_chemistry::{formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Una molécula con coordenadas 3D para mandar a calcular.
fn model(service: &Service, smiles: &str) -> chemuson_chemistry::model3d::Model {
    let graph = formats::from_smiles(service, smiles).expect("se lee");
    chemuson_chemistry::model3d::generate(
        service,
        &graph,
        chemuson_chemistry::model3d::Field::default(),
        &Default::default(),
    )
    .expect("coordenadas")
}

#[test]
fn the_method_and_the_basis_are_the_chemists_to_choose() {
    let service = service();
    let model = model(&service, "CCO");
    let how = Calculation {
        method: "wB97X-D".into(),
        basis: "def2-TZVP".into(),
        task: Task::OptimizeAndFrequencies,
        memory_mb: 8000,
        processors: 4,
        ..Calculation::default()
    };
    let gaussian = model.quantum_input("gaussian", &how);
    assert!(gaussian.contains("# wB97X-D/def2-TZVP opt freq"), "{gaussian}");
    assert!(gaussian.contains("%mem=8000MB"), "{gaussian}");
    assert!(gaussian.contains("%nprocshared=4"), "{gaussian}");

    let orca = model.quantum_input("orca", &how);
    assert!(orca.contains("! wB97X-D def2-TZVP Opt Freq"), "{orca}");
    assert!(orca.contains("%pal nprocs 4 end"), "{orca}");
    // ORCA pide la memoria por núcleo, no la total.
    assert!(orca.contains("%maxcore 2000"), "{orca}");

    let nwchem = model.quantum_input("nwchem", &how);
    assert!(nwchem.contains("xc wb97x-d"), "{nwchem}");
    assert!(nwchem.contains("* library def2-TZVP"), "{nwchem}");
    assert!(nwchem.contains("task dft optimize\ntask dft freq"), "{nwchem}");
}

#[test]
fn only_the_energy_asks_for_nothing_else() {
    let service = service();
    let model = model(&service, "C");
    let how = Calculation { task: Task::Energy, ..Calculation::default() };
    let gaussian = model.quantum_input("gaussian", &how);
    // En Gaussian, una energía es la ruta sin palabra de tarea.
    assert!(gaussian.contains("# B3LYP/6-31G(d)\n"), "{gaussian}");
    assert!(!gaussian.contains("opt"), "{gaussian}");
    assert!(model.quantum_input("orca", &how).contains(" SP"));
    assert!(model.quantum_input("nwchem", &how).contains("task dft energy"));
}

#[test]
fn a_solvent_is_written_the_way_each_program_wants_it() {
    let service = service();
    let model = model(&service, "CO");
    let how = Calculation { solvent: "Water".into(), ..Calculation::default() };
    assert!(model.quantum_input("gaussian", &how).contains("scrf=(pcm,solvent=Water)"));
    assert!(model.quantum_input("orca", &how).contains("CPCM(Water)"));
    assert!(model.quantum_input("nwchem", &how).contains("cosmo\n  solvent water\nend"));
    // Y sin disolvente no se escribe nada de disolvente.
    let vacuum = Calculation::default();
    assert!(!model.quantum_input("gaussian", &vacuum).contains("scrf"));
    assert!(!model.quantum_input("orca", &vacuum).contains("CPCM"));
    assert!(!model.quantum_input("nwchem", &vacuum).contains("cosmo"));
}

#[test]
fn the_charge_comes_from_the_drawing_unless_it_is_said() {
    let service = service();
    // Un anión: la carga sale del dibujo.
    let model = model(&service, "CC(=O)[O-]");
    let text = model.quantum_input("gaussian", &Calculation::default());
    assert!(text.contains("\n-1 1\n"), "{text}");
    // Y si se dice otra cosa, manda lo dicho.
    let how = Calculation { charge: Some(0), multiplicity: Some(3), ..Calculation::default() };
    assert!(model.quantum_input("gaussian", &how).contains("\n0 3\n"));
}

#[test]
fn the_window_asks_before_saving() {
    let folder = std::env::temp_dir().join(format!("chemuson-calculo-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service = service();
    let mut h = Harness::new(app, 1200.0, 900.0, 1.0);
    h.app.dialog = Some(chemuson_desktop::dialogs::Dialog::Calculation("orca"));
    h.settle();
    // La ventana está abierta y tiene sus dos botones.
    let labels = h.labels().join("\n");
    assert!(labels.contains("Guardar…"), "{labels}");
    assert!(labels.contains("Cancelar"), "{labels}");
    // Lo que se elija aquí se guarda para la próxima vez.
    h.app.prefs.calculation.method = "M06-2X".to_owned();
    h.settle();
    assert!(h.press_button("Guardar…"), "no hay botón de guardar");
    h.settle();
    assert!(h.app.dialog.is_none(), "la ventana se cierra al guardar");
    assert_eq!(h.app.prefs.calculation.method, "M06-2X");
    let saved: chemuson_desktop::prefs::Prefs = serde_json::from_slice(
        &std::fs::read(folder.join("config").join("preferencias.json")).expect("leer"),
    )
    .expect("se lee la preferencia guardada");
    assert_eq!(saved.calculation.method, "M06-2X");
    let _ = std::fs::remove_dir_all(&folder);
}

#[test]
fn cancelling_exports_nothing() {
    let folder = std::env::temp_dir().join(format!("chemuson-calculo-no-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service = service();
    let mut h = Harness::new(app, 1200.0, 900.0, 1.0);
    h.app.dialog = Some(chemuson_desktop::dialogs::Dialog::Calculation("gaussian"));
    h.settle();
    assert!(h.press_button("Cancelar"), "no hay botón de cancelar");
    h.settle();
    assert!(h.app.dialog.is_none());
    let _ = std::fs::remove_dir_all(&folder);
}
