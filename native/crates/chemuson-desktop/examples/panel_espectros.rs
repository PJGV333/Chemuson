//! `panel_espectros <salida.png> [SMILES]`
//!
//! Dibuja la ventana con el panel de espectros abierto, para mirarlo.

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == worker::ARGUMENT) {
        return worker::serve();
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = args.first().expect("hace falta la salida").clone();
    let smiles = args.get(1).cloned().unwrap_or_else(|| "CC(=O)Oc1ccccc1C(=O)O".to_owned());
    let folder = std::env::temp_dir().join(format!("chemuson-espectros-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("la carpeta");
    let folders = Folders { config: folder.join("config"), state: folder.join("estado") };
    let mut app = App::new(folders);
    let own = std::env::current_exe().expect("ejecutable");
    let real = own.with_file_name("../chemuson-desktop");
    app.jobs.service =
        Service::new(if real.exists() { real } else { own }, vec![worker::ARGUMENT.to_owned()]);
    let mut h = Harness::new(app, 1366.0, 768.0, 1.0);
    h.app.insert_structure(smiles.into_bytes(), |_, error| panic!("{error}"));
    for _ in 0..6 {
        h.frame();
        h.app.wait_for_jobs();
    }
    h.settle();
    // El análisis calcula la masa monoisotópica, que es de donde salen los
    // picos de masas: se abre una vez para que esté disponible.
    h.app.run(chemuson_desktop::commands::find("panel.analysis"));
    for _ in 0..6 {
        h.frame();
        h.app.wait_for_jobs();
    }
    h.app.run(chemuson_desktop::commands::find("panel.spectra"));
    h.app.prefs.spectra = match args.get(2).map(String::as_str) {
        Some("13C") => chemuson_desktop::spectra::Which::Carbon,
        Some("masas") => chemuson_desktop::spectra::Which::Mass,
        _ => chemuson_desktop::spectra::Which::Proton,
    };
    h.settle();
    h.app.editor(|editor| editor.select(Default::default()));
    h.settle();
    std::fs::write(&out, h.png()).expect("escribir");
    let _ = std::fs::remove_dir_all(&folder);
    println!("{out}");
}
