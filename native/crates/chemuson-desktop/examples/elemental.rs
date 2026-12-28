//! `elemental <carpeta>` — la ventana de análisis elemental, en sus dos
//! situaciones: lo dibujado y una fórmula escrita con su búsqueda de solvatos.
use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::elemental::Source;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == worker::ARGUMENT) {
        return worker::serve();
    }
    let out = std::env::args().nth(1).expect("carpeta de salida");
    std::fs::create_dir_all(&out).expect("carpeta");
    let folder = std::env::temp_dir().join(format!("chemuson-elemental-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    let own = std::env::current_exe().expect("ejecutable");
    let real = own.with_file_name("../chemuson-desktop");
    app.jobs.service =
        Service::new(if real.exists() { real } else { own }, vec![worker::ARGUMENT.to_owned()]);
    let mut h = Harness::new(app, 1100.0, 1400.0, 1.0);
    let settle = |h: &mut Harness| {
        for _ in 0..10 {
            h.frame();
            h.app.wait_for_jobs();
        }
        h.settle();
    };

    // La cafeína dibujada: fórmula, masa molar y masa monoisotópica.
    h.app.insert_structure(b"Cn1cnc2c1c(=O)n(C)c(=O)n2C".to_vec(), |_, error| panic!("{error}"));
    settle(&mut h);
    h.app.run(chemuson_desktop::commands::find("analysis.elemental"));
    settle(&mut h);
    let first = format!("{out}/dibujado.png");
    std::fs::write(&first, h.png()).expect("escribir");
    println!("{first}");

    // Un análisis de verdad: una fórmula escrita, lo encontrado y los
    // candidatos a hidrato.
    h.app.elemental.source = Source::Typed;
    h.app.elemental.typed = "C10H12N2O".to_owned();
    for (element, value) in [("C", "64.84"), ("H", "7.07"), ("N", "15.12")] {
        h.app.elemental.found.insert(element.to_owned(), value.to_owned());
    }
    for (name, _, on) in &mut h.app.elemental.solvents {
        *on = name == "H2O" || name == "MeOH";
    }
    settle(&mut h);
    assert!(h.press_button("Buscar candidatos"), "no hay botón de buscar");
    settle(&mut h);
    let second = format!("{out}/solvatos.png");
    std::fs::write(&second, h.png()).expect("escribir");
    println!("{second}");
    let _ = std::fs::remove_dir_all(&folder);
}
