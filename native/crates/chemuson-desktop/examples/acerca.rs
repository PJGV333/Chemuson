//! `acerca <salida.png>` — el diálogo «Acerca de», con la búsqueda de
//! versiones. No sale a la red: sólo se dibuja el botón.

use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    let out = std::env::args().nth(1).expect("hace falta la salida");
    let folder = std::env::temp_dir().join(format!("chemuson-acerca-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("la carpeta");
    let folders = Folders { config: folder.join("config"), state: folder.join("estado") };
    let mut h = Harness::new(App::new(folders), 1100.0, 760.0, 1.0);
    h.settle();
    h.app.run(chemuson_desktop::commands::find("help.about"));
    h.settle();
    std::fs::write(&out, h.png()).expect("escribir");
    let _ = std::fs::remove_dir_all(&folder);
    println!("{out}");
}
