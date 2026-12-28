//! `ventana <salida.png> [ancho] [alto] [escala]`
//!
//! Dibuja la ventana entera sin abrirla, para mirar la interfaz a las
//! resoluciones y escalados en los que va a usarse.

use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{Atom, Bond, Document};

fn drawing() -> Document {
    let mut d = Document::new();
    for row in 0..8 {
        let mut previous = None;
        for i in 0..20 {
            let x = 100.0 + i as f64 * 34.6;
            let y = 120.0 + row as f64 * 130.0 + if i % 2 == 0 { 0.0 } else { 20.0 };
            let id = d.add_atom(Atom::new("C", x, y));
            if let Some(before) = previous {
                d.add_bond(Bond::new(before, id));
            }
            previous = Some(id);
        }
    }
    d.clear_history();
    d
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = args.first().expect("hace falta la salida").clone();
    let number = |i: usize, fallback: f32| args.get(i).map_or(fallback, |v| v.parse().expect("número"));
    let (width, height, scale) = (number(1, 1366.0), number(2, 768.0), number(3, 1.0));
    let folder = std::env::temp_dir().join(format!("chemuson-ventana-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("la carpeta");
    let folders = Folders { config: folder.join("config"), state: folder.join("estado") };
    let mut h = Harness::new(App::new(folders), width, height, scale);
    h.app.add_tab(drawing(), None, "Vista".into());
    h.settle();
    h.app.editor(|e| e.zoom(3.0));
    h.settle();
    std::fs::write(&out, h.png()).expect("escribir");
    let _ = std::fs::remove_dir_all(&folder);
    println!("{out} a {width}x{height} con escala {scale}");
}
