//! Captura la ventana real sin pantalla, siguiendo un guion.
//!
//! `captura ANCHOxALTO@ESCALA salida.png [orden…]`, con órdenes `oscuro`,
//! `abrir:RUTA`, `tecla:Ctrl+A`, `clic:x,y`, `doble:x,y`, `arrastra:x,y,x,y…`
//! (en puntos de la ventana), `hoja:x,y` (clic en el documento), `texto:…`,
//! `inserta:SMILES`,
//! `orden:id`, `pulsa:BOTÓN` y `foto:ruta.png`.

use std::path::Path;

use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use egui::pos2;

fn main() {
    let mut arguments = std::env::args().skip(1);
    let shape = arguments.next().expect("tamaño");
    let output = arguments.next().expect("salida");
    let (size, scale) = shape.split_once('@').unwrap_or((&shape, "1"));
    let (w, h) = size.split_once('x').expect("ANCHOxALTO");
    let scale: f32 = scale.parse().expect("escala");
    let folder = std::env::temp_dir().join(format!("chemuson-captura-{}", std::process::id()));
    let mut app = App::new(Folders { config: folder.join("c"), state: folder.join("s") });
    // Los cálculos los hace el programa de verdad, compilado junto a este ejemplo.
    let service = std::env::current_exe().expect("ejecutable").with_file_name("../chemuson-desktop");
    app.jobs.service =
        chemuson_chemistry::Service::new(service, vec![chemuson_chemistry::worker::ARGUMENT.to_owned()]);
    let mut h = Harness::new(app, w.parse().expect("ancho"), h.parse().expect("alto"), scale);
    for step in arguments {
        let (name, value) = step.split_once(':').unwrap_or((&step, ""));
        let numbers: Vec<f32> = value.split(',').filter_map(|v| v.parse().ok()).collect();
        match name {
            "oscuro" => h.dark = true,
            "abrir" => h.app.open_path(Path::new(value)),
            "tecla" => h.key(value),
            "texto" => h.text(value),
            "mueve" => h.move_to(pos2(numbers[0], numbers[1])),
            "clic" => h.click(pos2(numbers[0], numbers[1])),
            "derecho" => {
                h.move_to(pos2(numbers[0], numbers[1]));
                h.button(egui::PointerButton::Secondary, true);
                h.button(egui::PointerButton::Secondary, false);
            }
            "doble" => h.double_click(pos2(numbers[0], numbers[1])),
            "hoja" => h.click(h.at(numbers[0].into(), numbers[1].into())),
            "arrastra" => h.drag(&numbers.chunks(2).map(|p| pos2(p[0], p[1])).collect::<Vec<_>>()),
            "pulsa" => assert!(h.press_button(value), "no hay botón {value}"),
            "orden" => h.app.run(chemuson_desktop::commands::find(value)),
            "inserta" => {
                let text = value.replace("\\n", "\n").into_bytes();
                h.app.insert_structure(text, |_, error| panic!("{error}"));
            }
            "guarda" => {
                let document = &h.app.tab().expect("hay documento").editor.document;
                chemuson_document::persistence::save_file(Path::new(value), document).expect("guardar");
            }
            "foto" => {
                h.settle();
                std::fs::write(value, h.png()).expect("escribir");
            }
            other => panic!("orden desconocida: {other}"),
        }
        for _ in 0..3 {
            h.frame();
            h.app.wait_for_jobs();
        }
        h.settle();
    }
    h.frame();
    std::fs::write(output, h.png()).expect("escribir");
    let mut times: Vec<f64> = h.times.iter().map(|t| t.as_secs_f64() * 1000.0).collect();
    times.sort_by(f64::total_cmp);
    println!(
        "fotogramas {} · mediana {:.2} ms · máximo {:.2} ms",
        times.len(),
        times[times.len() / 2],
        times[times.len() - 1]
    );
    let _ = std::fs::remove_dir_all(folder);
}
