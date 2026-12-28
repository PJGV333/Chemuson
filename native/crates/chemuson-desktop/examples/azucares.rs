//! `azucares <carpeta>` — las proyecciones de azúcar y la configuración que
//! el motor lee en cada carbono.
use chemuson_chemistry::{stereo, worker, Service};
use chemuson_document::Document;

/// Nombre del archivo, de la molécula, y cómo se dibuja.
type Drawing = (&'static str, &'static str, fn(&mut Document));

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == worker::ARGUMENT) {
        return worker::serve();
    }
    let out = std::env::args().nth(1).expect("carpeta de salida");
    std::fs::create_dir_all(&out).expect("carpeta");
    let service = Service::of_this_program().expect("el servicio");

    let drawings: [Drawing; 4] = [
        ("alfa-glucosa.png", "α-D-glucopiranosa, Haworth", |d| {
            chemuson_editor::projections::glucose(d, false, 40.0)
        }),
        ("beta-glucosa.png", "β-D-glucopiranosa, Haworth", |d| {
            chemuson_editor::projections::glucose(d, true, 40.0)
        }),
        ("beta-ribosa.png", "β-D-ribofuranosa, Haworth", |d| chemuson_editor::projections::ribose(d, 40.0)),
        ("fischer-glucosa.png", "D-glucosa, Fischer", |d| {
            chemuson_editor::projections::fischer(d, "CHO", &[true, false, true, true], "CH2OH", 40.0)
        }),
    ];
    for (file, name, draw) in drawings {
        let mut document = Document::new();
        draw(&mut document);
        let scene = chemuson_render::build(&document);
        let area = scene.bounds().expect("algo ocupa").grown(20.0);
        let pixmap = chemuson_render::png::image(&scene, area, 3.0, Some(chemuson_render::Color::WHITE))
            .expect("la imagen");
        let png = chemuson_render::png::encode(&pixmap, 3.0).expect("el png");
        let path = format!("{out}/{file}");
        std::fs::write(&path, png).expect("escribir");

        let graph = document.graph().clone();
        let drawn = stereo::derive(&service, &graph, &Default::default()).expect("estereoquímica");
        let labels: Vec<String> = drawn.cip.values().cloned().collect();
        let (_, key) = chemuson_chemistry::formats::to_inchi(&service, &graph).expect("InChI");
        println!("{path}\n  {name}\n  configuración: {}\n  clave: {key}", labels.join(" "));
    }
}
