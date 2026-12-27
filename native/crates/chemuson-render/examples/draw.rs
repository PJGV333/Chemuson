//! `draw entrada.cmsn salida.png [escala] [x y ancho alto]`
use chemuson_document::Point;
use chemuson_render::raster::{render, View};
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let document = chemuson_document::load_file(args[0].as_ref()).unwrap();
    let start = std::time::Instant::now();
    let scene = chemuson_render::build(&document);
    let built = start.elapsed();
    let scale: f64 = args.get(2).map_or(2.0, |s| s.parse().unwrap());
    let area = if args.len() > 6 {
        let v: Vec<f64> = args[3..7].iter().map(|s| s.parse().unwrap()).collect();
        chemuson_document::Rect::new(v[0], v[1], v[2], v[3])
    } else {
        scene.bounds().unwrap_or_default().grown(10.0)
    };
    let view = View { origin: Point::new(area.x, area.y), scale };
    let (w, h) = ((area.w * scale) as u32, (area.h * scale) as u32);
    let pixmap = render(&scene, view, w, h, Some(chemuson_render::Color::WHITE)).unwrap();
    println!("{w}x{h} escena {built:?} total {:?} nodos {}", start.elapsed(), scene.nodes.len());
    let data = match args[1].rsplit('.').next() {
        Some("svg") => chemuson_render::svg::write(&scene, area, None).into_bytes(),
        Some("pdf") => {
            let page = chemuson_render::pdf::Page::fitted(area);
            chemuson_render::pdf::write(&scene, &[page], None, "Prueba")
        }
        Some("emf") => chemuson_render::emf::write(&scene, area),
        _ => chemuson_render::png::encode(&pixmap, scale).unwrap(),
    };
    std::fs::write(&args[1], data).unwrap();
}
