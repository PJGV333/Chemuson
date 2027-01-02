//! `laminas <carpeta> <tamaño> [archivo con «nombre SMILES» por línea]` — estructuras numeradas, en PNG, SVG y PDF,
//! para mirarlas y para comprobar que las tres salidas son el mismo dibujo. Con las proyecciones del programa
//! (Fischer, Haworth, silla), cargas, isótopos e hidrógenos explícitos, que no salen de un SMILES.
use std::collections::BTreeMap;
use std::path::Path;

use chemuson_chemistry::{formats, naming, worker, Cancel, Service};
use chemuson_document::{AtomId, BondStyle, Document};
use chemuson_editor::projections;
use chemuson_render::raster::{render, View};
use chemuson_render::{pdf, png, svg, Color, Scene};

fn gather(part: &naming::Part, out: &mut BTreeMap<AtomId, String>) {
    for (atom, label) in &part.atoms {
        out.entry(*atom).or_insert_with(|| label.clone());
    }
    part.parts.iter().for_each(|one| gather(one, out));
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (folder, size) = (Path::new(&args[0]), args[1].parse::<f64>().expect("tamaño"));
    std::fs::create_dir_all(folder).expect("carpeta");
    let service = Service::of_this_program().expect("el servicio");
    let mut sheets: Vec<(String, Document)> = Vec::new();
    let text = args.get(2).map(|path| std::fs::read_to_string(path).expect("archivo")).unwrap_or_default();
    for (name, smiles) in text.lines().filter_map(|line| line.split_once(' ')) {
        let graph = formats::from_smiles(&service, smiles.trim()).expect("SMILES");
        let mut document = Document::new();
        let mut ids = BTreeMap::new();
        for atom in graph.atoms() {
            ids.insert(atom.id, document.add_atom(atom.clone()));
        }
        for bond in graph.bonds() {
            let mut copy = bond.clone();
            (copy.id, copy.a1_id, copy.a2_id) = (0, ids[&bond.a1_id], ids[&bond.a2_id]);
            document.add_bond(copy).expect("enlace");
        }
        sheets.push((name.to_owned(), document));
    }
    let mut project = |name: &str, draw: &dyn Fn(&mut Document)| {
        let mut document = Document::new();
        draw(&mut document);
        sheets.push((name.to_owned(), document));
    };
    project("fischer", &|d| projections::fischer(d, "CHO", &[true, false, true, true], "CH2OH", 40.0));
    project("haworth", &|d| projections::glucose(d, true, 40.0));
    project("haworth-5", &|d| projections::ribose(d, 40.0));
    project("silla", &|d| projections::chair(d, false, 40.0));
    for (name, document) in &sheets {
        let mut numbers = BTreeMap::new();
        if let Some(root) =
            naming::describe(&service, document.graph(), &Cancel::default()).ok().and_then(|r| r.parts)
        {
            gather(&root, &mut numbers);
        }
        if numbers.is_empty() {
            let atoms = document.graph().atoms().enumerate();
            numbers = atoms.map(|(at, atom)| (atom.id, (at + 1).to_string())).collect();
        }
        let blue = Color::rgb(0x1d, 0x4e, 0xd8);
        let tags: Vec<_> = numbers.into_iter().map(|(id, text)| (id, text, blue)).collect();
        let mut scene: Scene = chemuson_render::build(document);
        scene.nodes.extend(chemuson_render::numbering::nodes(document, &tags, size, 0.0));
        let area = scene.bounds().expect("algo dibujado").grown(8.0);
        let white = Some(Color::rgb(255, 255, 255));
        let save = |kind: &str, bytes: Vec<u8>| {
            std::fs::write(folder.join(format!("{name}-{size}.{kind}")), bytes).expect("guardar");
        };
        save("png", png::encode(&png::image(&scene, area, 4.0, white).expect("imagen"), 4.0).expect("png"));
        save("svg", svg::write(&scene, area, white).into_bytes());
        save("pdf", pdf::write(&scene, &[pdf::Page::fitted(area)], white, name));
        // La ventana pinta con el mismo rasterizador, pero a la escala de la vista.
        let view = View { origin: chemuson_document::Point::new(area.x, area.y), scale: 4.0 };
        let (w, h) = ((area.w * 4.0).ceil() as u32, (area.h * 4.0).ceil() as u32);
        let seen = render(&scene, view, w, h, white).expect("la vista");
        save("ventana.png", seen.encode_png().expect("png"));
        let wedges = document.graph().bonds().filter(|b| b.style != BondStyle::Plain).count();
        println!("{name}\t{} números\t{wedges} enlaces con estilo", tags.len());
    }
}
