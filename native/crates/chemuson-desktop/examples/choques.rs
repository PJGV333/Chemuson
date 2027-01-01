//! `choques <archivo.smi> [tamaño]` — cuánto pisan los números del nombre, por niveles, a lo dibujado.
//! Se cuenta en píxeles, con el dibujo por un lado y los números por otro: no usa el criterio del que
//! los coloca. Una línea JSON por estructura.
use std::collections::BTreeMap;

use chemuson_chemistry::{formats, naming, worker, Service};
use chemuson_document::{AtomId, Document, Point};
use chemuson_render::raster::{render, View};
use chemuson_render::scene::Scene;
use chemuson_render::{Color, ObjectRef};

const SCALE: f64 = 4.0;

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
    let size: f64 = args.get(1).map_or(8.0, |size| size.parse().expect("tamaño"));
    let service = Service::of_this_program().expect("el servicio");
    let cancel = chemuson_chemistry::Cancel::default();
    for line in std::fs::read_to_string(&args[0]).expect("archivo").lines() {
        let smiles = line.split_whitespace().next().unwrap_or_default();
        let Ok(graph) = formats::from_smiles(&service, smiles) else { continue };
        let Ok(report) = naming::describe(&service, &graph, &cancel) else { continue };
        let Some(root) = &report.parts else { continue };
        let mut document = Document::new();
        let mut ids = BTreeMap::new();
        for atom in graph.atoms() {
            ids.insert(atom.id, document.add_atom(atom.clone()));
        }
        for bond in graph.bonds() {
            let mut copy = bond.clone();
            (copy.id, copy.a1_id, copy.a2_id) = (0, ids[&bond.a1_id], ids[&bond.a2_id]);
            let _ = document.add_bond(copy);
        }
        let mut numbers = BTreeMap::new();
        gather(root, &mut numbers);
        let black = Color::rgb(0, 0, 0);
        let tags: Vec<(AtomId, String, Color)> =
            numbers.iter().map(|(id, text)| (ids[id], text.clone(), black)).collect();
        let start = std::time::Instant::now();
        let nodes = chemuson_render::numbering::nodes(&document, &tags, size, 0.0);
        let ms = start.elapsed().as_secs_f64() * 1e3;
        let drawing = chemuson_render::build(&document);
        let all = Scene { nodes: drawing.nodes.iter().chain(&nodes).cloned().collect() };
        let Some(area) = all.bounds() else { continue };
        let area = area.grown(6.0);
        let view = View { origin: Point::new(area.x, area.y), scale: SCALE };
        let (w, h) = ((area.w * SCALE) as u32 + 1, (area.h * SCALE) as u32 + 1);
        // Tinta: lo que tapa más de medio píxel.
        let ink = |scene: &Scene| -> Vec<bool> {
            let map = render(scene, view, w, h, None).expect("la imagen");
            map.pixels().iter().map(|pixel| pixel.alpha() > 127).collect()
        };
        let under = ink(&drawing);
        let mut seen = vec![false; under.len()];
        let (mut onto, mut each_other, mut confused, mut far) = (0, 0, 0, 0.0f64);
        for node in &nodes {
            let ObjectRef::Number(own) = node.object else { continue };
            let mine = ink(&Scene { nodes: vec![node.clone()] });
            onto += usize::from(mine.iter().zip(&under).filter(|(a, b)| **a && **b).count() > 2);
            each_other += usize::from(mine.iter().zip(&seen).filter(|(a, b)| **a && **b).count() > 2);
            mine.iter().zip(&mut seen).for_each(|(a, b)| *b |= *a);
            let center = Point::new(node.bounds.x + node.bounds.w / 2.0, node.bounds.y + node.bounds.h / 2.0);
            let gap = |id: AtomId| {
                document.graph().atom(id).map_or(f64::MAX, |a| Point::new(a.x, a.y).distance(center))
            };
            // Más cerca de otro átomo que del suyo: se lee como el número del otro.
            confused += usize::from(document.graph().atoms().any(|a| a.id != own && gap(a.id) < gap(own)));
            far = far.max(gap(own));
        }
        println!(
            "{}",
            serde_json::json!({ "smiles": smiles, "numeros": nodes.len(), "pisan": onto,
                "entre_si": each_other, "confusos": confused, "lejos": far, "ms": ms })
        );
    }
}
