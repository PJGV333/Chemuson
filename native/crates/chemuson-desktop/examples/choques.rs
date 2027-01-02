//! `choques <archivo.smi> [tamaño] [carpeta]` — cuánto pisan los números del nombre, por niveles, a lo dibujado.
//! Se cuenta en píxeles, con el dibujo por un lado y los números por otro: no usa el criterio del que
//! los coloca. Una línea JSON por estructura, con los números que fallan en «quien». Con carpeta, deja ahí
//! un PNG de cada una, con un recuadro rojo en los que fallan.
use std::collections::BTreeMap;

use chemuson_chemistry::{formats, naming, worker, Service};
use chemuson_document::{AtomId, Document, Point};
use chemuson_render::raster::{render, View};
use chemuson_render::scene::{Node, Prim, Scene};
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
    let mut done = 0;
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
        let mut who = Vec::new();
        let names: BTreeMap<AtomId, &str> = tags.iter().map(|(id, text, _)| (*id, text.as_str())).collect();
        for node in &nodes {
            let ObjectRef::Number(own) = node.object else { continue };
            let mine = ink(&Scene { nodes: vec![node.clone()] });
            let over = mine.iter().zip(&under).filter(|(a, b)| **a && **b).count();
            let both = mine.iter().zip(&seen).filter(|(a, b)| **a && **b).count();
            onto += usize::from(over > 2);
            each_other += usize::from(both > 2);
            mine.iter().zip(&mut seen).for_each(|(a, b)| *b |= *a);
            let center = Point::new(node.bounds.x + node.bounds.w / 2.0, node.bounds.y + node.bounds.h / 2.0);
            let gap = |id: AtomId| {
                document.graph().atom(id).map_or(f64::MAX, |a| Point::new(a.x, a.y).distance(center))
            };
            // Más cerca de otro átomo que del suyo: se lee como el número del otro.
            let stolen = document.graph().atoms().any(|a| a.id != own && gap(a.id) < gap(own));
            confused += usize::from(stolen);
            if over > 2 || both > 2 || stolen {
                // ¿Cabría en algún sitio suyo si no hubiera más números? Se desliza su tinta, píxel a píxel,
                // por donde queda más cerca de su átomo que de ningún otro.
                let (w, h) = (w as i64, h as i64);
                let dots: Vec<(i64, i64)> =
                    (0..w * h).filter(|i| mine[*i as usize]).map(|i| (i % w, i / w)).collect();
                let free = |dx: i64, dy: i64| {
                    let center = Point::new(center.x + dx as f64 / SCALE, center.y + dy as f64 / SCALE);
                    let far = |a: &chemuson_document::Atom| Point::new(a.x, a.y).distance(center);
                    let own_far = document.graph().atom(own).map_or(f64::MAX, far);
                    own_far < 60.0
                        && document.graph().atoms().all(|a| a.id == own || far(a) >= own_far)
                        && dots.iter().all(|(x, y)| {
                            let (x, y) = (x + dx, y + dy);
                            x < 0 || y < 0 || x >= w || y >= h || !under[(y * w + x) as usize]
                        })
                };
                let span = (120.0 * SCALE) as i64;
                let away = |dx: i64, dy: i64| {
                    let center = Point::new(center.x + dx as f64 / SCALE, center.y + dy as f64 / SCALE);
                    document.graph().atom(own).map_or(f64::MAX, |a| Point::new(a.x, a.y).distance(center))
                };
                let closest = |fits: &dyn Fn(i64, i64) -> bool| {
                    let sites = (-span..=span).flat_map(|dy| (-span..=span).map(move |dx| (dx, dy)));
                    sites.filter(|(x, y)| fits(*x, *y)).map(|(x, y)| away(x, y)).min_by(f64::total_cmp)
                };
                let fits = closest(&free);
                // ¿Y con los demás donde están?
                let taken = ink(&Scene {
                    nodes: nodes.iter().filter(|other| other.object != node.object).cloned().collect(),
                });
                let empty = |dx: i64, dy: i64| {
                    free(dx, dy) && dots.iter().all(|(x, y)| !taken[((y + dy) * w + x + dx) as usize])
                };
                let room = fits.and_then(|_| closest(&empty));
                who.push(serde_json::json!({ "numero": names[&own], "atomo": own, "sobre_dibujo": over,
                    "sobre_numero": both, "de_otro": stolen, "lejos": gap(own), "cabe": fits, "cabe_con_los_demas": room }));
            }
            far = far.max(gap(own));
        }
        if let Some(folder) = args.get(2) {
            let red = Color::rgb(0xd0, 0x10, 0x10);
            let marked = who.iter().filter_map(|one| {
                let id = one["atomo"].as_i64()?;
                let node = nodes.iter().find(|n| matches!(n.object, ObjectRef::Number(a) if a == id))?;
                let b = node.bounds;
                let mut path = kurbo::BezPath::new();
                path.move_to((b.x - 1.5, b.y - 1.5));
                path.line_to((b.x + b.w + 1.5, b.y - 1.5));
                path.line_to((b.x + b.w + 1.5, b.y + b.h + 1.5));
                path.line_to((b.x - 1.5, b.y + b.h + 1.5));
                path.close_path();
                Some(Node::new(node.object, 99.0, 1.0, vec![Prim::stroke(path, 0.6, red)]))
            });
            let colored = tags
                .iter()
                .map(|(id, text, _)| (*id, text.clone(), Color::rgb(0x1d, 0x4e, 0xd8)))
                .collect::<Vec<_>>();
            let shown = chemuson_render::numbering::nodes(&document, &colored, size, 0.0);
            let scene = Scene { nodes: drawing.nodes.iter().cloned().chain(shown).chain(marked).collect() };
            let map = render(&scene, view, w, h, Some(Color::rgb(255, 255, 255))).expect("la imagen");
            map.save_png(format!("{folder}/{done:03}.png")).expect("el PNG");
        }
        done += 1;
        println!(
            "{}",
            serde_json::json!({ "smiles": smiles, "numeros": nodes.len(), "pisan": onto,
                "entre_si": each_other, "confusos": confused, "lejos": far, "ms": ms, "quien": who })
        );
    }
}
