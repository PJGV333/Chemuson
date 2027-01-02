//! `choques <archivo.smi> [tamaño] [carpeta]` — cuánto pisan los números del nombre, por niveles, a lo dibujado.
//! Se cuenta en píxeles, con el dibujo por un lado y los números por otro: no usa el criterio del que
//! los coloca. Una línea JSON por estructura, con los números que fallan en «quien». Con carpeta, deja ahí
//! un PNG de cada una, con un recuadro rojo en los que fallan. Con `CHOQUES_DOMINIOS=carpeta`, de cada una que falla
//! deja todos los sitios de todos sus números, para que otro programa diga si hay solución.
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
        let (w, h) = (w as usize, h as usize);
        // La tinta de un número, pintada sólo en su ventana y con la misma cuadrícula que la hoja.
        let dots_of = |node: &Node| -> Vec<(usize, usize)> {
            let b = node.bounds;
            let cut = |v: f64, most: usize| (v.max(0.0) as usize).min(most - 1);
            let (x0, y0) = (cut((b.x - area.x) * SCALE - 3.0, w), cut((b.y - area.y) * SCALE - 3.0, h));
            let (x1, y1) =
                (cut((b.x + b.w - area.x) * SCALE + 3.0, w), cut((b.y + b.h - area.y) * SCALE + 3.0, h));
            let (wide, high) = (x1 - x0 + 1, y1 - y0 + 1);
            let corner = Point::new(area.x + x0 as f64 / SCALE, area.y + y0 as f64 / SCALE);
            let view = View { origin: corner, scale: SCALE };
            let map = render(&Scene { nodes: vec![node.clone()] }, view, wide as u32, high as u32, None)
                .expect("la imagen");
            let inked = map.pixels().iter().enumerate().filter(|(_, pixel)| pixel.alpha() > 127);
            inked.map(|(at, _)| (x0 + at % wide, y0 + at / wide)).collect()
        };
        let (mut apart, mut ratios, mut air, mut behind) = (Vec::new(), Vec::new(), Vec::new(), 0);
        let mut who = Vec::new();
        let names: BTreeMap<AtomId, &str> = tags.iter().map(|(id, text, _)| (*id, text.as_str())).collect();
        for node in &nodes {
            let ObjectRef::Number(own) = node.object else { continue };
            let mine = dots_of(node);
            let over = mine.iter().filter(|(x, y)| under[y * w + x]).count();
            let both = mine.iter().filter(|(x, y)| seen[y * w + x]).count();
            onto += usize::from(over > 2);
            each_other += usize::from(both > 2);
            // Lo que le queda libre alrededor, hasta un punto: con menos de un cuarto cuesta leerlo.
            let clear = |reach: i64| {
                mine.iter().all(|(x, y)| {
                    let near = (-reach..=reach).flat_map(|dy| (-reach..=reach).map(move |dx| (dx, dy)));
                    near.filter(|(dx, dy)| dx * dx + dy * dy <= reach * reach).all(|(dx, dy)| {
                        let (x, y) = (*x as i64 + dx, *y as i64 + dy);
                        let inside = x >= 0 && y >= 0 && x < w as i64 && y < h as i64;
                        !inside || !(under[y as usize * w + x as usize] || seen[y as usize * w + x as usize])
                    })
                })
            };
            air.push((0..4).take_while(|reach| clear(*reach)).count() as f64 / SCALE);
            mine.iter().for_each(|(x, y)| seen[y * w + x] = true);
            let center = Point::new(node.bounds.x + node.bounds.w / 2.0, node.bounds.y + node.bounds.h / 2.0);
            let gap = |id: AtomId| {
                document.graph().atom(id).map_or(f64::MAX, |a| Point::new(a.x, a.y).distance(center))
            };
            // Más cerca de otro átomo que del suyo: se lee como el número del otro.
            let stolen = document.graph().atoms().any(|a| a.id != own && gap(a.id) < gap(own));
            confused += usize::from(stolen);
            let nearest = document.graph().atoms().filter(|a| a.id != own).map(|a| gap(a.id));
            ratios.push(gap(own) / nearest.fold(f64::MAX, f64::min));
            apart.push(gap(own));
            // ¿Hay algún enlace ajeno entre el número y su átomo?
            let graph = document.graph();
            let here = graph.atom(own).map(|a| Point::new(a.x, a.y)).unwrap_or(center);
            behind += usize::from(graph.bonds().filter(|b| b.a1_id != own && b.a2_id != own).any(|bond| {
                let end = |id| graph.atom(id).map(|a| Point::new(a.x, a.y)).unwrap_or(center);
                let side =
                    |a: Point, b: Point, c: Point| (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
                let (a, b) = (end(bond.a1_id), end(bond.a2_id));
                side(here, center, a) * side(here, center, b) < 0.0
                    && side(a, b, here) * side(a, b, center) < 0.0
            }));
            if over > 2 || both > 2 || stolen {
                // ¿Cabría en algún sitio suyo si no hubiera más números? Se desliza su tinta, píxel a píxel,
                // por donde queda más cerca de su átomo que de ningún otro.
                let (w, h) = (w as i64, h as i64);
                let dots: Vec<(i64, i64)> = mine.iter().map(|(x, y)| (*x as i64, *y as i64)).collect();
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
            let map =
                render(&scene, view, w as u32, h as u32, Some(Color::rgb(255, 255, 255))).expect("la imagen");
            map.save_png(format!("{folder}/{done:03}.png")).expect("el PNG");
        }
        if let Some(folder) = std::env::var_os("CHOQUES_DOMINIOS").filter(|_| !who.is_empty()) {
            use std::fmt::Write as _;
            let mut out = String::new();
            // Los píxeles que se toleran: dos, como al contar, o los que se digan.
            let slack = std::env::var("CHOQUES_TOLERA").ok().and_then(|n| n.parse().ok()).unwrap_or(2);
            for node in &nodes {
                let ObjectRef::Number(own) = node.object else { continue };
                let Prim::Fill { path, .. } = &node.prims[0] else { continue };
                let center = kurbo::Shape::bounding_box(path).center();
                let dots = dots_of(node);
                let _ = write!(out, "{} {} {} {}", names[&own], center.x, center.y, dots.len());
                dots.iter().for_each(|(x, y)| write!(out, " {x} {y}").expect("texto"));
                let graph = document.graph();
                let home = graph.atom(own).map_or(Point::new(0.0, 0.0), |a| Point::new(a.x, a.y));
                let others: Vec<Point> =
                    graph.atoms().filter(|a| a.id != own).map(|a| Point::new(a.x, a.y)).collect();
                let span = (60.0 * SCALE) as i64;
                let (x0, y0) = ((home.x - center.x) * SCALE, (home.y - center.y) * SCALE);
                let mut sites = Vec::new();
                for dy in y0 as i64 - span..=y0 as i64 + span {
                    for dx in x0 as i64 - span..=x0 as i64 + span {
                        let at = Point::new(center.x + dx as f64 / SCALE, center.y + dy as f64 / SCALE);
                        let far = home.distance(at);
                        let hit = |(x, y): &(usize, usize)| {
                            let (x, y) = (*x as i64 + dx, *y as i64 + dy);
                            x >= 0
                                && y >= 0
                                && x < w as i64
                                && y < h as i64
                                && under[y as usize * w + x as usize]
                        };
                        if far < 60.0
                            && dots.iter().filter(|dot| hit(dot)).take(slack + 1).count() <= slack
                            && others.iter().all(|other| other.distance(at) >= far)
                        {
                            sites.push((dx, dy));
                        }
                    }
                }
                let _ = write!(out, " {}", sites.len());
                sites.iter().for_each(|(x, y)| write!(out, " {x} {y}").expect("texto"));
                out.push('\n');
            }
            let name = format!("{}-{size}-{}.txt", names.len(), std::process::id());
            std::fs::write(std::path::Path::new(&folder).join(name), out).expect("dominios");
        }
        // Dos números en el mismo renglón con menos hueco que un espacio se leen como uno: «18» y «1», «181».
        let boxes: Vec<_> = nodes.iter().map(|node| node.bounds).collect();
        let glued = (0..boxes.len())
            .flat_map(|a| (a + 1..boxes.len()).map(move |b| (a, b)))
            .filter(|(a, b)| {
                let (a, b) = (boxes[*a], boxes[*b]);
                let level = ((a.y + a.h / 2.0) - (b.y + b.h / 2.0)).abs() < 0.35 * a.h.min(b.h);
                let gap = (a.x - b.x - b.w).max(b.x - a.x - a.w);
                level && gap < 0.25 * size
            })
            .count();
        done += 1;
        let peak = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
        let peak = peak.lines().find_map(|line| line.strip_prefix("VmHWM:")).unwrap_or("0 kB");
        let peak: u64 = peak.trim().trim_end_matches(" kB").parse().unwrap_or(0);
        println!(
            "{}",
            serde_json::json!({ "smiles": smiles, "numeros": nodes.len(), "pisan": onto,
                "entre_si": each_other, "confusos": confused, "lejos": far, "ms": ms, "pegados": glued,
                "distancias": apart, "holguras": air, "reparto": ratios.iter().copied().fold(0.0, f64::max), "repartos": ratios, "tras_enlace": behind, "pico_kb": peak, "quien": who })
        );
    }
}
