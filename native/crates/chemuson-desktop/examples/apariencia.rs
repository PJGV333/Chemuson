//! `apariencia <carpeta>` — los cuatro perfiles de dibujo sobre la misma
//! molécula, y la ventana de preferencias con la muestra en vivo.
use chemuson_chemistry::{formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_desktop::prefs::Pen;
use chemuson_document::{Document, Point};

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == worker::ARGUMENT) {
        return worker::serve();
    }
    let out = std::env::args().nth(1).expect("carpeta de salida");
    std::fs::create_dir_all(&out).expect("carpeta");
    let service = Service::of_this_program().expect("el servicio");

    // La misma molécula con cada perfil, en PNG.
    let graph = formats::from_smiles(&service, "C[C@H](O)c1ccc(cc1)C(=O)OC").expect("se lee");
    for (pen, file) in [
        (Pen::Classic, "clasico.png"),
        (Pen::Publication, "publicacion.png"),
        (Pen::Teaching, "docencia.png"),
    ] {
        chemuson_render::use_style(pen.style(&Default::default()));
        let mut document = Document::new();
        let mut ids = Vec::new();
        for atom in graph.atoms() {
            let mut copy = atom.clone();
            copy.x += 120.0;
            copy.y += 90.0;
            ids.push((atom.id, document.add_atom(copy)));
        }
        let find = |old: i64| ids.iter().find(|(o, _)| *o == old).map(|(_, new)| *new);
        for bond in graph.bonds() {
            let (Some(a), Some(b)) = (find(bond.a1_id), find(bond.a2_id)) else { continue };
            let mut copy = bond.clone();
            copy.a1_id = a;
            copy.a2_id = b;
            document.add_bond(copy);
        }
        let scene = chemuson_render::build(&document);
        let area = scene.bounds().expect("algo ocupa").grown(16.0);
        let pixmap = chemuson_render::png::image(&scene, area, 2.0, Some(chemuson_render::Color::WHITE))
            .expect("la imagen");
        let png = chemuson_render::png::encode(&pixmap, 2.0).expect("el png");
        let path = format!("{out}/{file}");
        std::fs::write(&path, png).expect("escribir");
        println!("{path} — {}", pen.name());
    }
    chemuson_render::use_style(chemuson_render::CLASSIC);

    // Los tres remates y las tres uniones, en grande y sobre una línea
    // quebrada, que es donde se ven: el remate es el final del trazo y la
    // unión es el vértice.
    {
        use chemuson_render::scene::{Cap, Join, Node, ObjectRef, Prim, Scene};
        let mut nodes = Vec::new();
        let (mut x, mut y) = (60.0, 60.0);
        for (cap, join) in [
            (Cap::Round, Join::Round),
            (Cap::Butt, Join::Round),
            (Cap::Square, Join::Round),
            (Cap::Round, Join::Bevel),
            (Cap::Round, Join::Miter),
            (Cap::Butt, Join::Miter),
        ] {
            let bend = chemuson_render::scene::polyline(&[
                Point::new(x, y + 60.0),
                Point::new(x + 55.0, y),
                Point::new(x + 110.0, y + 60.0),
            ]);
            let prims = vec![Prim::Stroke {
                path: bend,
                width: 18.0,
                color: chemuson_render::Color::BLACK,
                cap,
                join,
                dash: Vec::new(),
            }];
            nodes.push(Node::new(ObjectRef::Annotation(nodes.len() as u64), 0.0, 1.0, prims));
            x += 150.0;
            if x > 500.0 {
                x = 60.0;
                y += 140.0;
            }
        }
        let scene = Scene { nodes };
        let area = scene.bounds().expect("algo ocupa").grown(20.0);
        let pixmap = chemuson_render::png::image(&scene, area, 2.0, Some(chemuson_render::Color::WHITE))
            .expect("la imagen");
        let path = format!("{out}/remates-y-uniones.png");
        std::fs::write(&path, chemuson_render::png::encode(&pixmap, 2.0).expect("png")).expect("escribir");
        std::fs::write(
            format!("{out}/remates-y-uniones.svg"),
            chemuson_render::svg::write(&scene, area, None),
        )
        .expect("escribir");
        println!("{path} — redondo, plano, cuadrado · redondeada, biselada, angular");
    }

    // Y la ventana donde se elige, con la muestra.
    let folder = std::env::temp_dir().join(format!("chemuson-apariencia-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    let own = std::env::current_exe().expect("ejecutable");
    let real = own.with_file_name("../chemuson-desktop");
    app.jobs.service =
        Service::new(if real.exists() { real } else { own }, vec![worker::ARGUMENT.to_owned()]);
    let mut h = Harness::new(app, 1100.0, 900.0, 1.0);
    h.app.prefs.pen = Pen::Custom;
    h.app.apply_pen();
    h.app.dialog = Some(chemuson_desktop::dialogs::Dialog::Preferences);
    for _ in 0..10 {
        h.frame();
        h.app.wait_for_jobs();
    }
    h.settle();
    let path = format!("{out}/preferencias.png");
    std::fs::write(&path, h.png()).expect("escribir");
    println!("{path}");
    let _ = std::fs::remove_dir_all(&folder);
}
