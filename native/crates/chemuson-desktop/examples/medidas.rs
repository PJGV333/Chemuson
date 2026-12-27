//! Medidas de la aplicación nativa, con las mismas estructuras y operaciones
//! que `tools/benchmark_python_baseline.py` usó para la versión en Python.
//!
//!   cargo run --release -p chemuson-desktop --example medidas -- [salida.json]
//!
//! Trabaja sin ventana, con la misma lógica y el mismo pintado que la ventana
//! real. Los tiempos sólo valen comparados en la misma máquina.

use std::time::{Duration, Instant};

use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use egui::vec2;
use serde_json::{json, Value};

const PEPTIDE: &str = "N[C@@H](Cc1ccccc1)C(=O)";

fn cases() -> Vec<(String, String)> {
    let mut all = vec![
        ("láctico", "C[C@@H](C(=O)O)O".to_owned()),
        (
            "colesterol",
            "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C".to_owned(),
        ),
        ("morfina", "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O".to_owned()),
    ];
    all.push(("100 átomos", PEPTIDE.repeat(9) + "O"));
    all.push(("500 átomos", PEPTIDE.repeat(45) + "O"));
    all.push(("900 átomos", PEPTIDE.repeat(83) + "O"));
    all.into_iter().map(|(name, smiles)| (name.to_owned(), smiles)).collect()
}

struct Bench {
    h: Harness,
    folder: std::path::PathBuf,
}

impl Bench {
    fn new() -> Bench {
        let folder = std::env::temp_dir().join(format!("chemuson-medidas-{}", std::process::id()));
        let _ = std::fs::create_dir_all(&folder);
        let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
        app.jobs.service = chemuson_chemistry::Service::new(
            std::env::current_exe().unwrap_or_default(),
            vec![chemuson_chemistry::worker::ARGUMENT.to_owned()],
        );
        Bench { h: Harness::new(app, 1600.0, 900.0, 1.0), folder }
    }

    fn settle(&mut self) {
        for _ in 0..3 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn insert(&mut self, smiles: &str) {
        self.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn atoms(&self) -> usize {
        self.h.app.tab().map_or(0, |tab| tab.editor.document.graph().atoms().count())
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }
}

/// Mediana en milisegundos de repetir una operación.
fn median(mut once: impl FnMut(), budget: Duration, most: usize) -> f64 {
    let mut times = Vec::new();
    let begin = Instant::now();
    while times.len() < 3 || (begin.elapsed() < budget && times.len() < most) {
        let start = Instant::now();
        once();
        times.push(start.elapsed().as_secs_f64() * 1000.0);
    }
    times.sort_by(f64::total_cmp);
    times[times.len() / 2]
}

fn rss_mib() -> f64 {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    status
        .lines()
        .find_map(|line| line.strip_prefix("VmRSS:"))
        .and_then(|value| value.trim().split_whitespace().next()?.parse::<f64>().ok())
        .unwrap_or(0.0)
        / 1024.0
}

fn helper_rss_mib(pids: &[u32]) -> f64 {
    pids.iter()
        .filter_map(|pid| std::fs::read_to_string(format!("/proc/{pid}/status")).ok())
        .filter_map(|status| {
            let line = status.lines().find(|line| line.starts_with("VmRSS:"))?;
            line.split_whitespace().nth(1)?.parse::<f64>().ok()
        })
        .sum::<f64>()
        / 1024.0
}

fn case(name: &str, smiles: &str) -> Value {
    let mut b = Bench::new();
    let budget = Duration::from_millis(500);
    let mut result = serde_json::Map::new();

    let insert = median(
        || {
            b.insert(smiles);
            b.h.key("Ctrl+Z");
            b.settle();
        },
        budget,
        9,
    );
    b.insert(smiles);
    let size = b.atoms();
    result.insert("insertar".into(), json!(insert));
    result.insert("átomos".into(), json!(size));

    result.insert("repintar la vista".into(), json!(median(|| b.h.frame(), budget, 60)));

    // Selección: con el lazo sobre toda la hoja y con Ctrl+A.
    let lazo = median(
        || {
            b.h.key("Escape");
            let from = b.h.at(0.0, 0.0);
            let to = b.h.at(2000.0, 2000.0);
            b.h.drag(&[from, to]);
        },
        budget,
        9,
    );
    result.insert("lazo sobre todo".into(), json!(lazo));
    result.insert("seleccionar todo".into(), json!(median(|| b.h.key("Ctrl+A"), budget, 30)));

    b.h.key("Ctrl+A");
    result.insert("copiar".into(), json!(median(|| b.h.key("Ctrl+C"), budget, 9)));
    b.h.key("Ctrl+C");
    result.insert(
        "pegar".into(),
        json!(median(
            || {
                b.h.key("Ctrl+V");
                b.h.key("Ctrl+Z");
                b.settle();
            },
            budget,
            9,
        )),
    );
    b.h.key("Ctrl+A");
    result.insert(
        "duplicar".into(),
        json!(median(
            || {
                b.h.key("Ctrl+D");
                b.h.key("Ctrl+Z");
                b.settle();
            },
            budget,
            9,
        )),
    );

    // Mover todo lo seleccionado, arrastrando como lo haría una persona.
    b.h.key("Ctrl+A");
    let first = {
        let tab = b.h.app.tab().unwrap();
        let atom = tab.editor.document.graph().atoms().next().unwrap();
        (atom.x, atom.y)
    };
    let grab = b.h.at(first.0, first.1);
    let mover = median(
        || {
            b.h.drag(&[grab, grab + vec2(12.0, 12.0), grab]);
        },
        budget,
        9,
    );
    result.insert("mover todo".into(), json!(mover));

    b.h.key("Ctrl+A");
    result.insert(
        "rotar 90°".into(),
        json!(median(
            || {
                b.run("arrange.left_90");
                b.h.key("Ctrl+Z");
                b.settle();
            },
            budget,
            7,
        )),
    );

    b.h.key("Ctrl+A");
    result.insert(
        "Clean 2D".into(),
        json!(median(
            || {
                b.run("structure.clean");
                b.h.key("Ctrl+Z");
                b.settle();
            },
            Duration::from_secs(4),
            5,
        )),
    );

    // Guardar, cerrar y volver a abrir el mismo documento.
    let file = b.folder.join("medida.cmsn");
    b.h.app.tab_mut().unwrap().path = Some(file.clone());
    result.insert(
        "guardar".into(),
        json!(median(
            || {
                b.h.key("Ctrl+S");
                b.settle();
            },
            budget,
            9,
        )),
    );
    result.insert(
        "abrir".into(),
        json!(median(
            || {
                b.h.app.open_path(&file);
                b.settle();
                b.run("tab.close");
            },
            Duration::from_secs(2),
            7,
        )),
    );

    // Cambiar de documento con dos abiertos.
    b.h.app.open_path(&file);
    b.settle();
    result.insert(
        "cambiar de documento".into(),
        json!(median(
            || {
                b.run("tab.next");
                b.h.frame();
            },
            budget,
            30,
        )),
    );

    result.insert("memoria RSS (MiB)".into(), json!((rss_mib() * 10.0).round() / 10.0));
    let helpers = b.h.app.jobs.service.waiting();
    result
        .insert("memoria del servicio (MiB)".into(), json!((helper_rss_mib(&helpers) * 10.0).round() / 10.0));
    let worst = b.h.times.iter().copied().max().unwrap_or_default();
    result.insert("fotograma más lento (ms)".into(), json!((worst.as_secs_f64() * 10_000.0).round() / 10.0));
    let _ = std::fs::remove_dir_all(&b.folder);
    eprintln!("  {name}: {size} átomos");
    Value::Object(result)
}

/// Abrir y cerrar documentos muchas veces, mirando si la memoria crece.
fn repeated_opening(smiles: &str) -> Value {
    let mut b = Bench::new();
    let mut result = serde_json::Map::new();
    result.insert("ventana vacía".into(), json!((rss_mib() * 10.0).round() / 10.0));
    for cycle in 1..=50 {
        b.h.app.new_tab();
        b.insert(smiles);
        b.h.app.tab_mut().unwrap().editor.document.mark_saved();
        b.run("tab.close");
        if [1, 5, 10, 25, 50].contains(&cycle) {
            result.insert(
                format!("tras {cycle} aperturas y cierres"),
                json!((rss_mib() * 10.0).round() / 10.0),
            );
        }
    }
    let _ = std::fs::remove_dir_all(&b.folder);
    Value::Object(result)
}

fn main() {
    let start = Instant::now();
    let mut b = Bench::new();
    b.settle();
    let ready = start.elapsed().as_secs_f64() * 1000.0;
    let empty = rss_mib();
    let _ = std::fs::remove_dir_all(&b.folder);
    drop(b);

    let mut cases_out = serde_json::Map::new();
    for (name, smiles) in cases() {
        cases_out.insert(name.clone(), case(&name, &smiles));
    }
    let all = json!({
        "arranque": {
            "lista para editar (ms)": (ready * 10.0).round() / 10.0,
            "ventana vacía RSS (MiB)": (empty * 10.0).round() / 10.0,
        },
        "aperturas y cierres": repeated_opening("C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"),
        "casos": cases_out,
        "duración_s": (start.elapsed().as_secs_f64() * 10.0).round() / 10.0,
    });
    let text = serde_json::to_string_pretty(&all).unwrap_or_default();
    match std::env::args().nth(1) {
        Some(path) => {
            std::fs::write(&path, &text).expect("escribir");
            eprintln!("medidas en {path}");
        }
        None => println!("{text}"),
    }
}
