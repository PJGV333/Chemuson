//! Medidas de la aplicación nativa, con las mismas estructuras y operaciones
//! que `tools/benchmark_python_baseline.py` usó para la versión en Python.
//!
//!   cargo run --release -p chemuson-desktop --example medidas -- salida.json [caso …]
//!
//! Trabaja sin ventana, con la misma lógica y el mismo pintado que la ventana
//! real. Los tiempos sólo valen comparados en la misma máquina.
//!
//! Cada operación se cronometra aparte de lo que hace falta para prepararla y
//! para restablecer el documento, y se comprueba que de verdad ocurrió: una
//! operación que no cambió nada detiene la medida en lugar de dar un número
//! bonito. Las que calculan en segundo plano se miden dos veces: lo que tarda
//! la ventana en responder y lo que tarda el cálculo en terminar.

use std::cell::{Cell, RefCell};
use std::path::PathBuf;
use std::time::{Duration, Instant};

use chemuson_desktop::app::App;
use chemuson_desktop::commands::Need;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_editor::Tool;
use egui::vec2;
use serde_json::{json, Map, Value};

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

/// Quién atiende los cálculos: el programa de verdad, compilado al lado, y si
/// no está, este mismo ejecutable, que también sabe servir.
fn service_program() -> PathBuf {
    let own = std::env::current_exe().expect("ejecutable");
    let real = own.with_file_name("../chemuson-desktop");
    if real.exists() {
        real
    } else {
        own
    }
}

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Bench {
    fn new() -> Bench {
        let (app, folder) = Bench::app();
        Bench { h: Harness::new(app, 1600.0, 900.0, 1.0), folder }
    }

    /// La aplicación sin ventana todavía, para cronometrar el arranque.
    fn app() -> (App, PathBuf) {
        let folder = std::env::temp_dir().join(format!("chemuson-medidas-{}", std::process::id()));
        let _ = std::fs::create_dir_all(&folder);
        let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
        app.jobs.service = chemuson_chemistry::Service::new(
            service_program(),
            vec![chemuson_chemistry::worker::ARGUMENT.to_owned()],
        );
        (app, folder)
    }

    fn settle(&mut self) {
        for _ in 0..3 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn atoms(&self) -> usize {
        self.h.app.tab().map_or(0, |tab| tab.editor.document.graph().atoms().len())
    }

    fn bonds(&self) -> usize {
        self.h.app.tab().map_or(0, |tab| tab.editor.document.graph().bonds().len())
    }

    fn chosen(&self) -> usize {
        self.h.app.tab().map_or(0, |tab| tab.editor.selection.atoms.len())
    }

    fn places(&self) -> Vec<(f64, f64)> {
        self.h
            .app
            .tab()
            .map(|tab| tab.editor.document.graph().atoms().map(|a| (a.x, a.y)).collect())
            .unwrap_or_default()
    }

    /// Rectángulo que ocupa el dibujo, en coordenadas del documento.
    fn extent(&self) -> (f64, f64, f64, f64) {
        let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
        for (x, y) in self.places() {
            x0 = x0.min(x);
            y0 = y0.min(y);
            x1 = x1.max(x);
            y1 = y1.max(y);
        }
        (x0, y0, x1, y1)
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
    }

    /// Una orden y además lo que haga falta para verla y para terminarla.
    fn finish(&mut self, id: &str) {
        self.run(id);
        self.h.frame();
        self.h.app.wait_for_jobs();
        self.h.frame();
    }

    fn insert(&mut self, smiles: &str) {
        self.h.app.insert_structure(smiles.as_bytes().to_vec(), |_, error| panic!("{error}"));
        self.settle();
    }

    fn tool(&mut self, tool: Tool) {
        self.h.app.editor(|e| e.set_tool(tool));
        self.h.frame();
    }

    /// Estira el dibujo siempre de la misma forma, para que Clean 2D tenga
    /// algo que arreglar y todas las repeticiones midan lo mismo: limpiar un
    /// dibujo ya limpio no mide la limpieza. Es un estirado, no un desorden
    /// al azar, porque no debe cambiar ninguna configuración: conserva el
    /// sentido de giro, y así Clean 2D no se niega a redibujar por no poder
    /// conservar la estereoquímica.
    fn scatter(&mut self, from: &[(f64, f64)]) {
        let n = from.len().max(1) as f64;
        let cx = from.iter().map(|(x, _)| x).sum::<f64>() / n;
        let cy = from.iter().map(|(_, y)| y).sum::<f64>() / n;
        let places: Vec<(chemuson_document::AtomId, f64, f64)> = self
            .h
            .app
            .tab()
            .expect("hay documento")
            .editor
            .document
            .graph()
            .atoms()
            .zip(from)
            .map(|(a, (x, y))| (a.id, cx + (x - cx) * 1.25, cy + (y - cy) * 0.8))
            .collect();
        self.h.app.tab_mut().expect("hay documento").editor.document.amend(|document| {
            for (id, x, y) in &places {
                document.move_atom(*id, *x, *y);
            }
        });
        // Mover átomos hace que se vuelva a derivar la estereoquímica, y ese
        // trabajo, si llega tarde, descarta la limpieza por haber cambiado el
        // dibujo mientras se limpiaba. Se deja terminar antes de cronometrar.
        self.settle();
    }

    fn deselect(&mut self) {
        self.h.app.editor(|e| e.select(Default::default()));
        self.h.frame();
    }

    /// Lo que la aplicación tenga que decir si algo salió mal.
    fn complaint(&self) -> Option<String> {
        self.h.app.toast.as_ref().filter(|toast| toast.error).map(|toast| toast.text.clone())
    }

    fn says(&self) -> Option<String> {
        self.h.app.toast.as_ref().map(|toast| toast.text.clone())
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn round(value: f64) -> f64 {
    (value * 100.0).round() / 100.0
}

/// Mediana, extremos y, con bastantes muestras, el percentil 95.
fn stat(mut times: Vec<f64>) -> Value {
    times.sort_by(f64::total_cmp);
    let n = times.len();
    let pick = |q: f64| times[((n - 1) as f64 * q).round() as usize];
    let mut out = Map::new();
    out.insert("repeticiones".into(), json!(n));
    out.insert("mediana (ms)".into(), json!(round(pick(0.5))));
    out.insert("mín (ms)".into(), json!(round(times[0])));
    out.insert("máx (ms)".into(), json!(round(times[n - 1])));
    if n >= 20 {
        out.insert("p95 (ms)".into(), json!(round(pick(0.95))));
    }
    Value::Object(out)
}

/// Cronometra sólo `act`: ni preparar ni restablecer cuentan. Si `check` dice
/// que la operación no hizo nada, o la aplicación se queja, la medida se para.
#[allow(clippy::too_many_arguments)]
fn gauge(
    b: &mut Bench,
    what: &str,
    budget: Duration,
    most: usize,
    mut prepare: impl FnMut(&mut Bench),
    mut act: impl FnMut(&mut Bench),
    mut check: impl FnMut(&mut Bench) -> Result<(), String>,
    mut restore: impl FnMut(&mut Bench),
) -> Value {
    let mut times = Vec::new();
    let begin = Instant::now();
    while times.len() < 3 || (begin.elapsed() < budget && times.len() < most) {
        prepare(b);
        b.h.app.toast = None;
        let start = Instant::now();
        act(b);
        let elapsed = start.elapsed().as_secs_f64() * 1000.0;
        if let Err(why) = check(b) {
            panic!("«{what}» no hizo lo que debía: {why}");
        }
        if let Some(bad) = b.complaint() {
            panic!("«{what}» acabó en un aviso de error: {bad}");
        }
        times.push(elapsed);
        restore(b);
    }
    stat(times)
}

/// Igual, pero exigiendo además que la orden estuviera disponible.
fn gauge_command(
    b: &mut Bench,
    id: &'static str,
    budget: Duration,
    most: usize,
    prepare: impl FnMut(&mut Bench),
    check: impl FnMut(&mut Bench) -> Result<(), String>,
    restore: impl FnMut(&mut Bench),
) -> Value {
    let need = chemuson_desktop::commands::find(id).need;
    gauge(
        b,
        id,
        budget,
        most,
        prepare,
        move |b| {
            assert!(b.h.app.can(need), "la orden {id} estaba deshabilitada");
            b.run(id);
        },
        check,
        restore,
    )
}

/// Como `gauge_command`, pero cronometrando también la espera del cálculo en
/// segundo plano y el fotograma que lo muestra.
fn gauge_until(
    b: &mut Bench,
    id: &'static str,
    budget: Duration,
    most: usize,
    prepare: impl FnMut(&mut Bench),
    check: impl FnMut(&mut Bench) -> Result<(), String>,
    restore: impl FnMut(&mut Bench),
) -> Value {
    let need = chemuson_desktop::commands::find(id).need;
    gauge(
        b,
        id,
        budget,
        most,
        prepare,
        move |b| {
            assert!(b.h.app.can(need), "la orden {id} estaba deshabilitada");
            b.run(id);
            b.h.app.wait_for_jobs();
            b.h.frame();
        },
        check,
        restore,
    )
}

fn kb(path: &str, field: &str) -> f64 {
    std::fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .find(|line| line.starts_with(field))
        .and_then(|line| line.split_whitespace().nth(1)?.parse::<f64>().ok())
        .unwrap_or(0.0)
        / 1024.0
}

fn rss_mib() -> f64 {
    kb("/proc/self/status", "VmRSS:")
}

fn peak_mib() -> f64 {
    kb("/proc/self/status", "VmHWM:")
}

fn pss_mib() -> f64 {
    kb("/proc/self/smaps_rollup", "Pss:")
}

fn helpers_mib(pids: &[u32], field: &str, file: &str) -> f64 {
    pids.iter().map(|pid| kb(&format!("/proc/{pid}/{file}"), field)).sum()
}

/// Los procesos que cuelgan de este, por si queda alguno suelto.
fn children() -> Vec<u32> {
    let mut found = Vec::new();
    let own = std::process::id();
    let Ok(entries) = std::fs::read_dir("/proc") else { return found };
    for entry in entries.flatten() {
        let name = entry.file_name();
        let Some(pid) = name.to_str().and_then(|n| n.parse::<u32>().ok()) else { continue };
        let status = std::fs::read_to_string(format!("/proc/{pid}/status")).unwrap_or_default();
        let parent = status
            .lines()
            .find_map(|line| line.strip_prefix("PPid:"))
            .and_then(|v| v.trim().parse::<u32>().ok());
        if parent == Some(own) {
            found.push(pid);
        }
    }
    found
}

/// Lo que tarda la aplicación en estar en marcha, repetido varias veces.
fn startup() -> Value {
    let (mut make, mut window, mut editable, mut chemistry) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut empty = 0.0;
    for _ in 0..5 {
        let start = Instant::now();
        let (app, folder) = Bench::app();
        make.push(start.elapsed().as_secs_f64() * 1000.0);
        let begin = Instant::now();
        let mut b = Bench { h: Harness::new(app, 1600.0, 900.0, 1.0), folder };
        window.push(begin.elapsed().as_secs_f64() * 1000.0);
        assert!(b.h.app.can(Need::Sheet), "no había hoja donde dibujar");
        editable.push(start.elapsed().as_secs_f64() * 1000.0);
        // La primera, cuando todavía no se ha creado nada más en el proceso.
        if empty == 0.0 {
            empty = rss_mib();
        }
        // Primera petición química: incluye arrancar el proceso auxiliar.
        let begin = Instant::now();
        b.insert("C");
        chemistry.push(begin.elapsed().as_secs_f64() * 1000.0);
        assert_eq!(b.atoms(), 1, "el servicio químico no dibujó nada");
    }
    json!({
        "crear la aplicación": stat(make),
        "primera ventana dibujada": stat(window),
        "lista para editar": stat(editable),
        "primera respuesta del servicio químico": stat(chemistry),
        "ventana vacía RSS (MiB)": round(empty),
    })
}

fn case(name: &str, smiles: &str) -> Value {
    let mut b = Bench::new();
    let quick = Duration::from_millis(600);
    let slow = Duration::from_secs(6);
    let mut out = Map::new();

    // Insertar, con la química incluida.
    let before = Cell::new(0usize);
    out.insert(
        "insertar".into(),
        gauge(
            &mut b,
            "insertar",
            quick,
            9,
            |b| before.set(b.atoms()),
            |b| b.insert(smiles),
            |b| match b.atoms() > before.get() {
                true => Ok(()),
                false => Err("no apareció ningún átomo".into()),
            },
            |b| {
                b.finish("edit.undo");
                b.settle();
            },
        ),
    );

    b.insert(smiles);
    let (size, links) = (b.atoms(), b.bonds());
    out.insert("átomos".into(), json!(size));
    out.insert("enlaces".into(), json!(links));
    assert!(size > 0 && links > 0, "{name} no llegó a dibujarse");

    // Repintar: lo que cuesta un fotograma con ese dibujo delante.
    let painted = Cell::new(0usize);
    out.insert(
        "repintar la vista".into(),
        gauge(
            &mut b,
            "repintar",
            quick,
            120,
            |b| painted.set(b.h.times.len()),
            |b| b.h.frame(),
            |b| match b.h.times.len() > painted.get() {
                true => Ok(()),
                false => Err("no se pintó nada".into()),
            },
            |_| {},
        ),
    );

    // Seleccionar todo con la orden, y con el lazo encerrando el dibujo.
    out.insert(
        "seleccionar todo".into(),
        gauge_command(
            &mut b,
            "edit.select_all",
            quick,
            60,
            |b| b.deselect(),
            |b| match b.chosen() == size {
                true => Ok(()),
                false => Err(format!("quedaron {} de {size} átomos", b.chosen())),
            },
            |b| b.deselect(),
        ),
    );

    let (x0, y0, x1, y1) = b.extent();
    let corners: Vec<egui::Pos2> = [
        (x0 - 40.0, y0 - 40.0),
        (x1 + 40.0, y0 - 40.0),
        (x1 + 40.0, y1 + 40.0),
        (x0 - 40.0, y1 + 40.0),
        (x0 - 40.0, y0 - 40.0),
    ]
    .iter()
    .map(|(x, y)| b.h.at(*x, *y))
    .collect();
    b.tool(Tool::Lasso);
    let frames = Cell::new(0usize);
    out.insert(
        "seleccionar con el lazo".into(),
        gauge(
            &mut b,
            "lazo",
            quick,
            20,
            |b| {
                b.deselect();
                painted.set(b.h.times.len());
            },
            |b| b.h.drag(&corners),
            |b| {
                frames.set(b.h.times.len() - painted.get());
                match b.chosen() == size {
                    true => Ok(()),
                    false => Err(format!("el lazo cogió {} de {size} átomos", b.chosen())),
                }
            },
            |b| b.deselect(),
        ),
    );
    out.insert("fotogramas del gesto del lazo".into(), json!(frames.get()));
    b.tool(Tool::Select);

    // Copiar: sólo dentro de ChemUSON, sin tocar el portapapeles del sistema.
    out.insert(
        "copiar".into(),
        gauge_command(
            &mut b,
            "edit.copy",
            quick,
            30,
            |b| {
                b.h.app.forget_clip();
                b.run("edit.select_all");
            },
            |b| match b.h.app.clip_atoms() == size {
                true => Ok(()),
                false => Err(format!("se copiaron {} de {size} átomos", b.h.app.clip_atoms())),
            },
            |_| {},
        ),
    );

    b.run("edit.select_all");
    b.run("edit.copy");
    out.insert(
        "pegar".into(),
        gauge_command(
            &mut b,
            "edit.paste",
            quick,
            12,
            |b| before.set(b.atoms()),
            |b| match b.atoms() == before.get() + size {
                true => Ok(()),
                false => Err(format!("aparecieron {} átomos", b.atoms() - before.get())),
            },
            |b| {
                b.finish("edit.undo");
                b.settle();
            },
        ),
    );

    out.insert(
        "duplicar".into(),
        gauge_command(
            &mut b,
            "edit.duplicate",
            quick,
            12,
            |b| {
                b.run("edit.select_all");
                before.set(b.atoms());
            },
            |b| match b.atoms() == before.get() + size {
                true => Ok(()),
                false => Err(format!("aparecieron {} átomos", b.atoms() - before.get())),
            },
            |b| {
                b.finish("edit.undo");
                b.settle();
            },
        ),
    );

    // Mover: arrastrando la selección como lo haría una persona.
    b.run("edit.select_all");
    let (ax, ay) = b.places()[0];
    let grab = b.h.at(ax, ay);
    let path = [grab, grab + vec2(14.0, 14.0), grab + vec2(28.0, 28.0)];
    let was = RefCell::new(Vec::new());
    out.insert(
        "mover la selección".into(),
        gauge(
            &mut b,
            "mover",
            quick,
            12,
            |b| {
                b.run("edit.select_all");
                *was.borrow_mut() = b.places();
                painted.set(b.h.times.len());
            },
            |b| b.h.drag(&path),
            |b| {
                frames.set(b.h.times.len() - painted.get());
                match b.places() != *was.borrow() {
                    true => Ok(()),
                    false => Err("nada se movió".into()),
                }
            },
            |b| {
                b.finish("edit.undo");
                b.settle();
            },
        ),
    );

    out.insert("fotogramas del gesto de arrastre".into(), json!(frames.get()));
    out.insert(
        "rotar 90°".into(),
        gauge_command(
            &mut b,
            "arrange.left_90",
            quick,
            12,
            |b| {
                b.run("edit.select_all");
                *was.borrow_mut() = b.places();
            },
            |b| match b.places() != *was.borrow() {
                true => Ok(()),
                false => Err("el dibujo no giró".into()),
            },
            |b| {
                b.finish("edit.undo");
                b.settle();
            },
        ),
    );

    // Clean 2D calcula fuera de la ventana: se mide responder y terminar.
    let tidy = b.places();
    out.insert(
        "Clean 2D (responder)".into(),
        gauge_command(
            &mut b,
            "structure.clean",
            slow,
            5,
            |b| {
                b.scatter(&tidy);
                b.run("edit.select_all");
                *was.borrow_mut() = b.places();
            },
            |b| match b.h.app.jobs.running.is_empty() {
                false => Ok(()),
                true => Err(format!("no se puso a calcular; dijo {:?}", b.says())),
            },
            |b| {
                b.h.app.wait_for_jobs();
                b.settle();
                assert!(b.places() != *was.borrow(), "Clean 2D no movió nada; dijo {:?}", b.says());
            },
        ),
    );
    out.insert(
        "Clean 2D (terminar)".into(),
        gauge_until(
            &mut b,
            "structure.clean",
            slow,
            5,
            |b| {
                b.scatter(&tidy);
                b.run("edit.select_all");
                *was.borrow_mut() = b.places();
            },
            |b| match b.places() != *was.borrow() {
                true => Ok(()),
                false => Err(format!("no cambió el dibujo; dijo {:?}", b.says())),
            },
            |b| b.settle(),
        ),
    );

    // Deshacer y rehacer, cada uno por su lado.
    out.insert(
        "deshacer".into(),
        gauge_command(
            &mut b,
            "edit.undo",
            quick,
            12,
            |b| {
                b.run("edit.select_all");
                b.run("edit.duplicate");
                before.set(b.atoms());
                assert!(b.h.app.can(Need::Undo), "no había nada que deshacer");
            },
            |b| match b.atoms() < before.get() {
                true => Ok(()),
                false => Err("el documento no volvió atrás".into()),
            },
            |_| {},
        ),
    );
    out.insert(
        "rehacer".into(),
        gauge_command(
            &mut b,
            "edit.redo",
            quick,
            12,
            |b| {
                b.run("edit.select_all");
                b.run("edit.duplicate");
                b.run("edit.undo");
                before.set(b.atoms());
                assert!(b.h.app.can(Need::Redo), "no había nada que rehacer");
            },
            |b| match b.atoms() > before.get() {
                true => Ok(()),
                false => Err("el documento no volvió adelante".into()),
            },
            |b| {
                b.finish("edit.undo");
            },
        ),
    );

    // Guardar y abrir el mismo documento.
    let file = b.folder.join("medida.cmsn");
    b.h.app.tab_mut().expect("hay documento").path = Some(file.clone());
    out.insert(
        "guardar".into(),
        gauge_command(
            &mut b,
            "file.save",
            quick,
            12,
            |_| {
                let _ = std::fs::remove_file(&file);
            },
            |b| {
                let written = std::fs::metadata(&file).map(|m| m.len()).unwrap_or(0);
                match written > 0 && !b.h.app.tab().expect("hay documento").is_modified() {
                    true => Ok(()),
                    false => Err(format!("el archivo quedó en {written} bytes")),
                }
            },
            |_| {},
        ),
    );

    // Se abre una copia: el mismo archivo ya abierto sólo cambiaría de pestaña.
    let other = b.folder.join("copia.cmsn");
    std::fs::copy(&file, &other).expect("copiar el documento");
    let tabs = Cell::new(0usize);
    out.insert(
        "abrir".into(),
        gauge(
            &mut b,
            "abrir",
            slow,
            7,
            |b| tabs.set(b.h.app.tabs.len()),
            |b| b.h.app.open_path(&other),
            |b| match b.h.app.tabs.len() == tabs.get() + 1 && b.atoms() == size {
                true => Ok(()),
                false => Err(format!("se abrió con {} átomos de {size}", b.atoms())),
            },
            |b| {
                b.h.app.wait_for_jobs();
                b.settle();
                b.finish("tab.close");
            },
        ),
    );

    // Con dos documentos abiertos: pasar de uno a otro y cerrar.
    b.h.app.open_path(&other);
    b.settle();
    let which = Cell::new(0usize);
    out.insert(
        "cambiar de documento".into(),
        gauge_command(
            &mut b,
            "tab.next",
            quick,
            60,
            |b| which.set(b.h.app.active),
            |b| match b.h.app.active != which.get() {
                true => Ok(()),
                false => Err("siguió en el mismo documento".into()),
            },
            |b| {
                b.h.frame();
            },
        ),
    );
    out.insert(
        "cerrar documento".into(),
        gauge_command(
            &mut b,
            "tab.close",
            quick,
            12,
            |b| {
                while b.h.app.tabs.len() < 2 {
                    b.h.app.open_path(&other);
                    b.h.app.wait_for_jobs();
                    b.settle();
                }
                tabs.set(b.h.app.tabs.len());
            },
            |b| match b.h.app.tabs.len() == tabs.get() - 1 {
                true => Ok(()),
                false => Err("el documento siguió abierto".into()),
            },
            |_| {},
        ),
    );

    // Memoria con ese dibujo delante, en dos documentos abiertos.
    while b.h.app.tabs.len() < 2 {
        b.h.app.open_path(&other);
        b.h.app.wait_for_jobs();
        b.settle();
    }
    let helpers = b.h.app.jobs.service.waiting();
    out.insert(
        "memoria".into(),
        json!({
            "proceso principal RSS (MiB)": round(rss_mib()),
            "proceso principal PSS (MiB)": round(pss_mib()),
            "máximo del proceso principal (MiB)": round(peak_mib()),
            "procesos químicos": helpers.len(),
            "procesos químicos RSS (MiB)": round(helpers_mib(&helpers, "VmRSS:", "status")),
            "procesos químicos PSS (MiB)": round(helpers_mib(&helpers, "Pss:", "smaps_rollup")),
            "total RSS (MiB)": round(rss_mib() + helpers_mib(&helpers, "VmRSS:", "status")),
            "total PSS (MiB)": round(pss_mib() + helpers_mib(&helpers, "Pss:", "smaps_rollup")),
        }),
    );
    while b.h.app.tabs.len() > 1 {
        b.h.app.tab_mut().expect("hay documento").editor.document.mark_saved();
        b.finish("tab.close");
    }
    b.h.app.tab_mut().expect("hay documento").editor.document.mark_saved();
    b.settle();
    out.insert("memoria tras cerrar (MiB)".into(), json!(round(rss_mib())));

    let worst = b.h.times.iter().copied().max().unwrap_or_default();
    out.insert("fotograma más lento (ms)".into(), json!(round(worst.as_secs_f64() * 1000.0)));
    eprintln!("  {name}: {size} átomos, {links} enlaces");
    Value::Object(out)
}

/// Lo que cuesta cada formato del portapapeles, de verdad: la oferta se
/// calcula a petición y se guarda, así que cada repetición parte de una
/// oferta nueva. Son los mismos formatos que recibe otra aplicación.
/// Lo que un PNG dice de sí mismo: cuántos píxeles tiene y a cuántos puntos
/// por pulgada se declara. Hace falta para comprobar que los 300 ppp llegan
/// de verdad y no se recortan por el camino.
fn png_facts(data: &[u8]) -> (u32, u32, Option<u32>) {
    let word = |at: usize| u32::from_be_bytes([data[at], data[at + 1], data[at + 2], data[at + 3]]);
    let (width, height) = (word(16), word(20));
    let mut at = 8;
    let mut dpi = None;
    while at + 8 <= data.len() {
        let length = word(at) as usize;
        if &data[at + 4..at + 8] == b"pHYs" && data.get(at + 8 + 8).copied() == Some(1) {
            // Puntos por metro, declarados en el propio archivo.
            let per_meter = word(at + 8);
            dpi = Some((f64::from(per_meter) * 0.0254).round() as u32);
            break;
        }
        at += 12 + length;
    }
    (width, height, dpi)
}

fn clipboard() -> Value {
    let mut b = Bench::new();
    let mut out = Map::new();
    for (name, smiles) in cases().into_iter().filter(|(name, _)| name != "900 átomos") {
        b.h.app.new_tab();
        b.insert(&smiles);
        b.run("edit.select_all");
        b.settle();
        let (atoms, bonds) = (b.atoms(), b.bonds());
        let tab = b.h.app.tab().expect("hay documento");
        let fragment = std::sync::Arc::new(
            chemuson_document::Fragment::capture(&tab.editor.document, &tab.editor.selection)
                .expect("se pudo copiar"),
        );
        let service = b.h.app.jobs.service.clone();
        let make = || chemuson_desktop::clipboard::offer(fragment.clone(), Some(service.clone()));
        let mimes: Vec<&'static str> = make().formats.iter().map(|format| format.mime).collect();
        let mut one = Map::new();
        one.insert("átomos".into(), json!(atoms));
        one.insert("enlaces".into(), json!(bonds));
        one.insert("formatos ofrecidos, en orden".into(), json!(mimes));
        // Publicar la oferta: lo que tarda en quedar disponible para el
        // resto del escritorio. Todavía no se ha generado ningún byte; eso
        // ocurre cuando otro programa pide un formato, y se mide aparte.
        let mut times = Vec::new();
        let begin = Instant::now();
        while times.len() < 5 || (begin.elapsed() < Duration::from_secs(2) && times.len() < 30) {
            let start = Instant::now();
            let offer = make();
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            assert!(!offer.formats.is_empty());
        }
        one.insert("publicar la oferta".into(), stat(times));
        // Copia interna: capturar el fragmento del documento, que es lo
        // único que ocurre al pulsar Ctrl+C.
        let mut times = Vec::new();
        let begin = Instant::now();
        while times.len() < 5 || (begin.elapsed() < Duration::from_secs(2) && times.len() < 30) {
            let tab = b.h.app.tab().expect("hay documento");
            let start = Instant::now();
            let taken = chemuson_document::Fragment::capture(&tab.editor.document, &tab.editor.selection);
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            assert!(taken.is_some());
        }
        one.insert("copia interna".into(), stat(times));
        for mime in &mimes {
            let (mut times, mut size) = (Vec::new(), 0);
            let begin = Instant::now();
            while times.len() < 3 || (begin.elapsed() < Duration::from_secs(3) && times.len() < 12) {
                let offer = make();
                let format = offer.formats.iter().find(|format| format.mime == *mime).expect("el formato");
                let start = Instant::now();
                let data = format.data().map(<[u8]>::len);
                times.push(start.elapsed().as_secs_f64() * 1000.0);
                size = data.unwrap_or(0);
                assert!(size > 0, "{mime} salió vacío");
            }
            let mut entry = stat(times);
            entry["bytes"] = json!(size);
            if *mime == "image/png" {
                let offer = make();
                let format = offer.formats.iter().find(|format| format.mime == *mime).expect("el formato");
                let data = format.data().expect("el PNG");
                let (width, height, dpi) = png_facts(data);
                entry["píxeles"] = json!(format!("{width}×{height}"));
                entry["ppp declarados"] = json!(dpi);
            }
            one.insert((*mime).to_owned(), entry);
        }
        // Pegar de un documento a otro, sin pasar por el portapapeles del
        // sistema: lo que hace ChemUSON consigo mismo.
        b.run("edit.copy");
        b.h.app.new_tab();
        b.settle();
        let before = b.atoms();
        one.insert(
            "pegar en otro documento".into(),
            gauge_command(
                &mut b,
                "edit.paste",
                Duration::from_millis(600),
                12,
                |_| {},
                |b| match b.atoms() > before {
                    true => Ok(()),
                    false => Err("no llegó nada".into()),
                },
                |b| {
                    b.finish("edit.undo");
                    b.settle();
                },
            ),
        );
        // Y el primer fotograma en el que ya se puede seguir trabajando:
        // pegar, y pintar hasta que el documento esté quieto.
        let mut times = Vec::new();
        for _ in 0..5 {
            let before = b.atoms();
            let start = Instant::now();
            b.run("edit.paste");
            while b.atoms() <= before {
                b.h.frame();
            }
            b.h.frame();
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            b.finish("edit.undo");
            b.settle();
        }
        one.insert("primer fotograma editable".into(), stat(times));
        b.h.app.tab_mut().expect("hay documento").editor.document.mark_saved();
        b.finish("tab.close");
        out.insert(name, Value::Object(one));
    }
    Value::Object(out)
}

/// Abrir y cerrar documentos muchas veces, mirando si la memoria crece.
fn repeated_opening(smiles: &str) -> Value {
    let mut b = Bench::new();
    let mut out = Map::new();
    out.insert("ventana vacía".into(), json!(round(rss_mib())));
    for cycle in 1..=50 {
        b.h.app.new_tab();
        b.insert(smiles);
        b.h.app.tab_mut().expect("hay documento").editor.document.mark_saved();
        b.finish("tab.close");
        if [1, 5, 10, 25, 50].contains(&cycle) {
            out.insert(format!("tras {cycle} aperturas y cierres"), json!(round(rss_mib())));
        }
    }
    out.insert("procesos químicos al final".into(), json!(b.h.app.jobs.service.waiting().len()));
    Value::Object(out)
}

fn main() {
    // El mismo ejecutable atiende los cálculos químicos en un proceso aparte,
    // igual que hace `chemuson-desktop`. Sin esto, cada petición química
    // volvería a lanzar el banco de pruebas entero, una y otra vez.
    if std::env::args_os().nth(1).is_some_and(|a| a == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }

    let start = Instant::now();
    let mut arguments = std::env::args().skip(1);
    let output = arguments.next();
    let wanted: Vec<String> = arguments.collect();
    let asked = |name: &str| wanted.is_empty() || wanted.iter().any(|w| w == name);

    // La memoria no vuelve atrás al cerrar un documento, así que medir varias
    // cosas en el mismo proceso contaminaría todas menos la primera: cada
    // medida se pide por su nombre y se lanza en su propio proceso.
    let mut all = Map::new();
    all.insert("programa del servicio".into(), json!(service_program().to_string_lossy()));
    if asked("arranque") {
        all.insert("arranque".into(), startup());
    }
    if asked("aperturas") {
        all.insert(
            "aperturas y cierres".into(),
            repeated_opening(
                "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
            ),
        );
    }
    if asked("portapapeles") {
        all.insert("portapapeles".into(), clipboard());
    }
    let mut cases_out = Map::new();
    for (name, smiles) in cases() {
        if asked(&name) {
            cases_out.insert(name.clone(), case(&name, &smiles));
        }
    }
    if !cases_out.is_empty() {
        all.insert("casos".into(), Value::Object(cases_out));
    }
    all.insert("procesos auxiliares sueltos al terminar".into(), json!(children().len()));
    all.insert("duración_s".into(), json!(round(start.elapsed().as_secs_f64())));
    let all = Value::Object(all);
    let text = serde_json::to_string_pretty(&all).unwrap_or_default();
    match output {
        Some(path) => {
            std::fs::write(&path, &text).expect("escribir");
            eprintln!("medidas en {path}");
        }
        None => println!("{text}"),
    }
}
