//! Lo que tarda ChemUSON en estar listo, medido desde fuera.
//!
//! La medida que daba el banco de pruebas —ocho milisegundos y pico— era la
//! preparación del entorno de pruebas **dentro del mismo proceso**, y no
//! vale como tiempo de arranque. Aquí el que mide es otro proceso: lanza el
//! programa de verdad, con su `exec`, su carga de bibliotecas y su
//! inicialización, y va marcando la hora en que recibe cada aviso.
//!
//!     arranque [salida.json]
//!     arranque --hitos            (lo que ejecuta el hijo)
//!
//! Lo que **no** incluye: crear la ventana en el servidor gráfico y que el
//! compositor la enseñe. Eso necesita una sesión gráfica de verdad y se mide
//! aparte; aquí la ventana se dibuja en memoria, con el mismo código.

use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
use std::time::Instant;

use chemuson_desktop::app::App;
use chemuson_desktop::commands::Need;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use serde_json::{json, Map, Value};

fn round(value: f64) -> f64 {
    (value * 100.0).round() / 100.0
}

/// El hijo: hace el arranque de verdad y avisa de cada hito.
fn milestones() {
    let say = |name: &str| println!("{name}");
    let folder = std::env::temp_dir().join(format!("chemuson-arranque-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("la carpeta");
    let folders = Folders { config: folder.join("config"), state: folder.join("estado") };
    let app = App::new(folders);
    say("aplicación creada");
    let mut h = Harness::new(app, 1366.0, 768.0, 1.0);
    say("primer fotograma");
    assert!(h.app.can(Need::Sheet), "no había hoja donde dibujar");
    h.settle();
    say("lista para dibujar");
    // Una interacción de verdad: pulsar en el lienzo con la herramienta de
    // enlace puesta, y comprobar que el documento la aceptó.
    h.app.editor(|e| e.set_tool(chemuson_editor::Tool::Bond));
    let at = h.at(400.0, 300.0);
    h.click(at);
    h.settle();
    let drawn = h.app.tab().is_some_and(|tab| !tab.editor.document.graph().is_empty());
    assert!(drawn, "el lienzo no aceptó el primer trazo");
    say("primera interacción aceptada");
    // Y la primera respuesta química, que arranca el proceso auxiliar.
    h.app.insert_structure(b"CCO".to_vec(), |_, error| panic!("{error}"));
    for _ in 0..40 {
        h.frame();
        h.app.wait_for_jobs();
        if h.app.tab().is_some_and(|tab| tab.editor.document.graph().atoms().len() >= 3) {
            break;
        }
    }
    assert!(
        h.app.tab().is_some_and(|tab| tab.editor.document.graph().atoms().len() >= 3),
        "el servicio químico no contestó"
    );
    say("primera respuesta química");
    let _ = std::fs::remove_dir_all(&folder);
}

/// Lanza el programa y apunta cuándo llega cada aviso.
fn run(program: &std::path::Path) -> Vec<(String, f64)> {
    let start = Instant::now();
    let mut child = Command::new(program)
        .arg("--hitos")
        .stdout(Stdio::piped())
        .spawn()
        .expect("se pudo lanzar el programa");
    let out = child.stdout.take().expect("salida");
    let mut marks = Vec::new();
    for line in BufReader::new(out).lines().map_while(Result::ok) {
        marks.push((line, start.elapsed().as_secs_f64() * 1000.0));
    }
    let status = child.wait().expect("terminó");
    assert!(status.success(), "el programa falló al arrancar: {status}");
    marks
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|a| a == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    if std::env::args_os().nth(1).is_some_and(|a| a == "--hitos") {
        return milestones();
    }
    let out = std::env::args().nth(1);
    let own = std::env::current_exe().expect("ejecutable");

    // En frío: una copia recién escrita no está en la caché del sistema, que
    // es lo más parecido a abrir el programa por primera vez sin poder vaciar
    // esa caché (hace falta ser administrador).
    let folder = std::env::temp_dir().join(format!("chemuson-frio-{}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("la carpeta");
    let cold_program = folder.join("chemuson-desktop");
    std::fs::copy(&own, &cold_program).expect("se pudo copiar");
    let mut permissions = std::fs::metadata(&cold_program).expect("permisos").permissions();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        permissions.set_mode(0o755);
    }
    std::fs::set_permissions(&cold_program, permissions).expect("se pudo marcar como ejecutable");
    let cold = run(&cold_program);
    let _ = std::fs::remove_dir_all(&folder);

    // En caliente: el mismo programa, ya usado, varias veces.
    let mut warm: Vec<Vec<(String, f64)>> = Vec::new();
    for _ in 0..5 {
        warm.push(run(&own));
    }

    let mut report = Map::new();
    report.insert(
        "qué mide".into(),
        json!(
            "Desde que otro proceso lanza el programa hasta que éste avisa de cada hito. \
         Incluye exec, cargar bibliotecas e inicializar; no incluye crear la ventana \
         en el servidor gráfico."
        ),
    );
    let names: Vec<String> = cold.iter().map(|(name, _)| name.clone()).collect();
    for (i, name) in names.iter().enumerate() {
        let mut times: Vec<f64> = warm.iter().filter_map(|run| run.get(i).map(|(_, ms)| *ms)).collect();
        times.sort_by(f64::total_cmp);
        let median = times.get(times.len() / 2).copied().unwrap_or_default();
        report.insert(
            name.clone(),
            json!({
                "en frío (ms)": round(cold[i].1),
                "en caliente, mediana (ms)": round(median),
                "en caliente, mínimo (ms)": round(times.first().copied().unwrap_or_default()),
                "en caliente, máximo (ms)": round(times.last().copied().unwrap_or_default()),
            }),
        );
    }
    let text = serde_json::to_string_pretty(&Value::Object(report)).expect("JSON");
    match out {
        Some(path) => {
            std::fs::write(&path, &text).expect("escribir");
            println!("medidas en {path}");
        }
        None => println!("{text}"),
    }
}
