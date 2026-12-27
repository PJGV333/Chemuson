//! El banco de pruebas pide cálculos químicos a otro proceso, y ese proceso es
//! él mismo. Si no reconociera el argumento del servicio, cada petición
//! volvería a lanzar el banco entero, y cada copia lanzaría otras: aquí se
//! comprueba que entra en modo servicio, que no mide nada y que no se
//! reproduce.

use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::mpsc;
use std::time::{Duration, Instant};

/// El ejemplo compilado al lado del programa; `cargo test` lo construye.
fn benchmark() -> PathBuf {
    let own = Path::new(env!("CARGO_BIN_EXE_chemuson-desktop"));
    let folder = own.parent().expect("carpeta del perfil").join("examples");
    let path = folder.join("medidas");
    // `cargo test --test servicio` no construye los ejemplos, y uno viejo
    // mediría otra cosa; construirlo otra vez no cuesta nada si ya está.
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_owned());
    let mut build = Command::new(cargo);
    build.args(["build", "-p", "chemuson-desktop", "--example", "medidas"]);
    if !cfg!(debug_assertions) {
        build.arg("--release");
    }
    let done = build.status().expect("compilar el ejemplo");
    assert!(done.success(), "no se pudo compilar el ejemplo «medidas»");
    assert!(path.exists(), "falta {}", path.display());
    path
}

/// Procesos cuyo ejecutable es ese archivo.
fn running(program: &Path) -> Vec<u32> {
    let wanted = program.canonicalize().unwrap_or_else(|_| program.to_owned());
    let mut found = Vec::new();
    let Ok(entries) = std::fs::read_dir("/proc") else { return found };
    for entry in entries.flatten() {
        let name = entry.file_name();
        let Some(pid) = name.to_str().and_then(|n| n.parse::<u32>().ok()) else { continue };
        if std::fs::read_link(format!("/proc/{pid}/exe")).is_ok_and(|exe| exe == wanted) {
            found.push(pid);
        }
    }
    found
}

/// Procesos que cuelgan de ese.
fn children_of(parent: u32) -> Vec<u32> {
    let mut found = Vec::new();
    let Ok(entries) = std::fs::read_dir("/proc") else { return found };
    for entry in entries.flatten() {
        let name = entry.file_name();
        let Some(pid) = name.to_str().and_then(|n| n.parse::<u32>().ok()) else { continue };
        let status = std::fs::read_to_string(format!("/proc/{pid}/status")).unwrap_or_default();
        let ppid = status
            .lines()
            .find_map(|line| line.strip_prefix("PPid:"))
            .and_then(|value| value.trim().parse::<u32>().ok());
        if ppid == Some(parent) {
            found.push(pid);
        }
    }
    found
}

/// Mata el proceso pase lo que pase, para no dejarlo suelto si algo falla.
struct Guard(Child);

impl Drop for Guard {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[test]
fn the_benchmark_serves_chemistry_instead_of_measuring_again() {
    let program = benchmark();
    let folder = std::env::temp_dir().join(format!("chemuson-servicio-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).expect("carpeta de trabajo");
    let before = running(&program).len();

    let child = Command::new(&program)
        .arg(chemuson_chemistry::worker::ARGUMENT)
        .current_dir(&folder)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("lanzar el ejemplo como servicio");
    let mut guard = Guard(child);
    let pid = guard.0.id();

    // Una petición de verdad, y su respuesta antes de que se acabe el tiempo.
    let mut stdin = guard.0.stdin.take().expect("entrada");
    let stdout = guard.0.stdout.take().expect("salida");
    let (sender, answers) = mpsc::channel();
    std::thread::spawn(move || {
        for line in BufReader::new(stdout).lines() {
            let Ok(line) = line else { break };
            if sender.send(line).is_err() {
                break;
            }
        }
    });
    writeln!(stdin, "{}", serde_json::json!({"mode": "diagnostics"})).expect("pedir");
    stdin.flush().expect("enviar");
    let answer = answers
        .recv_timeout(Duration::from_secs(60))
        .expect("el proceso auxiliar no contestó: no entró en modo servicio");
    let answer: serde_json::Value = serde_json::from_str(&answer).expect("una respuesta JSON");
    assert_eq!(answer["ok"], serde_json::json!(true), "el servicio contestó {answer}");
    assert!(answer["rdkit"].is_string(), "el servicio no dijo qué RDKit usa: {answer}");

    // Ni se reproduce ni deja nietos: un servicio no pide cálculos a nadie.
    assert_eq!(children_of(pid), Vec::<u32>::new(), "el proceso auxiliar lanzó otros procesos");
    assert_eq!(
        running(&program).len(),
        before + 1,
        "hay más copias del banco de pruebas en marcha de las que se lanzaron"
    );

    // Y no mide nada: el banco escribiría su informe en el primer argumento.
    let written: Vec<_> = std::fs::read_dir(&folder)
        .expect("leer la carpeta")
        .flatten()
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .collect();
    assert_eq!(written, Vec::<String>::new(), "el proceso auxiliar escribió {written:?}");

    // Al cerrar la entrada termina por su cuenta y no queda nada suelto.
    drop(stdin);
    let deadline = Instant::now() + Duration::from_secs(20);
    let status = loop {
        match guard.0.try_wait().expect("esperar") {
            Some(status) => break status,
            None if Instant::now() > deadline => panic!("el servicio no terminó al cerrarse la entrada"),
            None => std::thread::sleep(Duration::from_millis(50)),
        }
    };
    assert!(status.success(), "el servicio terminó con {status}");
    assert_eq!(running(&program).len(), before, "quedó alguna copia en marcha");
    let _ = std::fs::remove_dir_all(&folder);
}
