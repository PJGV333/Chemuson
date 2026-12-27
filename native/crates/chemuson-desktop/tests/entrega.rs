//! Controles negativos del validador de entrega: `sin-python.sh` tiene que
//! fallar ante cada forma de engaño, no sólo ante el programa de verdad.
#![cfg(all(target_os = "linux", feature = "rdkit"))]

use std::path::{Path, PathBuf};
use std::process::Command;

fn script() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packaging/comprobaciones/sin-python.sh")
}

struct Room(PathBuf);

impl Drop for Room {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn room(name: &str) -> Room {
    let path = std::env::temp_dir().join(format!("chemuson-entrega-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).expect("carpeta de pruebas");
    Room(path)
}

/// Compila un programa de mentira y devuelve su ruta.
fn fake(room: &Room, name: &str, source: &str) -> PathBuf {
    let file = room.0.join(format!("{name}.rs"));
    std::fs::write(&file, source).expect("escribir");
    let out = room.0.join(name);
    let done = Command::new(std::env::var("RUSTC").unwrap_or_else(|_| "rustc".into()))
        .args(["-O", "--edition", "2021", "-o"])
        .arg(&out)
        .arg(&file)
        .output()
        .expect("rustc");
    assert!(done.status.success(), "{}", String::from_utf8_lossy(&done.stderr));
    out
}

/// Pasa el validador por un programa y devuelve (salió bien, lo que dijo).
fn check(program: &Path) -> (bool, String) {
    let done = Command::new("bash")
        .arg(script())
        .arg(program)
        // Sin sesión gráfica: esa parte se comprueba aparte.
        .env_remove("WAYLAND_DISPLAY")
        .env_remove("DISPLAY")
        .output()
        .expect("ejecutar el validador");
    let said = String::from_utf8_lossy(&done.stdout).into_owned() + &String::from_utf8_lossy(&done.stderr);
    (done.status.success(), said)
}

#[test]
fn the_real_program_passes_every_check() {
    let (ok, said) = check(Path::new(env!("CARGO_BIN_EXE_chemuson-desktop")));
    assert!(ok, "{said}");
    assert!(said.contains("ni rastro de Python"), "{said}");
    for part in ["RDKit", "13 átomos y 13 enlaces", "rechaza un SMILES imposible"] {
        assert!(said.contains(part), "falta «{part}» en:\n{said}");
    }
}

#[test]
fn a_program_that_is_not_there_fails() {
    let (ok, said) = check(Path::new("/no/existe/chemuson-desktop"));
    assert!(!ok, "{said}");
    assert!(said.contains("no existe"), "{said}");
}

#[test]
fn a_program_without_permission_fails() {
    use std::os::unix::fs::PermissionsExt;
    let room = room("permisos");
    let path = room.0.join("chemuson-desktop");
    std::fs::copy(env!("CARGO_BIN_EXE_chemuson-desktop"), &path).expect("copiar");
    std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o644)).expect("permisos");
    let (ok, said) = check(&path);
    assert!(!ok, "{said}");
    assert!(said.contains("no se puede ejecutar"), "{said}");
}

#[test]
fn something_that_is_not_a_program_fails() {
    let room = room("texto");
    let path = room.0.join("chemuson-desktop");
    std::fs::write(&path, "#!/bin/sh\nexit 0\n").expect("escribir");
    use std::os::unix::fs::PermissionsExt;
    std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).expect("permisos");
    let (ok, said) = check(&path);
    assert!(!ok, "{said}");
    assert!(said.contains("no parece un ejecutable"), "{said}");
}

#[test]
fn a_service_that_dies_at_once_fails() {
    let room = room("muere");
    let path = fake(&room, "muere", "fn main() { std::process::exit(0); }");
    let (ok, said) = check(&path);
    assert!(!ok, "{said}");
    assert!(said.contains("peticiones") || said.contains("terminó"), "{said}");
}

#[test]
fn a_service_that_never_answers_fails() {
    let room = room("callado");
    let path =
        fake(&room, "callado", "fn main() { std::thread::sleep(std::time::Duration::from_secs(60)); }");
    let (ok, said) = check(&path);
    assert!(!ok, "{said}");
    assert!(said.contains("sólo contestó a 0"), "{said}");
}

#[test]
fn a_service_that_says_yes_to_everything_fails() {
    let room = room("miente");
    let path = fake(
        &room,
        "miente",
        r#"use std::io::{BufRead, Write};
fn main() {
    let mut out = std::io::stdout();
    for line in std::io::stdin().lock().lines() {
        if line.is_err() { break }
        let _ = writeln!(out, "{{\"ok\":true,\"rdkit\":\"9.9\",\"inchi\":\"9.9\"}}");
        let _ = out.flush();
    }
}"#,
    );
    let (ok, said) = check(&path);
    assert!(!ok, "{said}");
    assert!(said.contains("no se reconstruyó"), "{said}");
    assert!(said.contains("dio por bueno un SMILES imposible"), "{said}");
}

#[test]
fn a_service_that_calls_python_fails() {
    let room = room("python");
    let path = fake(
        &room,
        "python",
        r#"use std::io::{BufRead, Write};
fn main() {
    let _ = std::process::Command::new("python3").arg("-c").arg("pass").status();
    let mut out = std::io::stdout();
    for line in std::io::stdin().lock().lines() {
        if line.is_err() { break }
        let _ = writeln!(out, "{{\"ok\":true}}");
        let _ = out.flush();
    }
}"#,
    );
    let (ok, said) = check(&path);
    assert!(!ok, "{said}");
    assert!(said.contains("se intentó ejecutar Python"), "{said}");
}
