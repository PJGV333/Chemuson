//! Transformar la selección con el modelo configurado, contra un servidor
//! levantado aquí mismo: la prueba no sale de la máquina.
#![cfg(feature = "rdkit")]

use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpListener;
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver};
use std::time::Duration;

use chemuson_assistant::model::Setup;
use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

struct Fake {
    url: String,
    seen: Receiver<String>,
    _thread: std::thread::JoinHandle<()>,
}

/// Contesta una vez con el SMILES dado y guarda lo que le pidieron.
fn serve(smiles: &str) -> Fake {
    let content = serde_json::json!({ "smiles": smiles }).to_string();
    let body = serde_json::json!({
        "model": "modelo-de-prueba",
        "choices": [{"message": {"content": content}, "finish_reason": "stop"}]
    })
    .to_string();
    let listener = TcpListener::bind("127.0.0.1:0").expect("puerto libre");
    let url = format!("http://127.0.0.1:{}", listener.local_addr().unwrap().port());
    let (sender, seen) = channel();
    let thread = std::thread::spawn(move || {
        let Ok((mut stream, _)) = listener.accept() else { return };
        let mut reader = BufReader::new(stream.try_clone().unwrap());
        let mut line = String::new();
        let _ = reader.read_line(&mut line);
        let mut length = 0usize;
        loop {
            let mut header = String::new();
            if reader.read_line(&mut header).unwrap_or(0) == 0 || header.trim().is_empty() {
                break;
            }
            if let Some(value) = header.to_lowercase().strip_prefix("content-length:") {
                length = value.trim().parse().unwrap_or(0);
            }
        }
        let mut asked = vec![0; length];
        let _ = reader.read_exact(&mut asked);
        let _ = sender.send(String::from_utf8_lossy(&asked).into_owned());
        let answer = format!(
            "HTTP/1.1 200 X\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
            body.len()
        );
        let _ = stream.write_all(answer.as_bytes());
        let _ = stream.flush();
    });
    Fake { url, seen, _thread: thread }
}

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn bench() -> Bench {
    let folder = std::env::temp_dir().join(format!("chemuson-transforma-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

impl Bench {
    fn settle(&mut self) {
        for _ in 0..4 {
            self.h.frame();
            self.h.app.wait_for_jobs();
        }
        self.h.settle();
    }

    fn run(&mut self, id: &str) {
        self.h.app.run(chemuson_desktop::commands::find(id));
        self.settle();
    }

    fn atoms(&self) -> usize {
        self.h.app.tab().unwrap().editor.document.graph().atoms().count()
    }
}

#[test]
fn the_model_replaces_what_was_selected_in_one_undo_step() {
    let fake = serve("CCO");
    let mut b = bench();
    b.h.app.prefs.assistant =
        Setup { url: fake.url.clone(), model: "modelo-de-prueba".into(), seconds: 10, ..Setup::default() };
    b.h.app.insert_structure(b"CC(=O)O".to_vec(), |_, error| panic!("{error}"));
    b.settle();
    let whole = b.atoms();
    assert_eq!(whole, 4, "el ácido acético son cuatro átomos pesados");

    b.h.key("Ctrl+A");
    b.settle();
    b.run("structure.transform");
    // El diálogo abierto es el del asistente, ya con la selección leída.
    if let Some(chemuson_desktop::dialogs::Dialog::Assistant(ask)) = &mut b.h.app.dialog {
        ask.what = "conviértelo en etanol".to_owned();
        ask.key = "clave-de-prueba".to_owned();
        assert_eq!(ask.source.as_deref(), Some("CC(=O)O"), "no viajó la selección");
    } else {
        panic!("el diálogo no es el del asistente");
    }
    b.settle();
    assert!(b.h.press_button("Pedir"), "no se pudo pedir");
    b.settle();

    let asked = fake.seen.recv_timeout(Duration::from_secs(5)).expect("el servidor recibió la petición");
    assert!(asked.contains("CC(=O)O"), "no se envió el SMILES de la selección");
    assert!(asked.contains("conviértelo en etanol"), "no se envió el cambio pedido");

    assert!(b.h.press_button("Sustituir la selección"), "no apareció la sustitución");
    b.settle();
    assert_eq!(b.atoms(), 3, "debería quedar sólo el etanol");

    // Un solo paso de deshacer devuelve el documento de partida.
    b.h.key("Ctrl+Z");
    b.settle();
    assert_eq!(b.atoms(), whole, "deshacer no dejó el ácido como estaba");
}
