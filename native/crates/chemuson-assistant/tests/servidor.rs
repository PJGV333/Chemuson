//! Pruebas contra un servidor levantado aquí mismo: nunca se consulta
//! un servicio real.

use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpListener;
use std::sync::mpsc::{channel, Receiver};
use std::time::Duration;

use chemuson_assistant::model::{self, Setup};
use chemuson_assistant::names::{self, Cache, Source};

struct Fake {
    url: String,
    seen: Receiver<(String, String, String)>,
    _thread: std::thread::JoinHandle<()>,
}

/// Contesta `answers` por orden, una respuesta por petición.
fn serve(answers: Vec<(u16, String)>) -> Fake {
    let listener = TcpListener::bind("127.0.0.1:0").expect("puerto libre");
    let url = format!("http://127.0.0.1:{}", listener.local_addr().unwrap().port());
    let (sender, seen) = channel();
    let thread = std::thread::spawn(move || {
        for (status, body) in answers {
            let Ok((mut stream, _)) = listener.accept() else { return };
            let mut reader = BufReader::new(stream.try_clone().unwrap());
            let mut start = String::new();
            let _ = reader.read_line(&mut start);
            let (mut length, mut headers) = (0usize, String::new());
            loop {
                let mut line = String::new();
                if reader.read_line(&mut line).unwrap_or(0) == 0 || line.trim().is_empty() {
                    break;
                }
                if let Some(value) = line.to_lowercase().strip_prefix("content-length:") {
                    length = value.trim().parse().unwrap_or(0);
                }
                headers.push_str(&line);
            }
            let mut body_in = vec![0; length];
            let _ = reader.read_exact(&mut body_in);
            let _ = sender.send((
                start.trim().to_owned(),
                headers,
                String::from_utf8_lossy(&body_in).into_owned(),
            ));
            let answer = format!(
                "HTTP/1.1 {status} X\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
                body.len()
            );
            let _ = stream.write_all(answer.as_bytes());
            let _ = stream.flush();
        }
    });
    Fake { url, seen, _thread: thread }
}

fn setup(url: &str) -> Setup {
    Setup { url: url.to_owned(), model: "modelo-de-prueba".into(), seconds: 10, ..Setup::default() }
}

fn said(smiles: &str) -> String {
    let content = serde_json::json!({ "smiles": smiles }).to_string();
    serde_json::json!({
        "model": "modelo-de-prueba",
        "choices": [{"message": {"content": content}, "finish_reason": "stop"}]
    })
    .to_string()
}

#[test]
fn the_assistant_sends_the_description_and_reads_the_proposal() {
    let fake = serve(vec![(200, said("CC(=O)Oc1ccccc1C(=O)O"))]);
    let answer = model::ask(&setup(&fake.url), "clave-de-prueba", "dibuja aspirina").unwrap();
    assert_eq!(answer.smiles, "CC(=O)Oc1ccccc1C(=O)O");
    assert!(answer.json_mode);

    let (start, headers, body) = fake.seen.recv_timeout(Duration::from_secs(5)).unwrap();
    assert_eq!(start, "POST /v1/chat/completions HTTP/1.1");
    assert!(headers.to_lowercase().contains("authorization: bearer clave-de-prueba"));
    assert!(headers.contains(chemuson_assistant::net::AGENT));
    let sent: serde_json::Value = serde_json::from_str(&body).unwrap();
    assert_eq!(sent["model"], "modelo-de-prueba");
    assert_eq!(sent["response_format"]["type"], "json_object");
    assert_eq!(sent["messages"][1]["content"], "dibuja aspirina");
}

#[test]
fn a_server_without_json_mode_is_asked_again_without_it() {
    let refusal = serde_json::json!({"error": {"message": "response_format no soportado"}}).to_string();
    let fake = serve(vec![(400, refusal), (200, said("CCO"))]);
    let answer = model::ask(&setup(&fake.url), "", "etanol").unwrap();
    assert_eq!(answer.smiles, "CCO");
    assert!(!answer.json_mode);

    let first: serde_json::Value = serde_json::from_str(&fake.seen.recv().unwrap().2).unwrap();
    let second: serde_json::Value = serde_json::from_str(&fake.seen.recv().unwrap().2).unwrap();
    assert!(first["response_format"].is_object());
    assert!(second["response_format"].is_null());
    // Sin clave no se envía ninguna cabecera de autorización.
    assert!(!fake.seen.try_recv().is_ok());
}

#[test]
fn an_error_from_the_server_is_explained() {
    let body = serde_json::json!({"error": {"message": "el modelo no existe"}}).to_string();
    let fake = serve(vec![(404, body)]);
    let error = model::ask(&setup(&fake.url), "", "cafeína").unwrap_err();
    assert!(error.contains("404") && error.contains("el modelo no existe"), "{error}");
}

#[test]
fn a_name_is_looked_up_once_and_then_remembered() {
    let answer = serde_json::json!({"PropertyTable": {"Properties": [{
        "SMILES": "CN1CCC[C@H]1c1cccnc1", "IUPACName": "3-(1-methylpyrrolidin-2-yl)pyridine"
    }]}})
    .to_string();
    let fake = serve(vec![(200, answer)]);
    let folder = std::env::temp_dir().join(format!("chemuson-nombres-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    let mut cache = Cache::at(&folder);
    let timeout = Duration::from_secs(10);

    let found = names::find("Tetrandrina", true, &mut cache, &fake.url, timeout).unwrap();
    assert_eq!(found.source, Source::PubChem);
    assert_eq!(found.name, "3-(1-methylpyrrolidin-2-yl)pyridine");
    let (start, _, _) = fake.seen.recv_timeout(Duration::from_secs(5)).unwrap();
    assert!(start.contains("/compound/name/tetrandrina/property/"), "{start}");

    // La segunda vez ya no hace falta la red, ni siquiera en otra sesión.
    let mut again = Cache::at(&folder);
    let found = names::find("  tetrandrina ", false, &mut again, &fake.url, timeout).unwrap();
    assert_eq!(found.source, Source::Cache);
    assert_eq!(found.smiles, "CN1CCC[C@H]1c1cccnc1");
    let _ = std::fs::remove_dir_all(&folder);
}
