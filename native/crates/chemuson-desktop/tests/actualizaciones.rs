//! Buscar una versión nueva, siempre contra un servidor levantado aquí: nunca
//! se consulta GitHub de verdad durante las pruebas.

use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::sync::mpsc::{channel, Receiver};

use chemuson_desktop::updates::{self, Release};

struct Fake {
    url: String,
    seen: Receiver<String>,
    _thread: std::thread::JoinHandle<()>,
}

fn serve(status: u16, body: &'static str) -> Fake {
    let listener = TcpListener::bind("127.0.0.1:0").expect("puerto libre");
    let url = format!("http://127.0.0.1:{}/releases", listener.local_addr().expect("dirección").port());
    let (sender, seen) = channel();
    let thread = std::thread::spawn(move || {
        let Ok((mut stream, _)) = listener.accept() else { return };
        let mut reader = BufReader::new(stream.try_clone().expect("copia"));
        let mut head = String::new();
        loop {
            let mut line = String::new();
            if reader.read_line(&mut line).unwrap_or(0) == 0 || line.trim().is_empty() {
                break;
            }
            head.push_str(&line);
        }
        let _ = sender.send(head);
        let answer = format!(
            "HTTP/1.1 {status} X\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
            body.len()
        );
        let _ = stream.write_all(answer.as_bytes());
    });
    Fake { url, seen, _thread: thread }
}

#[test]
fn a_published_version_is_read_and_nothing_personal_goes_out() {
    let fake = serve(
        200,
        r#"{"tag_name":"v9.9.9","html_url":"https://github.com/PJGV333/Chemuson/releases/tag/v9.9.9",
            "draft":false,"prerelease":false,"body":"notas"}"#,
    );
    let found = updates::newest(&fake.url).expect("se pudo preguntar");
    assert_eq!(
        found,
        Release {
            version: "v9.9.9".into(),
            page: "https://github.com/PJGV333/Chemuson/releases/tag/v9.9.9".into()
        }
    );
    // Lo que se envió: ni correo, ni nombre, ni rutas, ni cookies.
    let sent = fake.seen.recv().expect("llegó la petición").to_lowercase();
    assert!(sent.contains("user-agent: chemuson/"), "{sent}");
    for forbidden in ["@", "cookie", "authorization", "token", "/home/"] {
        assert!(!sent.contains(forbidden), "la petición llevaba «{forbidden}»: {sent}");
    }
}

#[test]
fn a_draft_or_a_strange_answer_is_not_a_version() {
    let fake = serve(200, r#"{"tag_name":"v9.9.9","draft":true}"#);
    assert!(updates::newest(&fake.url).is_err());

    let fake = serve(200, r#"{"tag_name":"v9.9.9","prerelease":true}"#);
    assert!(updates::newest(&fake.url).is_err());

    let fake = serve(200, "{}");
    assert!(updates::newest(&fake.url).is_err());

    let fake = serve(200, "esto no es json");
    assert!(updates::newest(&fake.url).is_err());

    // Una página que no es de GitHub no se guarda para abrirla.
    let fake = serve(200, r#"{"tag_name":"1.0.0","html_url":"http://cualquier.sitio/x"}"#);
    assert_eq!(updates::newest(&fake.url).expect("versión").page, "");
}

#[test]
fn a_server_that_fails_is_explained_in_plain_words() {
    for (status, says) in [(404u16, "todavía no hay"), (403, "esperar"), (500, "500")] {
        let fake = serve(status, "{}");
        let error = updates::newest(&fake.url).expect_err("tenía que fallar");
        assert!(error.contains(says), "con {status} dijo «{error}»");
    }
    // Y un sitio que no contesta no deja la aplicación colgada ni revienta.
    let error = updates::newest("http://127.0.0.1:1/releases").expect_err("tenía que fallar");
    assert!(error.contains("no se pudo conectar"), "{error}");
}

#[test]
fn versions_are_compared_as_numbers_not_as_text() {
    assert!(updates::newer("1.10.0", "1.9.0"), "1.10 es posterior a 1.9");
    assert!(updates::newer("v2.0.0", "1.9.9"));
    assert!(updates::newer("2.0.1", "2.0.0"));
    assert!(updates::newer("2.0.0", "2.0.0-beta"), "la definitiva gana a la beta");
    assert!(!updates::newer("2.0.0", "2.0.0"));
    assert!(!updates::newer("1.0.0", "2.0.0"));
    assert!(!updates::newer("2.0.0-beta", "2.0.0"));
    assert!(!updates::newer("no es una versión", "1.0.0"));
}
