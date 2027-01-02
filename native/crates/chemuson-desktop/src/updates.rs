//! Buscar si hay una versión nueva publicada.
//!
//! Sólo ocurre cuando alguien lo pide: no hay comprobación automática al
//! arrancar ni en segundo plano. La petición no lleva nada del equipo —ni
//! nombre, ni correo, ni qué se está dibujando—: es un GET a la API pública
//! de GitHub con el agente «ChemUSON/versión», y lo único que se lee de la
//! respuesta es la etiqueta de la versión y la dirección de su página.
//!
//! Tampoco descarga ni instala nada. Dice si hay algo nuevo y enlaza a la
//! página; bajar el programa lo hace quien quiera, a mano.

use std::cmp::Ordering;
use std::time::Duration;

use chemuson_assistant::net::{self, Trouble};

use crate::app::App;

/// Donde se publican las versiones, las mismas que consulta la versión histórica en Python
/// (`update/provider.py`). La lista y no «la última»: GitHub no cuenta los prelanzamientos como última, y
/// quien usa una beta tiene que enterarse de la siguiente.
///
/// GitHub no distingue mayúsculas en el nombre del repositorio, así que las versiones ya instaladas, que
/// preguntan por `Chemuson`, siguen encontrando éste.
pub const RELEASES: &str = "https://api.github.com/repos/PJGV333/ChemUSON/releases?per_page=10";

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Release {
    pub version: String,
    pub page: String,
}

/// Lo que se sabe tras preguntar: nada todavía, una versión nueva, ninguna, o
/// un problema contado en claro.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Found {
    Asking,
    Newest(Release),
    UpToDate,
    Trouble(String),
}

/// Una versión partida: sus números y, si es un prelanzamiento, sus partes («beta», «2»).
fn parts(text: &str) -> (Vec<u64>, Vec<String>) {
    let text = text.trim().trim_start_matches(['v', 'V']);
    let text = text.split('+').next().unwrap_or_default();
    let (numbers, rest) = match text.find(|c: char| !c.is_ascii_digit() && c != '.') {
        Some(at) => text.split_at(at),
        None => (text, ""),
    };
    let rest = rest.trim_start_matches('-').split('.').filter(|part| !part.is_empty());
    (
        numbers.split('.').filter(|p| !p.is_empty()).filter_map(|p| p.parse().ok()).collect(),
        rest.map(str::to_owned).collect(),
    )
}

/// Ordena dos versiones como manda SemVer, con o sin la «v» delante: 2.0.0-beta.2 va después de
/// 2.0.0-beta.1, beta.10 después de beta.9, y la definitiva después de todas las suyas.
fn order(a: &str, b: &str) -> Ordering {
    let ((a, a_rest), (b, b_rest)) = (parts(a), parts(b));
    for i in 0..a.len().max(b.len()) {
        let by = a.get(i).copied().unwrap_or(0).cmp(&b.get(i).copied().unwrap_or(0));
        if by != Ordering::Equal {
            return by;
        }
    }
    match (a_rest.is_empty(), b_rest.is_empty()) {
        (true, true) => return Ordering::Equal,
        (true, false) => return Ordering::Greater,
        (false, true) => return Ordering::Less,
        _ => {}
    }
    let one = |a: &String, b: &String| match (a.parse::<u64>(), b.parse::<u64>()) {
        (Ok(a), Ok(b)) => a.cmp(&b),
        (Ok(_), Err(_)) => Ordering::Less,
        (Err(_), Ok(_)) => Ordering::Greater,
        _ => a.cmp(b),
    };
    let by = a_rest.iter().zip(&b_rest).map(|(a, b)| one(a, b)).find(|by| *by != Ordering::Equal);
    by.unwrap_or_else(|| a_rest.len().cmp(&b_rest.len()))
}

/// Si `found` es posterior a `running`. Lo que no lleva ningún número no es una versión.
pub fn newer(found: &str, running: &str) -> bool {
    !parts(found).0.is_empty() && order(found, running) == Ordering::Greater
}

/// Pregunta por la última versión publicada: la mayor, no la primera de la lista. Los prelanzamientos sólo
/// cuentan para quien ya usa uno (`running`). No lanza hilos ni toca la interfaz: se llama desde un trabajo.
pub fn newest(url: &str, running: &str) -> Result<Release, String> {
    let headers = [("Accept", "application/vnd.github+json"), ("X-GitHub-Api-Version", "2022-11-28")];
    let answer = net::send(url, &headers, None, Duration::from_secs(8), 4 << 20).map_err(explain)?;
    if answer.status != 200 {
        return Err(explain(Trouble::Status(answer.status, String::new())));
    }
    let value: serde_json::Value =
        serde_json::from_slice(&answer.body).map_err(|_| "la respuesta no se entiende".to_owned())?;
    let beta = !parts(running).1.is_empty();
    let tag = |one: &serde_json::Value| -> Option<String> {
        let tag = one["tag_name"].as_str().or_else(|| one["name"].as_str())?.trim();
        (!parts(tag).0.is_empty()).then(|| tag.to_owned())
    };
    let early = |one: &serde_json::Value| {
        one["prerelease"].as_bool() == Some(true) || tag(one).is_some_and(|tag| !parts(&tag).1.is_empty())
    };
    let list = match &value {
        serde_json::Value::Array(list) => list.as_slice(),
        one => std::slice::from_ref(one),
    };
    let ready = || list.iter().filter(|one| one["draft"].as_bool() != Some(true) && (beta || !early(one)));
    let (version, value) = (ready().filter_map(|one| Some((tag(one)?, one))))
        .max_by(|a, b| order(&a.0, &b.0))
        .ok_or(match ready().next() {
            None if !list.is_empty() => "la última publicación todavía es un borrador o una prueba",
            _ => "la respuesta no trae ninguna versión",
        })?;
    let page = value["html_url"].as_str().unwrap_or_default();
    // Sólo se guarda una dirección si es de GitHub y segura: lo que llega de
    // fuera no se abre a ciegas.
    let page = match page.starts_with("https://github.com/") {
        true => page.to_owned(),
        false => String::new(),
    };
    Ok(Release { version, page })
}

fn explain(trouble: Trouble) -> String {
    match trouble {
        Trouble::Timeout => "el servidor tardó demasiado".to_owned(),
        Trouble::Unreachable(_) => "no se pudo conectar; comprueba la red".to_owned(),
        Trouble::Status(404, _) => "todavía no hay ninguna versión publicada".to_owned(),
        Trouble::Status(403, _) => "GitHub pide esperar un rato antes de volver a preguntar".to_owned(),
        Trouble::Status(code, _) => format!("el servidor contestó {code}"),
        Trouble::TooBig => "la respuesta era demasiado larga".to_owned(),
        Trouble::Address(why) => format!("la dirección no sirve: {why}"),
        Trouble::Answer(why) => why,
    }
}

impl App {
    /// Pregunta por una versión nueva. Sólo desde «Acerca de ChemUSON».
    pub fn look_for_updates(&mut self, url: String) {
        if self.updates == Some(Found::Asking) {
            return;
        }
        self.updates = Some(Found::Asking);
        self.work(
            "Buscando una versión nueva",
            move |_, _| newest(&url, crate::VERSION),
            |app, result| {
                app.updates = Some(match result {
                    Ok(release) if newer(&release.version, crate::VERSION) => Found::Newest(release),
                    Ok(_) => Found::UpToDate,
                    Err(why) => Found::Trouble(why),
                });
            },
        );
    }
}
