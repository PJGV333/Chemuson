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

use std::time::Duration;

use chemuson_assistant::net::{self, Trouble};

use crate::app::App;

/// Donde se publican las versiones, las mismas que consultaba la versión
/// histórica en Python (`update/provider.py`).
pub const RELEASES: &str = "https://api.github.com/repos/PJGV333/Chemuson/releases/latest";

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

/// Compara dos versiones «1.2.3», con o sin la «v» delante. Lo que no sea un
/// número se compara como texto, para que «2.0.0-beta» no gane a «2.0.0».
pub fn newer(found: &str, running: &str) -> bool {
    let parts = |text: &str| -> (Vec<u64>, String) {
        let text = text.trim().trim_start_matches(['v', 'V']);
        let (numbers, rest) = match text.find(|c: char| !c.is_ascii_digit() && c != '.') {
            Some(at) => text.split_at(at),
            None => (text, ""),
        };
        (
            numbers.split('.').filter(|p| !p.is_empty()).filter_map(|p| p.parse().ok()).collect(),
            rest.to_owned(),
        )
    };
    let (mine, mine_rest) = parts(running);
    let (theirs, theirs_rest) = parts(found);
    for i in 0..mine.len().max(theirs.len()) {
        let (a, b) = (theirs.get(i).copied().unwrap_or(0), mine.get(i).copied().unwrap_or(0));
        if a != b {
            return a > b;
        }
    }
    // Mismos números: una versión sin sufijo es la definitiva y gana a una
    // «-beta»; dos sufijos distintos no son comparables, así que no hay nada
    // nuevo que anunciar.
    theirs_rest.is_empty() && !mine_rest.is_empty()
}

/// Pregunta por la última versión publicada. No lanza hilos ni toca la
/// interfaz: se llama desde un trabajo.
pub fn newest(url: &str) -> Result<Release, String> {
    let headers = [("Accept", "application/vnd.github+json"), ("X-GitHub-Api-Version", "2022-11-28")];
    let answer = net::send(url, &headers, None, Duration::from_secs(8), 1 << 20).map_err(explain)?;
    if answer.status != 200 {
        return Err(explain(Trouble::Status(answer.status, String::new())));
    }
    let value: serde_json::Value =
        serde_json::from_slice(&answer.body).map_err(|_| "la respuesta no se entiende".to_owned())?;
    if value["draft"].as_bool() == Some(true) || value["prerelease"].as_bool() == Some(true) {
        return Err("la última publicación todavía es un borrador".to_owned());
    }
    let version = value["tag_name"]
        .as_str()
        .or_else(|| value["name"].as_str())
        .filter(|tag| !tag.trim().is_empty())
        .ok_or("la respuesta no trae ninguna versión")?;
    let page = value["html_url"].as_str().unwrap_or_default();
    // Sólo se guarda una dirección si es de GitHub y segura: lo que llega de
    // fuera no se abre a ciegas.
    let page = match page.starts_with("https://github.com/") {
        true => page.to_owned(),
        false => String::new(),
    };
    Ok(Release { version: version.trim().to_owned(), page })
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
            move |_, _| newest(&url),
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
