//! Asistente molecular: pide una estructura a un modelo de lenguaje que el
//! usuario haya configurado. La respuesta nunca se dibuja sin comprobarla.

use std::time::Duration;

use serde::{Deserialize, Serialize};

use crate::net::{self, Trouble};

/// Servidores conocidos, con su dirección habitual.
pub const PROVIDERS: &[(&str, &str, bool)] = &[
    ("Servidor compatible con OpenAI", "", false),
    ("OpenAI", "https://api.openai.com/v1", true),
    ("LM Studio (en esta máquina)", "http://127.0.0.1:1234/v1", false),
    ("llama.cpp (en esta máquina)", "http://127.0.0.1:8080/v1", false),
];

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Setup {
    /// Posición en `PROVIDERS`.
    pub provider: usize,
    pub url: String,
    pub model: String,
    pub seconds: u64,
    pub most_tokens: u32,
    /// Consultar PubChem para comprobar lo que proponga el modelo.
    pub check: bool,
}

impl Default for Setup {
    fn default() -> Self {
        Setup {
            provider: 0,
            url: String::new(),
            model: String::new(),
            seconds: 60,
            most_tokens: 4096,
            check: false,
        }
    }
}

/// Variable de entorno de la que se toma la clave cuando no se escribe a
/// mano, y variable que nombra un archivo con la clave dentro. Así se puede
/// trabajar con credenciales temporales —las de un gestor de secretos, por
/// ejemplo— sin que la clave pase nunca por las preferencias, por un
/// documento ni por este repositorio.
pub const KEY_VARIABLE: &str = "CHEMUSON_API_KEY";
pub const KEY_FILE_VARIABLE: &str = "CHEMUSON_API_KEY_FILE";

/// La clave que ofrece el entorno, si la ofrece. Una clave guardada aquí
/// vive lo que viva la sesión: ChemUSON no la escribe en ningún sitio.
pub fn key_from_environment() -> Option<String> {
    key_from(|name| std::env::var(name).ok())
}

/// La misma lectura, diciendo de dónde salen las variables: así se puede
/// comprobar sin tocar el entorno del proceso.
pub fn key_from(look: impl Fn(&str) -> Option<String>) -> Option<String> {
    if let Some(key) = look(KEY_VARIABLE) {
        let key = key.trim().to_owned();
        if !key.is_empty() {
            return Some(key);
        }
    }
    let path = look(KEY_FILE_VARIABLE)?;
    // Un archivo de credenciales es corto; si es enorme, no es lo que dice.
    let size = std::fs::metadata(&path).ok()?.len();
    if size > 8 * 1024 {
        return None;
    }
    let key = std::fs::read_to_string(&path).ok()?.trim().to_owned();
    (!key.is_empty()).then_some(key)
}

const MOST_BYTES: usize = 1024 * 1024;
const LONGEST_PROMPT: usize = 8 * 1024;
const LONGEST_SMILES: usize = 16 * 1024;

const RULES: &str = "Responde SOLO con un objeto JSON válido como contenido completo del mensaje. \
El primer carácter debe ser { y el último }. Incluye exactamente una clave, \"smiles\", \
cuyo valor es una cadena JSON con el SMILES de una sola molécula completa. \
Sin Markdown, sin bloques de código, sin comentarios y sin otras claves. \
Escapa correctamente las cadenas JSON: cada barra invertida del SMILES se escribe dos veces. \
Por ejemplo, el SMILES F/C=C\\F se escribe {\"smiles\":\"F/C=C\\\\F\"}. \
No expliques tu razonamiento: el mensaje contiene sólo el objeto JSON final.";

/// Lo que devuelve el modelo, antes de comprobarlo con la química.
#[derive(Clone, Debug)]
pub struct Proposal {
    pub smiles: String,
    /// Modelo que contestó, tal como él se identifica.
    pub model: String,
    /// El servidor aceptó pedir JSON de forma nativa.
    pub json_mode: bool,
    /// Se cortó por llegar al límite de longitud.
    pub cut: bool,
}

pub fn endpoint(url: &str) -> String {
    let base = url.trim_end_matches('/');
    if base.ends_with("/v1") {
        format!("{base}/chat/completions")
    } else {
        format!("{base}/v1/chat/completions")
    }
}

/// Comprueba la configuración antes de enviar nada.
pub fn ready(setup: &Setup, key: &str) -> Result<(), String> {
    if setup.model.trim().is_empty() {
        return Err("Indica el modelo que debe responder.".to_owned());
    }
    let address = net::check(setup.url.trim()).map_err(|trouble| trouble.message())?;
    if !key.is_empty() && !address.secure && !address.local {
        return Err("Una clave sólo se envía por https, o a un servidor de esta misma máquina.".to_owned());
    }
    if PROVIDERS[setup.provider.min(PROVIDERS.len() - 1)].2 && key.trim().is_empty() {
        return Err("Ese servidor necesita una clave.".to_owned());
    }
    Ok(())
}

/// Pide una estructura. `what` es lo que el usuario escribió.
pub fn ask(setup: &Setup, key: &str, what: &str) -> Result<Proposal, String> {
    ready(setup, key)?;
    let what = what.trim();
    if what.is_empty() {
        return Err("Escribe qué molécula quieres.".to_owned());
    }
    if what.len() > LONGEST_PROMPT {
        return Err("La descripción es demasiado larga.".to_owned());
    }
    let timeout = Duration::from_secs(setup.seconds.clamp(10, 600));
    match request(setup, key, what, true, timeout) {
        // Un servidor que no admite el modo JSON lo dice con un 400.
        Err(Refusal::NoJsonMode) => request(setup, key, what, false, timeout).map_err(Refusal::message),
        other => other.map_err(Refusal::message),
    }
}

/// Describe una transformación como petición de estructura completa.
pub fn transformation(smiles: &str, instruction: &str) -> String {
    format!(
        "Transforma la molécula completa de este SMILES y devuelve una sola molécula \
         completa de reemplazo.\n\nSMILES de partida: {}\nTransformación pedida: {}",
        smiles.trim(),
        instruction.trim()
    )
}

enum Refusal {
    NoJsonMode,
    Said(String),
}

impl Refusal {
    fn message(self) -> String {
        match self {
            Refusal::NoJsonMode => "El servidor no admitió la petición.".to_owned(),
            Refusal::Said(text) => text,
        }
    }
}

fn request(
    setup: &Setup,
    key: &str,
    what: &str,
    json_mode: bool,
    timeout: Duration,
) -> Result<Proposal, Refusal> {
    let mut payload = serde_json::json!({
        "model": setup.model.trim(),
        "messages": [
            {"role": "system", "content": RULES},
            {"role": "user", "content": what},
        ],
        "stream": false,
        "max_tokens": setup.most_tokens.clamp(64, 8192),
    });
    if json_mode {
        payload["response_format"] = serde_json::json!({"type": "json_object"});
    }
    let body = serde_json::to_vec(&payload).unwrap_or_default();
    let authorization = format!("Bearer {}", key.trim());
    let mut headers = vec![("Content-Type", "application/json"), ("Accept", "application/json")];
    if !key.trim().is_empty() {
        headers.push(("Authorization", authorization.as_str()));
    }
    let answer = net::send(&endpoint(setup.url.trim()), &headers, Some(&body), timeout, MOST_BYTES)
        .map_err(|trouble| Refusal::Said(trouble.message()))?;
    if answer.status >= 300 {
        if json_mode && answer.status == 400 {
            return Err(Refusal::NoJsonMode);
        }
        let detail = describe(&answer.body);
        return Err(Refusal::Said(Trouble::Status(answer.status, detail).message()));
    }
    let envelope: serde_json::Value = serde_json::from_slice(&answer.body)
        .map_err(|_| Refusal::Said("La respuesta no era JSON.".to_owned()))?;
    let choice = &envelope["choices"][0];
    let content = choice["message"]["content"]
        .as_str()
        .ok_or_else(|| Refusal::Said("La respuesta no traía ningún mensaje.".to_owned()))?;
    let cut = choice["finish_reason"].as_str() == Some("length");
    let smiles = smiles_of(content).map_err(|detail| {
        Refusal::Said(if cut {
            "El modelo se quedó sin espacio antes de terminar la estructura.".to_owned()
        } else {
            detail
        })
    })?;
    let model = envelope["model"].as_str().unwrap_or(&setup.model).trim().to_owned();
    Ok(Proposal { smiles, model, json_mode, cut })
}

/// El error que el servidor explica, si lo explica.
fn describe(body: &[u8]) -> String {
    let text: serde_json::Value = serde_json::from_slice(body).unwrap_or_default();
    let message = text["error"]["message"].as_str().unwrap_or_default();
    message.chars().take(200).collect()
}

/// Saca el SMILES del mensaje, que debe ser sólo el objeto JSON pedido.
pub fn smiles_of(content: &str) -> Result<String, String> {
    let text = content.trim();
    if text.len() > LONGEST_SMILES * 2 {
        return Err("La respuesta era demasiado larga.".to_owned());
    }
    let value: serde_json::Value =
        serde_json::from_str(text).map_err(|_| "El modelo no devolvió el objeto JSON pedido.".to_owned())?;
    let object = value.as_object().ok_or("El modelo no devolvió un objeto JSON.")?;
    if object.len() != 1 || !object.contains_key("smiles") {
        return Err("El objeto JSON debía tener sólo la clave «smiles».".to_owned());
    }
    let smiles = object["smiles"].as_str().ok_or("«smiles» no era un texto.")?.trim();
    if smiles.is_empty() {
        return Err("El modelo devolvió un SMILES vacío.".to_owned());
    }
    if smiles.len() > LONGEST_SMILES {
        return Err("El SMILES era demasiado largo.".to_owned());
    }
    Ok(smiles.to_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_exact_json_object_is_accepted() {
        assert_eq!(smiles_of(" {\"smiles\":\"CCO\"} ").unwrap(), "CCO");
        assert_eq!(smiles_of(r#"{"smiles":"F/C=C\\F"}"#).unwrap(), r"F/C=C\F");
        for wrong in [
            "```json\n{\"smiles\":\"CCO\"}\n```",
            "{\"smiles\":\"CCO\",\"nota\":\"etanol\"}",
            "{\"smiles\":\"\"}",
            "{\"smiles\":42}",
            "CCO",
            "{}",
        ] {
            assert!(smiles_of(wrong).is_err(), "{wrong}");
        }
    }

    #[test]
    fn the_endpoint_is_built_once() {
        assert_eq!(endpoint("http://127.0.0.1:1234/v1"), "http://127.0.0.1:1234/v1/chat/completions");
        assert_eq!(endpoint("http://127.0.0.1:1234/v1/"), "http://127.0.0.1:1234/v1/chat/completions");
        assert_eq!(endpoint("https://servidor"), "https://servidor/v1/chat/completions");
    }

    #[test]
    fn a_key_never_travels_in_the_clear() {
        let setup = Setup { url: "http://servidor.remoto/v1".into(), model: "m".into(), ..Setup::default() };
        assert!(ready(&setup, "secreta").is_err());
        assert!(ready(&setup, "").is_ok());
        let local = Setup { url: "http://127.0.0.1:1234/v1".into(), ..setup.clone() };
        assert!(ready(&local, "secreta").is_ok());
        let secure = Setup { url: "https://servidor.remoto/v1".into(), ..setup };
        assert!(ready(&secure, "secreta").is_ok());
    }
}
