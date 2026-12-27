//! Lo único que sale a la red. Nada se envía sin que el usuario lo pida.

use std::time::Duration;

/// Cabecera con la que se presenta el programa. No lleva datos del usuario.
pub const AGENT: &str = concat!("ChemUSON/", env!("CARGO_PKG_VERSION"));

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Trouble {
    /// La dirección no sirve, y el motivo.
    Address(String),
    Timeout,
    /// No se pudo llegar al servidor.
    Unreachable(String),
    /// El servidor contestó con un código de error.
    Status(u16, String),
    /// La respuesta no era la esperada.
    Answer(String),
    TooBig,
}

impl Trouble {
    pub fn message(&self) -> String {
        match self {
            Trouble::Address(detail) => format!("La dirección no es válida: {detail}"),
            Trouble::Timeout => "El servidor no contestó a tiempo.".to_owned(),
            Trouble::Unreachable(detail) => format!("No se pudo conectar: {detail}"),
            Trouble::Status(code, detail) if detail.is_empty() => {
                format!("El servidor contestó con el error {code}.")
            }
            Trouble::Status(code, detail) => format!("El servidor contestó {code}: {detail}"),
            Trouble::Answer(detail) => format!("La respuesta no se entendió: {detail}"),
            Trouble::TooBig => "La respuesta era demasiado grande.".to_owned(),
        }
    }
}

/// Una dirección de servicio: sin credenciales, consulta ni fragmento.
pub struct Address {
    pub url: String,
    pub secure: bool,
    pub local: bool,
}

pub fn check(url: &str) -> Result<Address, Trouble> {
    let bad = |detail: &str| Trouble::Address(detail.to_owned());
    if url != url.trim() || url.is_empty() {
        return Err(bad("escríbela sin espacios alrededor"));
    }
    let (scheme, rest) = url.split_once("://").ok_or_else(|| bad("empieza por https:// o http://"))?;
    let secure = match scheme {
        "https" => true,
        "http" => false,
        _ => return Err(bad("sólo se admiten https:// y http://")),
    };
    if rest.contains(['?', '#']) {
        return Err(bad("no debe llevar «?» ni «#»"));
    }
    let host = rest.split('/').next().unwrap_or_default();
    if host.contains('@') {
        return Err(bad("no escribas usuario ni contraseña en la dirección"));
    }
    if host.is_empty() {
        return Err(bad("falta el servidor"));
    }
    let name = host.rsplit_once(':').map_or(host, |(name, _)| name);
    let name = name.trim_start_matches('[').trim_end_matches(']');
    let local = name.eq_ignore_ascii_case("localhost")
        || name == "::1"
        || name.strip_prefix("127.").is_some_and(|rest| rest.split('.').count() == 3);
    Ok(Address { url: url.to_owned(), secure, local })
}

pub struct Answer {
    pub status: u16,
    pub body: Vec<u8>,
}

/// Petición HTTP sencilla. `limit` corta una respuesta demasiado larga.
pub fn send(
    url: &str,
    headers: &[(&str, &str)],
    body: Option<&[u8]>,
    timeout: Duration,
    limit: usize,
) -> Result<Answer, Trouble> {
    let address = check(url)?;
    let config = ureq::Agent::config_builder()
        .timeout_global(Some(timeout))
        .user_agent(AGENT)
        .max_redirects(0)
        .http_status_as_error(false);
    #[cfg(not(windows))]
    let config = config.tls_config(
        ureq::tls::TlsConfig::builder()
            .provider(ureq::tls::TlsProvider::Rustls)
            .root_certs(ureq::tls::RootCerts::PlatformVerifier)
            .build(),
    );
    #[cfg(windows)]
    let config = config.tls_config(
        ureq::tls::TlsConfig::builder()
            .provider(ureq::tls::TlsProvider::NativeTls)
            .root_certs(ureq::tls::RootCerts::PlatformVerifier)
            .build(),
    );
    let agent: ureq::Agent = config.build().into();
    let answer = match body {
        Some(body) => {
            let mut request = agent.post(&address.url);
            for (name, value) in headers {
                request = request.header(*name, *value);
            }
            request.send(body)
        }
        None => {
            let mut request = agent.get(&address.url);
            for (name, value) in headers {
                request = request.header(*name, *value);
            }
            request.call()
        }
    };
    let mut answer = answer.map_err(|error| match error {
        ureq::Error::Timeout(_) => Trouble::Timeout,
        other => Trouble::Unreachable(other.to_string()),
    })?;
    let status = answer.status().as_u16();
    use std::io::Read;
    let mut reader = answer.body_mut().as_reader().take(limit as u64 + 1);
    let mut bytes = Vec::new();
    std::io::copy(&mut reader, &mut bytes).map_err(|error| Trouble::Unreachable(error.to_string()))?;
    if bytes.len() > limit {
        return Err(Trouble::TooBig);
    }
    Ok(Answer { status, body: bytes })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn addresses_are_checked_before_anything_leaves() {
        assert!(check("https://api.ejemplo.org/v1").unwrap().secure);
        assert!(check("http://127.0.0.1:1234/v1").unwrap().local);
        assert!(check("http://localhost:8080/v1").unwrap().local);
        assert!(!check("http://192.168.1.4:8080/v1").unwrap().local);
        for wrong in [
            "ftp://servidor/v1",
            "servidor/v1",
            "https://usuario:clave@servidor/v1",
            "https://servidor/v1?clave=1",
            " https://servidor/v1",
            "https://",
        ] {
            assert!(matches!(check(wrong), Err(Trouble::Address(_))), "{wrong}");
        }
    }
}
