//! La forma de contestar: el resultado va a la salida estándar, siempre como
//! JSON y siempre con la misma envoltura; lo que es para la persona, al
//! error estándar. Un programa que lea esto puede confiar en la forma.

use serde_json::{json, Value};

/// Versión del contrato de salida. Cambia la primera cifra si algo que ya
/// estaba deja de estar o cambia de significado; la segunda, si se añade.
pub const API: &str = "1.4";

/// Lo que devuelve el programa al sistema. Están documentados: un guion no
/// debe adivinarlos.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Code {
    Fine = 0,
    /// La orden o sus opciones no se entienden.
    Usage = 1,
    /// No se pudo leer lo que se pidió leer.
    Input = 2,
    /// Se leyó, pero no es un documento o una estructura válida.
    Invalid = 3,
    /// La química falló: el motor no pudo con ello.
    Chemistry = 4,
    /// El destino ya existe y nadie autorizó sustituirlo.
    Exists = 5,
    /// No se pudo escribir.
    Output = 6,
}

pub struct Failure {
    pub code: Code,
    pub name: &'static str,
    pub message: String,
    /// Lo que sí se consiguió, cuando un fallo es parcial. Sale junto al
    /// error, para que un guion no tenga que adivinar qué quedó hecho.
    pub details: Value,
}

pub fn failed(code: Code, name: &'static str, message: impl Into<String>) -> Failure {
    Failure { code, name, message: message.into(), details: Value::Null }
}

/// Un fallo que además cuenta lo que se hizo.
pub fn failed_with(code: Code, name: &'static str, message: impl Into<String>, details: Value) -> Failure {
    Failure { details, ..failed(code, name, message) }
}

pub type Answer = Result<Value, Failure>;

thread_local! {
    static WARNINGS: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Algo que quien pregunta tiene que saber aunque la orden salga bien. Va en `warnings`.
pub fn warn(message: String) {
    WARNINGS.with_borrow_mut(|all| all.push(message));
}

fn envelope(order: &str) -> Value {
    json!({"chemuson": {"api": API, "version": env!("CARGO_PKG_VERSION")}, "command": order})
}

/// Escribe la respuesta y devuelve el código de salida.
pub fn finish(order: &str, answer: Answer, pretty: bool, quiet: bool) -> Code {
    let mut out = envelope(order);
    let code = match answer {
        Ok(result) => {
            out["ok"] = json!(true);
            out["result"] = result;
            Code::Fine
        }
        Err(failure) => {
            out["ok"] = json!(false);
            out["error"] = json!({"code": failure.name, "message": failure.message});
            if !failure.details.is_null() {
                out["result"] = failure.details;
            }
            if !quiet {
                eprintln!("{}", failure.message);
            }
            failure.code
        }
    };
    let warnings = WARNINGS.take();
    if !warnings.is_empty() {
        if !quiet {
            warnings.iter().for_each(|warning| eprintln!("{warning}"));
        }
        out["warnings"] = json!(warnings);
    }
    let text = if pretty { serde_json::to_string_pretty(&out).unwrap_or_default() } else { out.to_string() };
    println!("{text}");
    code
}
