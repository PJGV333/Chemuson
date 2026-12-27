//! Lado del proceso auxiliar: atiende una petición JSON por línea.

use std::io::{BufRead, Write};

use serde_json::{json, Value};

/// Argumento con el que la aplicación se vuelve a ejecutar como servicio.
pub const ARGUMENT: &str = "--servicio-quimico";

/// Memoria que puede llegar a reservar una petición descontrolada.
#[cfg(target_os = "linux")]
const MEMORY_LIMIT: u64 = 4 << 30;

fn answer(request: &str, emit: &mut dyn FnMut(&str)) -> String {
    #[cfg(feature = "rdkit")]
    let response = crate::ffi::request(request, emit);
    #[cfg(not(feature = "rdkit"))]
    let response = {
        let _ = (request, emit);
        Some(json!({"ok": false, "error": "rdkit_unavailable"}).to_string())
    };
    response.unwrap_or_else(|| json!({"ok": false, "error": "out_of_memory"}).to_string())
}

/// Atiende peticiones hasta que se cierra la entrada estándar.
///
/// Cada respuesta es una línea; los avisos intermedios llevan la clave
/// `event`, que ninguna respuesta tiene.
pub fn serve() {
    confine();
    let mut output = std::io::stdout().lock();
    for line in std::io::stdin().lock().lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let response = {
            let mut forward = |event: &str| {
                let _ = writeln!(output, "{event}").and_then(|()| output.flush());
            };
            answer(&line, &mut forward)
        };
        if writeln!(output, "{response}").and_then(|()| output.flush()).is_err() {
            break;
        }
    }
}

/// Atiende una petición en este mismo proceso; sólo para pruebas y mediciones.
pub fn answer_here(request: &Value) -> Value {
    serde_json::from_str(&answer(&request.to_string(), &mut |_| {})).unwrap_or_default()
}

/// El servicio muere con la aplicación y no puede agotar la memoria.
fn confine() {
    #[cfg(target_os = "linux")]
    {
        use rustix::process::{
            getppid, set_parent_process_death_signal, setrlimit, Pid, Resource, Rlimit, Signal,
        };
        let _ = set_parent_process_death_signal(Some(Signal::KILL));
        // La aplicación pudo cerrarse antes de pedir la señal.
        if getppid() == Some(Pid::INIT) {
            std::process::exit(0);
        }
        let limit = Rlimit { current: Some(MEMORY_LIMIT), maximum: Some(MEMORY_LIMIT) };
        let _ = setrlimit(Resource::As, limit);
    }
}
