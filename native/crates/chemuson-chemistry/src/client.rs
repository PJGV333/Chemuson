//! Lado de la aplicación: lanza procesos auxiliares y les hace peticiones.
//!
//! [`Service::request`] bloquea a quien la llama y está pensada para hilos de
//! trabajo. Un cálculo que se cancela, tarda demasiado o termina mal se lleva
//! consigo su proceso; la siguiente petición empieza con otro.

use std::io::{BufRead, BufReader, Write};
use std::path::PathBuf;
use std::process::{Child, ChildStdin, Command, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, RecvTimeoutError, Sender};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, PoisonError};
use std::time::{Duration, Instant};

use serde_json::Value;

/// Cada cuánto se mira si alguien canceló.
const POLL: Duration = Duration::from_millis(15);

/// Un proceso sin uso ocupa memoria: se cierra pasado este tiempo.
const IDLE: Duration = Duration::from_secs(90);

/// Orden de abandonar un cálculo. Se comparte clonándola.
#[derive(Clone, Debug, Default)]
pub struct Cancel(Arc<AtomicBool>);

impl Cancel {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Fault {
    Cancelled,
    Timeout,
    /// No se pudo iniciar el proceso.
    Start(String),
    /// Terminó sin responder.
    Crashed,
    /// El servicio respondió con un error: código y detalle.
    Refused(String, String),
}

impl Fault {
    pub fn code(&self) -> &str {
        match self {
            Fault::Cancelled => "cancelled",
            Fault::Timeout => "timeout",
            Fault::Start(_) => "worker_start_failed",
            Fault::Crashed => "worker_no_response",
            Fault::Refused(code, _) => code,
        }
    }
}

impl std::fmt::Display for Fault {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Fault::Cancelled => write!(f, "Cálculo cancelado."),
            Fault::Timeout => write!(f, "El cálculo superó el tiempo límite."),
            Fault::Start(error) => write!(f, "No se pudo iniciar el servicio químico: {error}"),
            Fault::Crashed => write!(f, "El servicio químico terminó de forma inesperada."),
            Fault::Refused(code, detail) => {
                write!(f, "{}", explanation(code))?;
                if detail.is_empty() || detail == code {
                    Ok(())
                } else {
                    write!(f, " ({detail})")
                }
            }
        }
    }
}

impl std::error::Error for Fault {}

fn explanation(code: &str) -> String {
    let (kind, rest) = code.split_once(':').unwrap_or((code, ""));
    let text = match kind {
        "rdkit_unavailable" => "Esta compilación no incluye RDKit.",
        "invalid_input" | "invalid_smiles" => "RDKit no reconoce la estructura.",
        "empty_input" | "empty_graph" | "empty_smiles" => "No hay ninguna estructura.",
        "stereochemistry_conflict" => "El R/S o E/Z guardado contradice al dibujo.",
        "unsupported_stereochemistry" => "La estructura tiene estereoquímica que no se puede comprobar.",
        "sanitize_failed" => "La estructura tiene una valencia imposible.",
        "out_of_memory" => "El cálculo necesita demasiada memoria.",
        _ => return format!("El cálculo no se completó: {code}"),
    };
    if rest.is_empty() {
        text.to_owned()
    } else {
        format!("{text} ({rest})")
    }
}

/// Lanza un proceso desde un hilo que dura tanto como la aplicación.
///
/// Linux avisa al auxiliar de la muerte del *hilo* que lo creó, no de la del
/// proceso: creado desde el hilo de un cálculo, moriría al terminar este.
fn launch(command: Command) -> std::io::Result<Child> {
    type Order = (Command, Sender<std::io::Result<Child>>);
    static LAUNCHER: OnceLock<Mutex<Sender<Order>>> = OnceLock::new();
    let launcher = LAUNCHER.get_or_init(|| {
        let (sender, orders) = mpsc::channel::<Order>();
        let _ = std::thread::Builder::new().name("lanzador".into()).spawn(move || {
            for (mut command, reply) in orders {
                let _ = reply.send(command.spawn());
            }
        });
        Mutex::new(sender)
    });
    let gone = || std::io::Error::other("no se pudo crear el proceso auxiliar");
    let (reply, child) = mpsc::channel();
    launcher.lock().unwrap_or_else(PoisonError::into_inner).send((command, reply)).map_err(|_| gone())?;
    child.recv().map_err(|_| gone())?
}

struct Helper {
    child: Child,
    input: ChildStdin,
    lines: Receiver<String>,
    used: Instant,
}

impl Drop for Helper {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

#[derive(Debug)]
struct Launcher {
    program: PathBuf,
    arguments: Vec<String>,
}

/// Procesos auxiliares de la aplicación. Se comparte clonándolo.
#[derive(Clone)]
pub struct Service {
    launcher: Arc<Launcher>,
    idle: Arc<Mutex<Vec<Helper>>>,
}

impl Service {
    /// Servicio que vuelve a ejecutar esta misma aplicación.
    pub fn of_this_program() -> std::io::Result<Self> {
        Ok(Self::new(std::env::current_exe()?, vec![crate::worker::ARGUMENT.to_owned()]))
    }

    pub fn new(program: PathBuf, arguments: Vec<String>) -> Self {
        Service { launcher: Arc::new(Launcher { program, arguments }), idle: Arc::default() }
    }

    fn idle(&self) -> MutexGuard<'_, Vec<Helper>> {
        self.idle.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn start(&self) -> Result<Helper, Fault> {
        let failed = |error: std::io::Error| Fault::Start(error.to_string());
        let mut command = Command::new(&self.launcher.program);
        command.args(&self.launcher.arguments);
        command.stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::null());
        #[cfg(windows)]
        {
            use std::os::windows::process::CommandExt;
            const CREATE_NO_WINDOW: u32 = 0x0800_0000;
            command.creation_flags(CREATE_NO_WINDOW);
        }
        let mut child = launch(command).map_err(failed)?;
        let (Some(input), Some(output)) = (child.stdin.take(), child.stdout.take()) else {
            return Err(Fault::Crashed);
        };
        let (sender, lines) = mpsc::channel();
        let helper = Helper { child, input, lines, used: Instant::now() };
        std::thread::Builder::new()
            .name("servicio químico".into())
            .spawn(move || {
                for line in BufReader::new(output).lines() {
                    let Ok(line) = line else { break };
                    if sender.send(line).is_err() {
                        break;
                    }
                }
            })
            .map_err(failed)?;
        Ok(helper)
    }

    /// Procesos en espera, para comprobar que se reutilizan.
    pub fn waiting(&self) -> Vec<u32> {
        self.idle().iter().map(|helper| helper.child.id()).collect()
    }

    /// Cierra los procesos que llevan un rato sin usarse.
    pub fn close_idle(&self) {
        self.idle().retain(|helper| helper.used.elapsed() < IDLE);
    }

    /// Deja un proceso preparado para que la primera petición no espere.
    pub fn warm_up(&self) {
        if self.idle().is_empty() {
            let _ = self.request(&serde_json::json!({"mode": "diagnostics"}), Duration::from_secs(10));
        }
    }

    pub fn request(&self, request: &Value, limit: Duration) -> Result<Value, Fault> {
        self.request_with(request, limit, &Cancel::new(), |_| {})
    }

    /// Hace una petición y espera la respuesta; `event` recibe los avisos
    /// intermedios de los cálculos largos.
    pub fn request_with(
        &self,
        request: &Value,
        limit: Duration,
        cancel: &Cancel,
        mut event: impl FnMut(Value),
    ) -> Result<Value, Fault> {
        let deadline = Instant::now() + limit;
        if cancel.is_cancelled() {
            return Err(Fault::Cancelled);
        }
        let line = format!("{request}\n");
        let waiting = self.idle().pop();
        // Uno que estaba en espera pudo morir por su cuenta: merece otro intento.
        let mut spare = waiting.is_some();
        let mut helper = match waiting {
            Some(helper) => helper,
            None => self.start()?,
        };
        if helper.input.write_all(line.as_bytes()).and_then(|()| helper.input.flush()).is_err() {
            spare = false;
            helper = self.start()?;
            helper
                .input
                .write_all(line.as_bytes())
                .and_then(|()| helper.input.flush())
                .map_err(|_| Fault::Crashed)?;
        }
        loop {
            if cancel.is_cancelled() {
                return Err(Fault::Cancelled);
            }
            let left = deadline.saturating_duration_since(Instant::now());
            if left.is_zero() {
                return Err(Fault::Timeout);
            }
            let received = match helper.lines.recv_timeout(left.min(POLL)) {
                Ok(line) => line,
                Err(RecvTimeoutError::Timeout) => continue,
                Err(RecvTimeoutError::Disconnected) if spare => {
                    spare = false;
                    helper = self.start()?;
                    let sent = helper.input.write_all(line.as_bytes()).and_then(|()| helper.input.flush());
                    sent.map_err(|_| Fault::Crashed)?;
                    continue;
                }
                Err(RecvTimeoutError::Disconnected) => return Err(Fault::Crashed),
            };
            let Ok(answer) = serde_json::from_str::<Value>(&received) else { return Err(Fault::Crashed) };
            spare = false;
            if answer.get("event").is_some() {
                event(answer);
                continue;
            }
            helper.used = Instant::now();
            self.idle().push(helper);
            return if answer["ok"].as_bool() == Some(true) {
                Ok(answer)
            } else {
                let field = |key: &str| answer[key].as_str().unwrap_or_default().to_owned();
                Err(Fault::Refused(field("error"), field("detail")))
            };
        }
    }
}
