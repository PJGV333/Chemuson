//! Portapapeles del sistema.
//!
//! Copiar sólo anuncia los formatos disponibles; cada uno se calcula cuando
//! otra aplicación lo pide, en un hilo propio y a partir de una captura que
//! ya no cambia. Leer ocurre en otro hilo y con un plazo. Así ni un formato
//! lento ni una aplicación que no responde detienen la ventana.

use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::{Arc, OnceLock};
use std::time::Duration;

#[cfg(target_os = "linux")]
mod wayland;
#[cfg(windows)]
mod windows;
#[cfg(target_os = "linux")]
mod x11;

type Producer = Box<dyn Fn() -> Option<Vec<u8>> + Send + Sync>;

/// Un formato que se calcula la primera vez que alguien lo pide.
pub struct Format {
    pub mime: &'static str,
    produce: Producer,
    data: OnceLock<Option<Vec<u8>>>,
}

impl Format {
    pub fn new(mime: &'static str, produce: impl Fn() -> Option<Vec<u8>> + Send + Sync + 'static) -> Format {
        Format { mime, produce: Box::new(produce), data: OnceLock::new() }
    }

    pub fn data(&self) -> Option<&[u8]> {
        self.data
            .get_or_init(|| {
                // Un fallo al generar un formato no debe llevarse los demás.
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| (self.produce)())).ok().flatten()
            })
            .as_deref()
    }
}

/// Lo que se ofrece a otras aplicaciones.
#[derive(Default)]
pub struct Offer {
    pub formats: Vec<Format>,
}

impl Offer {
    /// Formato para un nombre pedido, con los sinónimos de texto habituales.
    #[cfg_attr(windows, allow(dead_code))]
    fn find(&self, mime: &str) -> Option<&Format> {
        let wanted = if is_text(mime) { "text/plain;charset=utf-8" } else { mime };
        self.formats.iter().find(|f| f.mime == wanted)
    }

    /// Nombres que se anuncian.
    #[cfg_attr(windows, allow(dead_code))]
    fn names(&self) -> Vec<&'static str> {
        let mut names = Vec::new();
        for format in &self.formats {
            names.push(format.mime);
            if is_text(format.mime) {
                names.extend(["text/plain", "UTF8_STRING", "STRING", "TEXT"]);
            }
        }
        names
    }
}

fn is_text(mime: &str) -> bool {
    matches!(
        mime,
        "text/plain;charset=utf-8"
            | "text/plain;charset=UTF-8"
            | "text/plain"
            | "UTF8_STRING"
            | "STRING"
            | "TEXT"
    )
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum System {
    Wayland,
    X11,
    Windows,
    /// Sin portapapeles del sistema: sólo se copia dentro de la aplicación.
    None,
}

/// Sistema disponible. Con Wayland sin protocolo de control se usa X11.
pub fn system() -> System {
    static SYSTEM: OnceLock<System> = OnceLock::new();
    *SYSTEM.get_or_init(|| {
        #[cfg(target_os = "linux")]
        {
            if wayland::is_available() {
                return System::Wayland;
            }
            if x11::is_available() {
                return System::X11;
            }
        }
        if cfg!(windows) {
            System::Windows
        } else {
            System::None
        }
    })
}

/// Indica si lo que hay en el portapapeles sigue siendo una copia propia.
#[derive(Clone, Debug)]
pub struct Ownership(Arc<AtomicU32>);

/// Copia propia sin número de serie: su pérdida se avisa.
const HELD: u32 = u32::MAX;
const LOST: u32 = 0;

impl Default for Ownership {
    fn default() -> Self {
        Ownership(Arc::new(AtomicU32::new(HELD)))
    }
}

impl Ownership {
    pub fn is_held(&self) -> bool {
        match self.0.load(Ordering::Acquire) {
            LOST => false,
            HELD => true,
            serial => serial == current_serial(),
        }
    }

    pub fn release(&self) {
        self.0.store(LOST, Ordering::Release);
    }
}

fn current_serial() -> u32 {
    #[cfg(windows)]
    return windows::serial();
    #[cfg(not(windows))]
    HELD
}

/// Publica una copia. Vuelve enseguida; `done` recibe el resultado en otro hilo.
pub fn copy(offer: Offer, done: impl FnOnce(Result<(), String>) + Send + 'static) -> Ownership {
    let ownership = Ownership::default();
    let held = ownership.clone();
    let offer = Arc::new(offer);
    std::thread::Builder::new()
        .name("portapapeles".into())
        .spawn(move || {
            let mut done = Some(done);
            let mut ready = |result| {
                if let Some(done) = done.take() {
                    done(result);
                }
            };
            let result = match system() {
                #[cfg(target_os = "linux")]
                System::Wayland => wayland::serve(offer, &mut || ready(Ok(()))),
                #[cfg(target_os = "linux")]
                System::X11 => x11::serve(offer, &mut || ready(Ok(()))),
                #[cfg(windows)]
                System::Windows => windows::copy(&offer),
                _ => Err("no hay portapapeles del sistema".into()),
            };
            // Si el sistema falla, la copia sigue sirviendo dentro de la aplicación.
            if result.is_ok() {
                held.0.store(if cfg!(windows) { current_serial() } else { LOST }, Ordering::Release);
            }
            ready(result);
        })
        .map_or_else(|error| eprintln!("No se pudo copiar: {error}"), drop);
    ownership
}

/// Contenido leído, con el primer formato de la lista que estaba disponible.
#[derive(Clone, Debug, PartialEq)]
pub struct Content {
    pub mime: String,
    pub data: Vec<u8>,
}

/// Lee en otro hilo el primer formato disponible de `wanted`.
pub fn read(
    wanted: &'static [&'static str],
    limit: Duration,
    done: impl FnOnce(Result<Option<Content>, String>) + Send + 'static,
) {
    std::thread::spawn(move || done(read_now(wanted, limit)));
}

pub fn read_now(wanted: &[&str], limit: Duration) -> Result<Option<Content>, String> {
    match system() {
        #[cfg(target_os = "linux")]
        System::Wayland => wayland::read(wanted, limit),
        #[cfg(target_os = "linux")]
        System::X11 => x11::read(wanted, limit),
        #[cfg(windows)]
        System::Windows => windows::read(wanted, limit),
        _ => Err(format!("no hay portapapeles del sistema (plazo {limit:?}, {} formatos)", wanted.len())),
    }
}

/// Elige según el orden de preferencia de quien lee.
#[cfg_attr(windows, allow(dead_code))]
fn choose<'a>(wanted: &[&str], available: &'a [String]) -> Option<&'a String> {
    wanted.iter().find_map(|w| {
        available.iter().find(|a| *a == w).or_else(|| {
            let text = is_text(w);
            available.iter().find(|a| text && is_text(a))
        })
    })
}

/// `MDLCT`, el formato con el que Windows intercambia archivos MOL: cada línea
/// va precedida de un octeto con su longitud, sin saltos de línea.
#[cfg(any(windows, test))]
fn pack_lines(text: &[u8]) -> Vec<u8> {
    let text = text.strip_suffix(b"\n").unwrap_or(text);
    let mut packed = Vec::with_capacity(text.len() + 1);
    for line in text.split(|byte| *byte == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let line = &line[..line.len().min(255)];
        packed.push(line.len() as u8);
        packed.extend_from_slice(line);
    }
    packed
}

#[cfg(any(windows, test))]
fn unpack_lines(packed: &[u8]) -> Vec<u8> {
    let mut text = Vec::with_capacity(packed.len());
    let mut rest = packed;
    while let Some((length, tail)) = rest.split_first() {
        let length = usize::from(*length).min(tail.len());
        text.extend_from_slice(&tail[..length]);
        text.push(b'\n');
        rest = &tail[length..];
        // Windows puede redondear el tamaño del bloque con ceros.
        if text.ends_with(b"M  END\n") {
            break;
        }
    }
    text
}

#[cfg(test)]
mod packed {
    #[test]
    fn molfile_lines_survive_the_windows_packing() {
        let text = b"\n  ChemUSON\n\n  1  0\nM  END\n";
        let mut packed = super::pack_lines(text);
        assert_eq!(packed[..12], *b"\0\x0a  ChemUSON"[..12].as_ref());
        packed.extend([0, 0, 0]);
        assert_eq!(super::unpack_lines(&packed), text);
    }
}
