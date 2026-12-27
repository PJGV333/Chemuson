//! Carpetas de la aplicación, recuperación tras un cierre inesperado y diálogos de archivo.

use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, Sender};
use std::time::SystemTime;

use chemuson_document::persistence::write_atomic;
use serde::{Deserialize, Serialize};

use crate::prefs::Prefs;

#[derive(Clone, Debug)]
pub struct Folders {
    pub config: PathBuf,
    pub state: PathBuf,
}

fn home() -> PathBuf {
    let var = if cfg!(windows) { "USERPROFILE" } else { "HOME" };
    std::env::var_os(var).map(PathBuf::from).unwrap_or_else(std::env::temp_dir)
}

fn folder(variable: &str, fallback: &str) -> PathBuf {
    let base = std::env::var_os(variable).map(PathBuf::from).filter(|p| p.is_absolute());
    base.unwrap_or_else(|| home().join(fallback)).join("chemuson-desktop")
}

impl Folders {
    pub fn of_user() -> Folders {
        if cfg!(windows) {
            let base = folder("APPDATA", "AppData/Roaming");
            return Folders { state: base.join("state"), config: base };
        }
        if cfg!(target_os = "macos") {
            let base = home().join("Library/Application Support/chemuson-desktop");
            return Folders { state: base.join("state"), config: base };
        }
        Folders {
            config: folder("XDG_CONFIG_HOME", ".config"),
            state: folder("XDG_STATE_HOME", ".local/state"),
        }
    }

    pub fn load_prefs(&self) -> Prefs {
        let path = self.config.join("preferencias.json");
        let Ok(bytes) = std::fs::read(&path) else { return Prefs::default() };
        serde_json::from_slice(&bytes).unwrap_or_else(|_| {
            // Se conserva el archivo dañado por si se puede rescatar a mano.
            let _ = std::fs::rename(&path, path.with_extension("json.dañado"));
            Prefs::default()
        })
    }

    pub fn save_prefs(&self, prefs: &Prefs) -> std::io::Result<()> {
        std::fs::create_dir_all(&self.config)?;
        let text = serde_json::to_string_pretty(prefs).map_err(std::io::Error::other)?;
        write_atomic(&self.config.join("preferencias.json"), text.as_bytes())
    }

    fn recovery(&self) -> PathBuf {
        self.state.join("recuperacion")
    }

    pub fn recovery_file(&self, tab: u64) -> PathBuf {
        self.recovery().join(format!("{}-{tab}.cmsn", std::process::id()))
    }

    /// Copias de sesiones que no terminaron bien, de la más reciente a la más antigua.
    pub fn recoverable(&self) -> Vec<Recovery> {
        let Ok(entries) = std::fs::read_dir(self.recovery()) else { return Vec::new() };
        let mut found: Vec<Recovery> = entries
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.extension().is_some_and(|e| e == "cmsn"))
            .filter_map(|file| {
                let name = file.file_stem()?.to_str()?;
                let process: u32 = name.split('-').next()?.parse().ok()?;
                if process == std::process::id() || is_running(process) {
                    return None;
                }
                let saved = std::fs::metadata(&file).and_then(|m| m.modified()).ok()?;
                let note = std::fs::read(file.with_extension("json")).ok();
                let note: Note = note.and_then(|b| serde_json::from_slice(&b).ok()).unwrap_or_default();
                Some(Recovery { file, original: note.original, name: note.name, saved })
            })
            .collect();
        found.sort_by_key(|r| std::cmp::Reverse(r.saved));
        found
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
struct Note {
    name: String,
    original: Option<PathBuf>,
}

#[derive(Clone, Debug)]
pub struct Recovery {
    pub file: PathBuf,
    pub original: Option<PathBuf>,
    pub name: String,
    pub saved: SystemTime,
}

impl Recovery {
    pub fn discard(&self) {
        discard(&self.file);
    }
    pub fn age(&self) -> String {
        let seconds = self.saved.elapsed().map_or(0, |d| d.as_secs());
        match seconds {
            0..=59 => "hace un momento".into(),
            60..=3599 => format!("hace {} min", seconds / 60),
            3600..=86_399 => format!("hace {} h", seconds / 3600),
            _ => format!("hace {} días", seconds / 86_400),
        }
    }
}

pub fn write_recovery(file: &Path, name: &str, original: Option<&Path>, text: &str) -> std::io::Result<()> {
    if let Some(folder) = file.parent() {
        std::fs::create_dir_all(folder)?;
    }
    let note = Note { name: name.into(), original: original.map(PathBuf::from) };
    write_atomic(file, text.as_bytes())?;
    write_atomic(&file.with_extension("json"), &serde_json::to_vec(&note).map_err(std::io::Error::other)?)
}

pub fn discard(file: &Path) {
    let _ = std::fs::remove_file(file);
    let _ = std::fs::remove_file(file.with_extension("json"));
}

/// El proceso sigue vivo y es otra ventana de ChemUSON.
fn is_running(process: u32) -> bool {
    if cfg!(target_os = "linux") {
        std::fs::read_to_string(format!("/proc/{process}/cmdline")).is_ok_and(|c| c.contains("chemuson"))
    } else {
        false
    }
}

/// Lo que se quiere hacer con la ruta elegida.
#[derive(Clone, Debug, PartialEq)]
pub enum Purpose {
    Open,
    SaveAs { tab: u64, then: AfterSave },
    Export { tab: u64, format: &'static str },
    Image,
    ImportTemplates,
    ExportTemplates,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum AfterSave {
    #[default]
    Nothing,
    CloseTab,
    Quit,
}

pub struct Chooser {
    sender: Sender<(Purpose, Vec<PathBuf>)>,
    pub chosen: Receiver<(Purpose, Vec<PathBuf>)>,
    /// Sólo hay un diálogo del sistema a la vez.
    pub busy: bool,
}

impl Default for Chooser {
    fn default() -> Self {
        let (sender, chosen) = std::sync::mpsc::channel();
        Chooser { sender, chosen, busy: false }
    }
}

pub type Filter = (&'static str, &'static [&'static str]);

pub struct Question {
    pub purpose: Purpose,
    pub title: &'static str,
    pub filters: Vec<Filter>,
    pub folder: Option<PathBuf>,
    /// Con nombre es para guardar; sin él, para abrir.
    pub name: Option<String>,
}

impl Chooser {
    /// El diálogo vive en otro hilo: la ventana sigue respondiendo.
    pub fn ask(&mut self, question: Question, ctx: &egui::Context) {
        if self.busy {
            return;
        }
        self.busy = true;
        let (sender, ctx) = (self.sender.clone(), ctx.clone());
        std::thread::spawn(move || {
            let mut dialog = rfd::FileDialog::new().set_title(question.title);
            for (name, extensions) in &question.filters {
                dialog = dialog.add_filter(*name, extensions);
            }
            if let Some(folder) = question.folder.filter(|f| f.is_dir()) {
                dialog = dialog.set_directory(folder);
            }
            let paths = match question.name {
                Some(name) => dialog.set_file_name(name).save_file().into_iter().collect(),
                None => dialog.pick_files().unwrap_or_default(),
            };
            let _ = sender.send((question.purpose, paths));
            ctx.request_repaint();
        });
    }
}
