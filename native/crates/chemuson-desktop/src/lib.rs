//! ChemUSON Desktop: editor químico nativo.

pub mod analysis;
pub mod app;
pub mod assistant;
pub mod ballstick;
pub mod canvas;
pub mod chemistry;
pub mod clean;
pub mod clipboard;
pub mod commands;
pub mod diagrams;
pub mod dialogs;
pub mod elemental;
pub mod elements;
pub mod files;
pub mod guide;
pub mod harness;
pub mod icons;
pub mod inspector;
pub mod jobs;
pub mod numbering;
pub mod prefs;
pub mod print;
pub mod raster;
pub mod review;
pub mod runner;
pub mod shell;
pub mod spectra;
pub mod templates;
pub mod theme;
pub mod toolbox;
pub mod updates;
pub mod viewer3d;
pub mod widgets;

pub const APP_ID: &str = "io.github.PJGV333.Chemuson";
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
