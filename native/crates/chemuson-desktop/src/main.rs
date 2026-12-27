#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]

use std::path::PathBuf;

use chemuson_desktop::{app::App, files::Folders, runner, VERSION};

fn main() {
    let mut paths = Vec::new();
    for argument in std::env::args_os().skip(1) {
        match argument.to_str() {
            Some("--version" | "-V") => {
                println!("ChemUSON {VERSION}");
                return;
            }
            Some("--help" | "-h") => {
                println!("Uso: chemuson-desktop [archivo.cmsn …]\n\n  --version   muestra la versión");
                return;
            }
            _ => paths.push(PathBuf::from(argument)),
        }
    }
    let mut app = App::new(Folders::of_user());
    for path in paths {
        app.open_path(&path);
    }
    if let Err(error) = runner::run(app) {
        eprintln!("ChemUSON no pudo iniciarse: {error}");
        std::process::exit(1);
    }
}
