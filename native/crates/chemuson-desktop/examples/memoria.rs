//! Dónde se va la memoria, paso a paso.
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;

fn rss() -> f64 {
    let text = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    text.lines()
        .find_map(|l| l.strip_prefix("VmRSS:"))
        .and_then(|v| v.split_whitespace().next()?.parse::<f64>().ok())
        .map_or(0.0, |k| (k / 1024.0 * 100.0).round() / 100.0)
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|a| a == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    let folder = std::env::temp_dir().join(format!("chemuson-memoria-{}", std::process::id()));
    println!("al empezar: {:.2} MiB", rss());
    let app = App::new(Folders { config: folder.join("c"), state: folder.join("s") });
    println!("aplicación creada: {:.2} MiB", rss());
    let mut h = Harness::new(app, 1600.0, 900.0, 1.0);
    h.settle();
    println!("ventana vacía: {:.2} MiB", rss());
    h.app.insert_structure(b"C[C@H](O)C(=O)O".to_vec(), |_, e| panic!("{e}"));
    for _ in 0..200 {
        h.frame();
        h.app.wait_for_jobs();
        if h.app.tab().is_some_and(|t| !t.editor.document.graph().is_empty()) {
            break;
        }
    }
    h.settle();
    println!("con el láctico dibujado: {:.2} MiB", rss());
    for id in [
        "edit.select_all",
        "edit.copy",
        "edit.paste",
        "edit.undo",
        "edit.duplicate",
        "edit.undo",
        "arrange.left_90",
        "edit.undo",
        "structure.clean",
        "file.save",
    ] {
        let Some(command) = chemuson_desktop::commands::COMMANDS.iter().find(|c| c.id == id) else {
            continue;
        };
        h.app.run(command);
        h.frame();
        h.app.wait_for_jobs();
        h.settle();
        println!("tras {id}: {:.2} MiB", rss());
    }
    for panel in [
        chemuson_desktop::prefs::Panel::Analysis,
        chemuson_desktop::prefs::Panel::Spectra,
        chemuson_desktop::prefs::Panel::Issues,
    ] {
        h.app.show_panel(panel);
        h.settle();
        h.app.wait_for_jobs();
        h.settle();
        println!("tras el panel {panel:?}: {:.2} MiB", rss());
    }
    // Lo que hace el banco de medidas y aquí faltaba.
    let at = h.at(0.0, 0.0);
    for _ in 0..6 {
        h.drag(&[at, egui::pos2(at.x + 60.0, at.y + 30.0)]);
    }
    h.settle();
    println!("tras arrastrar: {:.2} MiB", rss());
    h.app.editor(|e| e.set_tool(chemuson_editor::Tool::Lasso));
    let corner = h.at(-200.0, -200.0);
    for _ in 0..6 {
        h.drag(&[
            corner,
            egui::pos2(corner.x + 300.0, corner.y + 60.0),
            egui::pos2(corner.x + 340.0, corner.y + 300.0),
        ]);
    }
    h.settle();
    println!("tras el lazo: {:.2} MiB", rss());
    let shot = h.png();
    println!("tras una captura ({} bytes): {:.2} MiB", shot.len(), rss());
    h.app.new_tab();
    h.app.insert_structure(b"CCO".to_vec(), |_, e| panic!("{e}"));
    for _ in 0..200 {
        h.frame();
        h.app.wait_for_jobs();
        if h.app.tab().is_some_and(|t| !t.editor.document.graph().is_empty()) {
            break;
        }
    }
    h.settle();
    println!("con dos documentos: {:.2} MiB", rss());
    for id in ["copy.png", "copy.svg", "copy.emf"] {
        if let Some(command) = chemuson_desktop::commands::COMMANDS.iter().find(|c| c.id == id) {
            h.app.run(command);
            h.settle();
            println!("tras {id}: {:.2} MiB", rss());
        }
    }
    let _ = std::fs::remove_dir_all(&folder);
}
