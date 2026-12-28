//! `iconos <carpeta>` — la hoja de contactos de todos los iconos, en los dos
//! temas y a cuatro escalas, para mirarlos de verdad.
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_desktop::theme::Appearance;
use egui::{Rect, Vec2};

fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    let out = std::env::args().nth(1).expect("carpeta de salida");
    std::fs::create_dir_all(&out).expect("carpeta");
    let names: Vec<&str> = chemuson_desktop::icons::names().collect();
    println!("{} iconos", names.len());
    for (dark, theme) in [(false, "claro"), (true, "oscuro")] {
        for scale in [1.0_f32, 1.25, 1.5, 2.0] {
            let folder = std::env::temp_dir().join(format!("chemuson-iconos-{}", std::process::id()));
            std::fs::create_dir_all(&folder).expect("carpeta");
            let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
            app.prefs.appearance = if dark { Appearance::Dark } else { Appearance::Light };
            let columns = 10;
            let rows = names.len().div_ceil(columns);
            let (cell, pad) = (74.0_f32, 18.0_f32);
            let width = columns as f32 * cell + 2.0 * pad;
            let height = rows as f32 * cell + 2.0 * pad;
            let mut h = Harness::new(app, width, height, scale);
            // Una pasada para que el tema se aplique antes de pintar.
            h.frame();
            let p = h.app.palette;
            let names = names.clone();
            h.draw(move |ui| {
                let origin = ui.max_rect().min + Vec2::splat(pad);
                ui.painter().rect_filled(ui.max_rect(), 0.0, p.panel);
                for (i, name) in names.iter().enumerate() {
                    let (row, column) = (i / columns, i % columns);
                    let at = origin + Vec2::new(column as f32 * cell, row as f32 * cell);
                    let box_rect = Rect::from_min_size(at, Vec2::splat(cell - 8.0));
                    ui.painter().rect_filled(box_rect, 6.0, p.field);
                    let icon =
                        Rect::from_center_size(box_rect.center() - Vec2::new(0.0, 7.0), Vec2::splat(22.0));
                    chemuson_desktop::icons::paint(ui, name, icon, p.text);
                    let font = egui::FontId::proportional(7.5);
                    let text: String = name.chars().take(14).collect();
                    ui.painter().text(
                        box_rect.center_bottom() - Vec2::new(0.0, 6.0),
                        egui::Align2::CENTER_CENTER,
                        text,
                        font,
                        p.soft,
                    );
                }
            });

            let percent = (scale * 100.0).round() as i32;
            let path = format!("{out}/iconos-{theme}-{percent}.png");
            std::fs::write(&path, h.png()).expect("escribir");
            println!("{path}");
            let _ = std::fs::remove_dir_all(&folder);
        }
    }
}
