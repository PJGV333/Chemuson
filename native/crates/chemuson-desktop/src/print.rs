//! Impresión: reparte el dibujo en páginas y las entrega al sistema.

use std::path::PathBuf;

use chemuson_document::Rect;
use chemuson_render::pdf::{self, Page, POINTS};
use chemuson_render::Scene;
use egui::{pos2, vec2, Color32, ComboBox, DragValue, Stroke, StrokeKind, TextureHandle, Ui, Vec2};

use serde::{Deserialize, Serialize};

use crate::app::App;
use crate::dialogs::{buttons, heading};
use crate::widgets::{primary, row, secondary, IconButton};

const MM: f64 = 72.0 / 25.4;
/// Papel y sus medidas en milímetros.
const PAPERS: [(&str, f64, f64); 6] = [
    ("A4", 210.0, 297.0),
    ("Carta", 215.9, 279.4),
    ("Oficio", 215.9, 355.6),
    ("A3", 297.0, 420.0),
    ("Tabloide", 279.4, 431.8),
    ("A5", 148.0, 210.0),
];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum What {
    #[default]
    Sheet,
    Drawing,
    Selection,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Setup {
    pub what: What,
    /// Posición en la lista de papeles.
    pub paper: usize,
    pub landscape: bool,
    pub margin_mm: f64,
    /// Reducir lo justo para que quepa en una página.
    pub fit: bool,
    pub percent: f64,
}

impl Default for Setup {
    fn default() -> Self {
        Setup {
            what: What::default(),
            paper: 0,
            landscape: false,
            margin_mm: 10.0,
            fit: true,
            percent: 100.0,
        }
    }
}

impl Setup {
    fn size_mm(&self) -> (f64, f64) {
        let (_, w, h) = PAPERS[self.paper.min(PAPERS.len() - 1)];
        if self.landscape {
            (h, w)
        } else {
            (w, h)
        }
    }

    /// Páginas necesarias para `area`, por filas.
    pub fn pages(&self, area: Rect) -> Vec<Page> {
        let (width, height) = self.size_mm();
        let (width, height, margin) = (width * MM, height * MM, self.margin_mm * MM);
        let (w, h) = ((width - 2.0 * margin).max(36.0), (height - 2.0 * margin).max(36.0));
        let scale = if self.fit {
            // Nunca se amplía: un dibujo pequeño sale a su tamaño.
            (w / area.w).min(h / area.h).min(POINTS)
        } else {
            POINTS * self.percent / 100.0
        };
        // El redondeo no debe crear una página con una tira vacía.
        let count = |length: f64, room: f64| ((length * scale / room - 1e-6).ceil() as usize).clamp(1, 40);
        let (columns, rows) = (count(area.w, w), count(area.h, h));
        let mut pages = Vec::with_capacity(columns * rows);
        for row in 0..rows {
            for column in 0..columns {
                let (x, y) = (column as f64 * w / scale, row as f64 * h / scale);
                let part = Rect::new(
                    area.x + x,
                    area.y + y,
                    (area.w - x).min(w / scale),
                    (area.h - y).min(h / scale),
                );
                // Una sola página se centra; varias se pegan por sus bordes.
                let center = |count, room: f64, length: f64| {
                    margin + if count == 1 { (room - length * scale) / 2.0 } else { 0.0 }
                };
                pages.push(Page {
                    width,
                    height,
                    area: part,
                    left: center(columns, w, part.w),
                    top: center(rows, h, part.h),
                    scale,
                });
            }
        }
        pages
    }
}

#[derive(Default)]
pub struct Job {
    pub setup: Setup,
    page: usize,
    preview: Option<((Setup, usize, u64), TextureHandle)>,
}

impl App {
    pub fn ask_print(&mut self) {
        let chosen = self.tab().is_some_and(|tab| !tab.editor.selection.is_empty());
        let mut setup = self.prefs.print;
        setup.what = if chosen { What::Selection } else { What::Sheet };
        self.dialog = Some(crate::dialogs::Dialog::Print(Box::new(Job { setup, ..Job::default() })));
    }

    /// Lo que se imprime y la zona que ocupa; `None` si está en blanco.
    fn printable(&mut self, what: What) -> Option<(std::sync::Arc<Scene>, Rect)> {
        let editor = &mut self.tab_mut()?.editor;
        let scene = match editor.capture().filter(|_| what == What::Selection) {
            Some(part) => std::sync::Arc::new(chemuson_render::build(part.document())),
            None => editor.scene(),
        };
        let drawn = scene.bounds()?.grown(4.0);
        let sheet = editor.document.settings();
        let area = match what {
            What::Sheet => Rect::new(0.0, 0.0, sheet.paper_width, sheet.paper_height),
            _ => drawn,
        };
        Some((scene, area))
    }

    /// PDF con las páginas tal como se imprimirán.
    pub fn print_pdf(&mut self, setup: Setup) -> Option<Vec<u8>> {
        let name = self.tab()?.name.clone();
        let (scene, area) = self.printable(setup.what)?;
        Some(pdf::write(&scene, &setup.pages(area), None, &name))
    }

    fn print(&mut self, setup: Setup) {
        let Some(pdf) = self.print_pdf(setup) else { return };
        let title = self.tab().map(|tab| tab.name.clone()).unwrap_or_default();
        self.prefs.print = setup;
        self.store_prefs();
        self.work(
            "",
            move |_, _| send(&pdf, &title, setup),
            |app, result| match result {
                Ok(Sent::Printed) => app.say("Enviado a la impresora."),
                Ok(Sent::Opened) => app.say("Abierto en el lector de PDF: imprime desde ahí."),
                Ok(Sent::Cancelled) => {}
                Err(error) => app.fail(format!("No se pudo imprimir: {error}")),
            },
        );
    }
}

enum Sent {
    #[cfg_attr(not(target_os = "linux"), allow(dead_code))]
    Printed,
    Opened,
    #[cfg_attr(not(target_os = "linux"), allow(dead_code))]
    Cancelled,
}

#[cfg(target_os = "linux")]
fn send(pdf: &[u8], title: &str, setup: Setup) -> Result<Sent, String> {
    match portal(pdf, title, setup) {
        Ok(sent) => Ok(sent),
        // Sin portal de impresión queda el lector de PDF del sistema.
        Err(_) => open(pdf, "xdg-open"),
    }
}

#[cfg(not(target_os = "linux"))]
fn send(pdf: &[u8], _: &str, _: Setup) -> Result<Sent, String> {
    open(pdf, if cfg!(windows) { "explorer" } else { "open" })
}

/// Diálogo de impresión del escritorio, el mismo que en las demás aplicaciones.
#[cfg(target_os = "linux")]
fn portal(pdf: &[u8], title: &str, setup: Setup) -> ashpd::Result<Sent> {
    use ashpd::desktop::print::{Orientation, PageSetup, PrintProxy, Settings};
    use ashpd::desktop::ResponseError;
    use std::os::fd::AsFd;

    let file = temporary(pdf)?;
    pollster::block_on(async {
        let proxy = PrintProxy::new().await?;
        let (width, height) = setup.size_mm();
        let side = if setup.landscape { Orientation::Landscape } else { Orientation::Portrait };
        // El formato se describe en vertical y la orientación aparte.
        let page = PageSetup::default()
            .width(width.min(height))
            .height(width.max(height))
            .margin_top(0.0)
            .margin_bottom(0.0)
            .margin_left(0.0)
            .margin_right(0.0)
            .orientation(side);
        let settings = Settings::default().orientation(side);
        let answer = proxy.prepare_print(None, title, settings, page, None, true).await?.response();
        let token = match answer {
            Ok(answer) => answer.token,
            Err(ashpd::Error::Response(ResponseError::Cancelled)) => return Ok(Sent::Cancelled),
            Err(error) => return Err(error),
        };
        match proxy.print(None, title, &file.as_fd(), Some(token), true).await?.response() {
            Err(ashpd::Error::Response(ResponseError::Cancelled)) => Ok(Sent::Cancelled),
            other => other.map(|()| Sent::Printed),
        }
    })
}

/// Archivo sin nombre: desaparece solo cuando deja de usarse.
#[cfg(target_os = "linux")]
fn temporary(bytes: &[u8]) -> std::io::Result<std::fs::File> {
    use std::io::{Seek, Write};
    let path = file_for(bytes)?;
    let mut file = std::fs::File::options().read(true).write(true).open(&path)?;
    std::fs::remove_file(&path)?;
    if let Some(folder) = path.parent() {
        let _ = std::fs::remove_dir(folder);
    }
    file.write_all(bytes)?;
    file.rewind()?;
    Ok(file)
}

/// Escribe el PDF en una carpeta temporal que sólo puede leer el usuario.
fn file_for(bytes: &[u8]) -> std::io::Result<PathBuf> {
    let stamp = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap_or_default();
    let folder = std::env::temp_dir().join(format!("chemuson-{}-{}", std::process::id(), stamp.as_nanos()));
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        std::fs::DirBuilder::new().mode(0o700).create(&folder)?;
    }
    #[cfg(not(unix))]
    std::fs::create_dir(&folder)?;
    let path = folder.join("imprimir.pdf");
    std::fs::write(&path, bytes)?;
    Ok(path)
}

fn open(pdf: &[u8], program: &str) -> Result<Sent, String> {
    let path = file_for(pdf).map_err(|error| error.to_string())?;
    std::process::Command::new(program).arg(&path).spawn().map_err(|error| error.to_string())?;
    Ok(Sent::Opened)
}

/// Devuelve si el diálogo sigue abierto.
pub fn dialog(app: &mut App, ui: &mut Ui, job: &mut Job) -> bool {
    let p = app.palette;
    heading(ui, &p, "Imprimir");
    let chosen = app.tab().is_some_and(|tab| !tab.editor.selection.is_empty());
    let content = app.printable(job.setup.what);
    let pages = content.as_ref().map(|(_, area)| job.setup.pages(*area)).unwrap_or_default();
    job.page = job.page.min(pages.len().saturating_sub(1));
    ui.horizontal_top(|ui| {
        ui.vertical(|ui| {
            ui.set_width(300.0);
            let setup = &mut job.setup;
            row(ui, &p, "Contenido", |ui| {
                ui.vertical(|ui| {
                    ui.selectable_value(&mut setup.what, What::Sheet, "Hoja completa");
                    ui.selectable_value(&mut setup.what, What::Drawing, "Sólo lo dibujado");
                    ui.add_enabled_ui(chosen, |ui| {
                        ui.selectable_value(&mut setup.what, What::Selection, "Selección");
                    });
                });
            });
            row(ui, &p, "Papel", |ui| {
                ComboBox::from_id_salt("papel").selected_text(PAPERS[setup.paper.min(5)].0).show_ui(
                    ui,
                    |ui| {
                        for (index, (name, _, _)) in PAPERS.iter().enumerate() {
                            ui.selectable_value(&mut setup.paper, index, *name);
                        }
                    },
                );
            });
            row(ui, &p, "Orientación", |ui| {
                ui.selectable_value(&mut setup.landscape, false, "Vertical");
                ui.selectable_value(&mut setup.landscape, true, "Horizontal");
            });
            row(ui, &p, "Márgenes", |ui| {
                ui.add(DragValue::new(&mut setup.margin_mm).range(0.0..=50.0).max_decimals(0).suffix(" mm"));
            });
            ui.checkbox(&mut setup.fit, "Reducir para que quepa en una página");
            if !setup.fit {
                row(ui, &p, "Tamaño", |ui| {
                    ui.add(
                        DragValue::new(&mut setup.percent).range(10.0..=400.0).max_decimals(0).suffix(" %"),
                    );
                });
            }
            let text = match pages.first() {
                None => "La hoja está en blanco.".to_owned(),
                Some(page) if pages.len() == 1 => {
                    format!("Una página, al {:.0} % del tamaño real.", page.scale / POINTS * 100.0)
                }
                Some(_) => format!("{} páginas para unir por los márgenes.", pages.len()),
            };
            ui.add_space(6.0);
            ui.label(egui::RichText::new(text).size(12.0).color(p.faint));
        });
        ui.vertical(|ui| preview(app, ui, job, content.as_ref().map(|(scene, _)| scene), &pages));
    });
    buttons(ui, |ui| {
        let accept = ui.add_enabled_ui(!pages.is_empty(), |ui| primary(ui, &p, "Imprimir…").clicked()).inner;
        if accept || (!pages.is_empty() && ui.input(|i| i.key_pressed(egui::Key::Enter))) {
            app.print(job.setup);
            return false;
        }
        !secondary(ui, "Cancelar").clicked()
    })
}

fn preview(app: &App, ui: &mut Ui, job: &mut Job, scene: Option<&std::sync::Arc<Scene>>, pages: &[Page]) {
    let p = app.palette;
    let (rect, _) = ui.allocate_exact_size(vec2(ui.available_width(), 300.0), egui::Sense::hover());
    let (w, h) = job.setup.size_mm();
    let scale = (f64::from(rect.width()) / w).min(f64::from(rect.height()) / h);
    let paper = egui::Rect::from_center_size(rect.center(), vec2((w * scale) as f32, (h * scale) as f32));
    ui.painter().rect(paper, 1, Color32::WHITE, Stroke::new(1.0, p.line_strong), StrokeKind::Outside);
    let (Some(scene), Some(page)) = (scene, pages.get(job.page)) else { return };
    let version = app.tab().map_or(0, |tab| tab.id);
    let key = (job.setup, job.page, version);
    if job.preview.as_ref().map(|(old, _)| *old) != Some(key) {
        let density = f64::from(ui.ctx().pixels_per_point()) * scale / MM;
        let zoom = page.scale * density;
        job.preview = chemuson_render::png::image(scene, page.area, zoom, None).map(|image| {
            let size = [image.width() as usize, image.height() as usize];
            let image = egui::ColorImage::from_rgba_premultiplied(size, image.data());
            (key, ui.ctx().load_texture("página", image, egui::TextureOptions::LINEAR))
        });
    }
    if let Some((_, texture)) = &job.preview {
        let k = scale / MM;
        let corner = paper.min + vec2((page.left * k) as f32, (page.top * k) as f32);
        let size = vec2((page.area.w * page.scale * k) as f32, (page.area.h * page.scale * k) as f32);
        let whole = egui::Rect::from_min_max(egui::Pos2::ZERO, pos2(1.0, 1.0));
        ui.painter().image(texture.id(), egui::Rect::from_min_size(corner, size), whole, Color32::WHITE);
    }
    if pages.len() > 1 {
        ui.horizontal(|ui| {
            ui.add_space((rect.width() / 2.0 - 70.0).max(0.0));
            let button = |icon, name, enabled| IconButton {
                enabled,
                size: Vec2::splat(26.0),
                ..IconButton::new(icon, name)
            };
            if button("chevron-left", "Página anterior", job.page > 0).show(ui, &p).clicked() {
                job.page -= 1;
            }
            ui.label(format!("{} de {}", job.page + 1, pages.len()));
            if button("chevron-right", "Página siguiente", job.page + 1 < pages.len()).show(ui, &p).clicked()
            {
                job.page += 1;
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pages_cover_the_drawing_without_overlap() {
        let sheet = Rect::new(-10.0, 5.0, 800.0, 1000.0);
        let one = Setup::default().pages(sheet);
        assert_eq!(one.len(), 1);
        let printed = (one[0].area.w * one[0].scale, one[0].area.h * one[0].scale);
        assert!(one[0].left >= 28.0 && one[0].left * 2.0 + printed.0 <= one[0].width + 1e-6);
        assert!(one[0].top * 2.0 + printed.1 <= one[0].height + 1e-6);

        let small = Setup::default().pages(Rect::new(0.0, 0.0, 100.0, 50.0));
        assert_eq!(small[0].scale, POINTS);

        let real = Setup { fit: false, percent: 200.0, ..Setup::default() }.pages(sheet);
        // 1200 × 1500 puntos en 538 × 785 útiles: tres columnas y dos filas.
        assert_eq!(real.len(), 6);
        let covered: f64 = real.iter().map(|page| page.area.w * page.area.h).sum();
        assert!((covered - 800_000.0).abs() < 1e-3);
        assert!(real.iter().all(|page| page.scale == POINTS * 2.0));
    }
}
