//! Panel de espectros estimados: ¹H, ¹³C y los dos picos de masas.
//!
//! Lo que se muestra son desplazamientos típicos de cada entorno químico, no
//! un espectro simulado ni medido. El panel lo dice en su primera línea y
//! cada señal lleva su confianza, que es baja a propósito.

use chemuson_chemistry::spectra::{self, MassPeak, Peak, Spectra};
use chemuson_document::Selection;
use egui::{Sense, Ui, Vec2};

use crate::app::App;
use crate::inspector::title;
use crate::widgets::section;

/// Lo que hay que decir siempre, en el panel y en lo que se copia.
pub const CAVEAT: &str = "Desplazamientos típicos de cada entorno. No son datos experimentales ni \
                          un espectro simulado: no dicen multiplicidad ni acoplamiento.";

/// Qué pestaña del panel se está mirando.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Which {
    #[default]
    Proton,
    Carbon,
    Mass,
}

pub fn show(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    // La masa exacta sale del análisis de **este** dibujo, esté o no abierto su panel.
    app.update_analysis();
    let Some(tab) = app.tab() else {
        return title(ui, app, "Espectros", "Abre un documento para ver las señales estimadas.");
    };
    let graph = crate::chemistry::chosen(&tab.editor.document, &tab.editor.selection);
    if graph.is_empty() {
        return title(ui, app, "Espectros", "Dibuja una estructura para ver las señales estimadas.");
    }
    let mass = app.current_analysis().and_then(|value| value["exact_mass"].as_f64());
    let spectra = spectra::estimate(&graph, mass);
    title(ui, app, "Espectros estimados", "");
    ui.add_space(2.0);
    ui.label(egui::RichText::new(CAVEAT).size(12.0).color(p.soft));
    ui.add_space(4.0);
    ui.horizontal(|ui| {
        for (which, name) in [(Which::Proton, "¹H"), (Which::Carbon, "¹³C"), (Which::Mass, "Masas")] {
            let on = app.prefs.spectra == which;
            if ui.selectable_label(on, name).clicked() {
                app.prefs.spectra = which;
            }
        }
    });
    match app.prefs.spectra {
        Which::Proton => signals(app, ui, &spectra.proton, "SEÑALES DE ¹H (δ, ppm)"),
        Which::Carbon => signals(app, ui, &spectra.carbon, "SEÑALES DE ¹³C (δ, ppm)"),
        Which::Mass => masses(app, ui, &spectra.mass),
    }
    ui.add_space(8.0);
    ui.label(
        egui::RichText::new(format!("Confianza media de la estimación: {:.2}", spectra.confidence))
            .size(11.5)
            .color(p.faint),
    );
    ui.add_space(6.0);
    if ui.button("Copiar tabla").clicked() {
        app.copy_text(table_text(&spectra, app.prefs.spectra));
        app.say("Tabla copiada");
    }
}

/// Una señal por desplazamiento, sumando los hidrógenos equivalentes, y
/// debajo los átomos que la producen: al pulsarlos se seleccionan en el
/// dibujo, como hacía la versión anterior.
fn signals(app: &mut App, ui: &mut Ui, peaks: &[Peak], heading: &str) {
    let p = app.palette;
    if peaks.is_empty() {
        ui.add_space(8.0);
        ui.label(
            egui::RichText::new("Esta estructura no da ninguna señal de esta clase.")
                .size(12.0)
                .color(p.soft),
        );
        return;
    }
    section(ui, &p, heading);
    let highest = peaks.iter().map(|peak| peak.shift).fold(0.0_f64, f64::max).max(1.0);
    let mut sorted: Vec<&Peak> = peaks.iter().collect();
    sorted.sort_by(|a, b| b.shift.total_cmp(&a.shift).then(a.atom.cmp(&b.atom)));
    let mut chosen = None;
    for group in spectra::grouped(peaks) {
        let (shift, hydrogens, environment, _) = group;
        let (rect, response) = ui.allocate_exact_size(Vec2::new(ui.available_width(), 20.0), Sense::click());
        let wanted: Vec<_> =
            sorted.iter().filter(|peak| peak.shift == shift && peak.environment == environment).collect();
        let count = wanted.len();
        let text = match hydrogens {
            0 => format!("{shift:.1}  {environment}"),
            1 => format!("{shift:.2}  1 H  {environment}"),
            n => format!("{shift:.2}  {n} H  {environment}"),
        };
        response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, text.clone()));
        if response.clicked() {
            chosen = Some(wanted.iter().map(|peak| peak.atom).collect::<std::collections::BTreeSet<_>>());
        }
        let lit = response.hovered();
        let paint = ui.painter();
        if lit {
            paint.rect_filled(rect.expand2(Vec2::new(4.0, 0.0)), 4, p.hover);
        }
        // Una rayita en la posición del desplazamiento, para ver de un
        // vistazo dónde cae: es una escala, no un espectro.
        let scale = egui::Rect::from_min_max(
            egui::pos2(rect.max.x - 72.0, rect.center().y - 6.0),
            egui::pos2(rect.max.x, rect.center().y + 6.0),
        );
        paint.hline(scale.x_range(), scale.center().y, egui::Stroke::new(1.0, p.line));
        let at = scale.max.x - (shift / highest) as f32 * scale.width();
        paint.vline(at, scale.y_range(), egui::Stroke::new(2.0, p.accent));
        let font = egui::FontId::proportional(12.0);
        // El texto se corta antes de la escala: con un entorno de nombre
        // largo, si no, la rayita le cae encima.
        let mut job = egui::text::LayoutJob::simple_singleline(text.clone(), font.clone(), p.text);
        let room = (scale.min.x - rect.min.x - 24.0).max(40.0);
        job.wrap = egui::text::TextWrapping::truncate_at_width(room);
        let galley = paint.layout_job(job);
        paint.galley(
            egui::Align2::LEFT_CENTER.align_size_within_rect(galley.size(), rect).min,
            galley,
            p.text,
        );
        if count > 1 {
            let note = format!("×{count}");
            paint.text(
                egui::pos2(scale.min.x - 8.0, rect.center().y),
                egui::Align2::RIGHT_CENTER,
                note,
                font,
                p.faint,
            );
        }
    }
    if let Some(atoms) = chosen {
        app.editor(|editor| editor.select(Selection { atoms, ..Default::default() }));
        app.say(match app.prefs.spectra {
            Which::Carbon => "Carbonos de esta señal seleccionados",
            _ => "Átomos de esta señal seleccionados",
        });
    }
}

fn masses(app: &mut App, ui: &mut Ui, peaks: &[MassPeak]) {
    let p = app.palette;
    if peaks.is_empty() {
        ui.add_space(8.0);
        ui.label(
            egui::RichText::new(
                "Los picos de masas salen de la masa monoisotópica, que calcula el panel de \
                 análisis. Ábrelo una vez y vuelve aquí.",
            )
            .size(12.0)
            .color(p.soft),
        );
        return;
    }
    section(ui, &p, "PICOS DE MASAS (m/z)");
    for peak in peaks {
        let (rect, response) = ui.allocate_exact_size(Vec2::new(ui.available_width(), 20.0), Sense::hover());
        let text = format!("{:.4}  {} (z = {:+})", peak.mz, peak.label, peak.charge);
        response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Label, true, text.clone()));
        let font = egui::FontId::proportional(12.0);
        let paint = ui.painter();
        paint.text(rect.left_center(), egui::Align2::LEFT_CENTER, &text, font.clone(), p.text);
        paint.text(
            rect.right_center(),
            egui::Align2::RIGHT_CENTER,
            format!("{:.0} %", peak.intensity),
            font,
            p.soft,
        );
    }
    ui.add_space(6.0);
    ui.label(
        egui::RichText::new(
            "Sólo el ion molecular y su protonado, o el ion dibujado. No se predice ninguna fragmentación.",
        )
        .size(11.5)
        .color(p.faint),
    );
    let _ = app;
}

/// Lo que se copia: texto separado por tabuladores, listo para una hoja de
/// cálculo, con la advertencia en la primera línea.
pub fn table_text(spectra: &Spectra, which: Which) -> String {
    let mut lines = vec![CAVEAT.to_owned()];
    match which {
        Which::Mass => {
            lines.push("m/z\tIntensidad relativa (%)\tIon\tCarga\tConfianza".to_owned());
            for peak in &spectra.mass {
                lines.push(format!(
                    "{:.4}\t{:.0}\t{}\t{:+}\t{:.2}",
                    peak.mz, peak.intensity, peak.label, peak.charge, peak.confidence
                ));
            }
        }
        other => {
            let peaks = if other == Which::Carbon { &spectra.carbon } else { &spectra.proton };
            let hydrogens = other == Which::Proton;
            lines.push(match hydrogens {
                true => "δ (ppm)\tH\tEntorno\tÁtomos".to_owned(),
                false => "δ (ppm)\tEntorno\tÁtomos".to_owned(),
            });
            for (shift, count, environment, atoms) in spectra::grouped(peaks) {
                lines.push(match hydrogens {
                    true => format!("{shift:.2}\t{count}\t{environment}\t{atoms}"),
                    false => format!("{shift:.1}\t{environment}\t{atoms}"),
                });
            }
        }
    }
    lines.join("\n")
}
