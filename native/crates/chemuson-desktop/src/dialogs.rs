//! Diálogos, menú contextual y edición de etiquetas sobre la hoja.

use chemuson_document::{AtomId, BondId};
use chemuson_editor::labels::GROUPS;
use chemuson_editor::{drawing, transform, Tool};
use egui::{Align, Align2, Context, DragValue, Frame, Key, Layout, Sense, Stroke, Ui, Vec2};

use crate::app::App;
use crate::commands::{find, Entry, COMMANDS};
use crate::elements::TABLE;
use crate::files::{AfterSave, Recovery};
use crate::prefs::{Prefs, Wheel};
use crate::shell::{menu, menu_item};
use crate::theme::{semibold, Appearance, Palette};
use crate::widgets::{key_cap, primary, row, secondary, section, segmented};
use crate::{icons, widgets};

pub enum Dialog {
    Unsaved {
        then: AfterSave,
    },
    Recovery(Vec<Recovery>),
    Preferences,
    PeriodicTable,
    /// Análisis elemental: fórmula, masas, lo encontrado y los solvatos.
    Elemental,
    /// Opciones de una entrada de cálculo cuántico, antes de guardarla.
    Calculation(&'static str),
    /// Texto con una estructura en SMILES, InChI, MOL o CML.
    Import {
        text: String,
        error: Option<String>,
    },
    /// Nombre y grupo de una plantilla; con `fragment`, es nueva.
    Template {
        id: Option<String>,
        name: String,
        category: String,
        fragment: Option<std::sync::Arc<chemuson_document::Fragment>>,
    },
    Diagram(Box<crate::diagrams::Builder>),
    Print(Box<crate::print::Job>),
    Name(Box<crate::assistant::Search>),
    Assistant(Box<crate::assistant::Assistant>),
    BondLength {
        bond: BondId,
        length: f64,
    },
    Scale {
        percent: f64,
        styles: bool,
    },
    Guide,
    About,
}

pub struct LabelEdit {
    pub atom: AtomId,
    pub text: String,
    fresh: bool,
}

impl LabelEdit {
    pub fn new(atom: AtomId, text: String) -> LabelEdit {
        LabelEdit { atom, text, fresh: true }
    }
}

pub fn show(app: &mut App, ctx: &Context) {
    let Some(mut dialog) = app.dialog.take() else { return };
    let p = app.palette;
    let width: f32 = match &dialog {
        Dialog::PeriodicTable => 700.0,
        Dialog::Elemental => 600.0,
        Dialog::Calculation(_) => 520.0,
        Dialog::Diagram(_) | Dialog::Print(_) => 640.0,
        Dialog::Assistant(_) => 580.0,
        Dialog::Guide | Dialog::Preferences | Dialog::Import { .. } => 560.0,
        _ => 420.0,
    };
    let mut open = true;
    let modal = egui::Modal::new(egui::Id::unique("diálogo"))
        .frame(Frame::popup(&ctx.global_style()).inner_margin(22).corner_radius(12))
        .backdrop_color(egui::Color32::from_black_alpha(if p.dark { 120 } else { 70 }))
        .show(ctx, |ui| {
            ui.set_width(width.min(ctx.content_rect().width() - 60.0));
            open = match &mut dialog {
                Dialog::Unsaved { then } => unsaved(app, ui, *then),
                Dialog::Recovery(copies) => recovery(app, ui, copies),
                Dialog::Preferences => preferences(app, ui),
                Dialog::PeriodicTable => periodic_table(app, ui),
                Dialog::Calculation(program) => calculation(app, ui, program),
                Dialog::Elemental => {
                    // El estado vive en la aplicación: así los trabajos que
                    // terminan más tarde saben dónde dejar su resultado.
                    let mut state = std::mem::take(&mut app.elemental);
                    let open = crate::elemental::dialog(app, ui, &mut state);
                    app.elemental = state;
                    open
                }
                Dialog::Import { text, error } => import(app, ui, text, error),
                Dialog::Template { id, name, category, fragment } => {
                    let done = template(ui, &p, name, category);
                    if done == Some(true) {
                        app.save_template(id.as_deref(), name, category, fragment.take());
                    }
                    done.is_none()
                }
                Dialog::Diagram(builder) => crate::diagrams::dialog(app, ui, builder),
                Dialog::Print(job) => crate::print::dialog(app, ui, job),
                Dialog::Name(search) => crate::assistant::name_dialog(app, ui, search),
                Dialog::Assistant(ask) => crate::assistant::assistant_dialog(app, ui, ask),
                Dialog::BondLength { bond, length } => bond_length(app, ui, *bond, length),
                Dialog::Scale { percent, styles } => scale(app, ui, percent, styles),
                Dialog::Guide => guide(app, ui, &p),
                Dialog::About => about(app, ui, &p),
            };
        });
    let dismissed = modal.should_close() && open;
    if dismissed {
        if let Dialog::Unsaved { .. } = dialog {
            app.cancel_quit();
        }
        if matches!(dialog, Dialog::Preferences) {
            app.store_prefs();
        }
    } else if open && app.dialog.is_none() {
        app.dialog = Some(dialog);
    }
}

pub(crate) fn heading(ui: &mut Ui, p: &Palette, text: &str) {
    ui.label(egui::RichText::new(text).font(semibold(17.0)).color(p.text));
    ui.add_space(6.0);
}

/// Botones al pie, con el principal a la derecha.
pub(crate) fn buttons<R>(ui: &mut Ui, add: impl FnOnce(&mut Ui) -> R) -> R {
    ui.add_space(14.0);
    ui.allocate_ui_with_layout(
        Vec2::new(ui.available_width(), 30.0),
        Layout::right_to_left(Align::Center),
        add,
    )
    .inner
}

fn unsaved(app: &mut App, ui: &mut Ui, then: AfterSave) -> bool {
    let p = app.palette;
    let name = app.tab().map(|t| t.name.clone()).unwrap_or_default();
    heading(ui, &p, &format!("¿Guardar los cambios de «{name}»?"));
    ui.label("Si no los guardas, se perderán.");
    buttons(ui, |ui| {
        if primary(ui, &p, "Guardar").clicked() || ui.input(|i| i.key_pressed(Key::Enter)) {
            app.save_then(false, then);
            return false;
        }
        if secondary(ui, "Cancelar").clicked() {
            app.cancel_quit();
            return false;
        }
        if secondary(ui, "No guardar").clicked() {
            app.discard_current(then);
            return false;
        }
        true
    })
}

fn recovery(app: &mut App, ui: &mut Ui, copies: &mut Vec<Recovery>) -> bool {
    let p = app.palette;
    heading(ui, &p, "Documentos recuperables");
    if copies.is_empty() {
        ui.label("No hay copias de sesiones interrumpidas.");
    } else {
        ui.label("ChemUSON se cerró sin guardar estos documentos.");
        ui.add_space(6.0);
    }
    let mut used = None;
    egui::ScrollArea::vertical().max_height(280.0).show(ui, |ui| {
        for (i, copy) in copies.iter().enumerate() {
            Frame::new().fill(p.panel).corner_radius(6).inner_margin(10).show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.vertical(|ui| {
                        ui.label(egui::RichText::new(&copy.name).font(semibold(13.0)));
                        ui.label(egui::RichText::new(copy.age()).size(12.0).color(p.faint));
                    });
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        if ui.button("Recuperar").clicked() {
                            used = Some((i, true));
                        }
                        if ui.button("Descartar").clicked() {
                            used = Some((i, false));
                        }
                    });
                });
            });
        }
    });
    if let Some((i, keep)) = used {
        let copy = copies.remove(i);
        if keep {
            app.restore(&copy);
        } else {
            copy.discard();
        }
        if copies.is_empty() {
            return false;
        }
    }
    buttons(ui, |ui| {
        !secondary(ui, "Cerrar").on_hover_text("Las copias seguirán disponibles en Archivo.").clicked()
    })
}

fn preferences(app: &mut App, ui: &mut Ui) -> bool {
    let p = app.palette;
    heading(ui, &p, "Preferencias");
    let height = (ui.ctx().content_rect().height() - 220.0).clamp(200.0, 520.0);
    egui::ScrollArea::vertical().max_height(height).show(ui, |ui| {
        section(ui, &p, "ASPECTO");
        row(ui, &p, "Colores", |ui| {
            let options = [
                (Appearance::System, "Sistema", "Como el escritorio"),
                (Appearance::Light, "Claros", "Colores claros"),
                (Appearance::Dark, "Oscuros", "Colores oscuros"),
            ];
            if let Some(chosen) = segmented(ui, &p, &options, Some(app.prefs.appearance)) {
                app.prefs.appearance = chosen;
            }
        });
        row(ui, &p, "Tamaño", |ui| {
            let options = [
                (90, "90 %", "Más pequeño"),
                (100, "100 %", "Normal"),
                (115, "115 %", "Grande"),
                (130, "130 %", "Muy grande"),
            ];
            let now = (app.prefs.interface_scale * 100.0).round() as i32;
            if let Some(chosen) = segmented(ui, &p, &options, Some(now)) {
                app.prefs.interface_scale = chosen as f32 / 100.0;
            }
        });
        drawing_style(app, ui);
        section(ui, &p, "RATÓN");
        row(ui, &p, "La rueda", |ui| {
            let options = [
                (Wheel::Pan, "Desplaza", "Ctrl y la rueda amplían"),
                (Wheel::Zoom, "Amplía", "Ctrl y la rueda desplazan"),
            ];
            if let Some(chosen) = segmented(ui, &p, &options, Some(app.prefs.wheel)) {
                app.prefs.wheel = chosen;
            }
        });
        section(ui, &p, "DIBUJO");
        ui.checkbox(&mut app.options.fixed_angles, "Ajustar los ángulos al dibujar enlaces");
        ui.checkbox(&mut app.options.fixed_lengths, "Usar siempre la longitud de enlace del documento");
        ui.checkbox(&mut app.prefs.show_issues, "Marcar en la hoja los errores de valencia");
        row(ui, &p, "Paso de ángulo", |ui| {
            ui.add(DragValue::new(&mut app.options.angle_step).range(1.0..=90.0).max_decimals(0).suffix("°"));
        });
        section(ui, &p, "IMÁGENES");
        row(ui, &p, "Resolución", |ui| {
            ui.add(
                DragValue::new(&mut app.prefs.image_dpi).range(72.0..=1200.0).max_decimals(0).suffix(" ppp"),
            );
        });
        ui.checkbox(&mut app.prefs.transparent_images, "Fondo transparente al exportar y copiar");
        section(ui, &p, "RECUPERACIÓN");
        row(ui, &p, "Copia automática", |ui| {
            let mut seconds = app.prefs.autosave_seconds;
            let format = |n: f64, _: std::ops::RangeInclusive<usize>| {
                if n == 0.0 {
                    "nunca".into()
                } else {
                    format!("cada {n} s")
                }
            };
            if ui.add(DragValue::new(&mut seconds).range(0..=600).custom_formatter(format)).changed() {
                app.prefs.autosave_seconds = seconds;
            }
        });
    });
    buttons(ui, |ui| {
        if primary(ui, &p, "Cerrar").clicked() {
            app.store_prefs();
            return false;
        }
        if secondary(ui, "Restablecer").on_hover_text("Vuelve a los valores iniciales.").clicked() {
            let old = std::mem::take(&mut app.prefs);
            app.prefs =
                Prefs { recent: old.recent, folder: old.folder, window: old.window, ..Prefs::default() };
            app.options = chemuson_editor::DrawOptions {
                bond: app.options.bond,
                ring: app.options.ring,
                element: app.options.element.clone(),
                ..Default::default()
            };
        }
        true
    })
}

/// Familia química, para distinguir las zonas de la tabla.
/// El aspecto del trazo: perfiles, medidas y una muestra que se mueve con
/// ellos. Es una preferencia de quien dibuja, no del documento, y no toca ni
/// el grafo químico ni la estereoquímica: sólo cómo se pinta.
fn drawing_style(app: &mut App, ui: &mut Ui) {
    use crate::prefs::{Drawing, Pen};
    let p = app.palette;
    section(ui, &p, "APARIENCIA DEL DIBUJO");
    let before = (app.prefs.pen, app.prefs.drawing.clone());
    row(ui, &p, "Perfil", |ui| {
        let options = [
            (Pen::Classic, "Clásico", "Como ChemUSON ha dibujado siempre"),
            (Pen::Publication, "Publicación", "Trazo más fino, para una figura de artículo"),
            (Pen::Teaching, "Docencia", "Más grueso, para la pizarra"),
            (Pen::Custom, "Propio", "Las medidas que pongas"),
        ];
        if let Some(chosen) = segmented(ui, &p, &options, Some(app.prefs.pen)) {
            // Al pasar a «Propio» se parte del perfil que estuviera puesto,
            // para no empezar de cero.
            if chosen == Pen::Custom && app.prefs.pen != Pen::Custom {
                app.prefs.drawing = Drawing::of(&app.prefs.pen.style(&app.prefs.drawing));
            }
            app.prefs.pen = chosen;
        }
    });
    if app.prefs.pen == Pen::Custom {
        let style = &mut app.prefs.drawing;
        row(ui, &p, "Grosor del trazo", |ui| {
            ui.add(DragValue::new(&mut style.stroke).range(0.8..=8.0).speed(0.1).max_decimals(1));
        });
        row(ui, &p, "Doble enlace", |ui| {
            ui.add(DragValue::new(&mut style.double_offset).range(2.0..=12.0).speed(0.1).max_decimals(1));
        });
        row(ui, &p, "Ancho de la cuña", |ui| {
            ui.add(DragValue::new(&mut style.wedge_width).range(3.0..=20.0).speed(0.1).max_decimals(1));
        });
        row(ui, &p, "Rayas de la cuña", |ui| {
            ui.add(DragValue::new(&mut style.hash_count).range(2..=14));
        });
        row(ui, &p, "Hueco de la etiqueta", |ui| {
            ui.add(DragValue::new(&mut style.label_gap).range(0.0..=8.0).speed(0.1).max_decimals(1));
        });
        // El remate es cómo acaba la línea; la unión, cómo se encuentran dos
        // tramos de un mismo trazo. No es lo mismo, y por eso se eligen
        // aparte. Lo de siempre —remate redondo y unión redondeada— es lo
        // que viene puesto.
        row(ui, &p, "Remate del trazo", |ui| {
            for (choice, name) in crate::prefs::Ending::ALL {
                ui.selectable_value(&mut style.cap, choice, name);
            }
        });
        row(ui, &p, "Unión de tramos", |ui| {
            for (choice, name) in crate::prefs::Corner::ALL {
                ui.selectable_value(&mut style.join, choice, name);
            }
        });
    }
    if before != (app.prefs.pen, app.prefs.drawing.clone()) {
        app.apply_pen();
    }
    sample(app, ui);
    ui.label(
        egui::RichText::new(
            "Es tu manera de dibujar, no una propiedad del documento: lo que el documento diga \
             de un enlace suelto sigue mandando.",
        )
        .size(11.5)
        .color(p.soft),
    );
}

/// Una muestra con doble enlace, cuña y etiqueta, dibujada con el aspecto
/// elegido y con el mismo `build` que la hoja.
fn sample(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let size = Vec2::new(ui.available_width().min(420.0), 96.0);
    let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
    ui.painter().rect(rect, 8, egui::Color32::WHITE, Stroke::new(1.0, p.line), egui::StrokeKind::Inside);
    let key = format!("{:?}{:?}", app.prefs.pen, app.prefs.drawing);
    if app.sample.as_ref().map(|(old, _)| old) != Some(&key) {
        let scale = ui.ctx().pixels_per_point();
        let (w, h) = ((size.x * scale) as u32, (size.y * scale) as u32);
        app.sample = crate::canvas::preview(&sample_document(), w, h, f64::from(10.0 * scale)).map(|image| {
            let image = egui::ColorImage::from_rgba_unmultiplied([w as usize, h as usize], &image.rgba);
            (key, ui.ctx().load_texture("muestra", image, egui::TextureOptions::LINEAR))
        });
    }
    if let Some((_, texture)) = &app.sample {
        let image = egui::Image::new(texture).fit_to_exact_size(rect.size() - Vec2::splat(2.0));
        image.paint_at(ui, rect.shrink(1.0));
    }
}

/// Lo que se enseña en la muestra: un doble enlace, una cuña, una cuña rayada
/// y una etiqueta, que es donde se nota el aspecto del trazo.
fn sample_document() -> chemuson_document::Document {
    use chemuson_document::{Atom, Bond, BondStyle};
    let mut document = chemuson_document::Document::new();
    let places = [(0.0, 0.0), (40.0, -20.0), (80.0, 0.0), (120.0, -20.0), (160.0, 0.0), (120.0, 20.0)];
    let elements = ["C", "C", "C", "C", "O", "C"];
    let ids: Vec<chemuson_document::AtomId> = places
        .iter()
        .zip(elements)
        .map(|((x, y), element)| document.add_atom(Atom::new(element, *x, *y)))
        .collect();
    let mut join = |a: usize, b: usize, order: i32, style: BondStyle| {
        let mut bond = Bond::new(ids[a], ids[b]);
        bond.order = order;
        bond.style = style;
        document.add_bond(bond);
    };
    join(0, 1, 1, BondStyle::Plain);
    join(1, 2, 2, BondStyle::Plain);
    join(2, 3, 1, BondStyle::Plain);
    join(3, 4, 1, BondStyle::Wedge);
    join(3, 5, 1, BondStyle::Hashed);
    document
}

/// Lo que se manda a Gaussian, ORCA o NWChem: método, base, qué se pide,
/// memoria, procesadores, carga, multiplicidad y disolvente. Antes salían
/// fijos, y eso obligaba a corregir el archivo a mano.
fn calculation(app: &mut App, ui: &mut Ui, program: &'static str) -> bool {
    use chemuson_chemistry::model3d::Task;
    let p = app.palette;
    let name = match program {
        "gaussian" => "Gaussian",
        "orca" => "ORCA",
        _ => "NWChem",
    };
    heading(ui, &p, &format!("Entrada de {name}"));
    let how = &mut app.prefs.calculation;
    row(ui, &p, "Método", |ui| {
        ui.add(egui::TextEdit::singleline(&mut how.method).desired_width(140.0));
        ui.menu_button("…", |ui| {
            for known in ["B3LYP", "PBE0", "M06-2X", "wB97X-D", "TPSS", "HF", "MP2"] {
                if ui.button(known).clicked() {
                    how.method = known.to_owned();
                    ui.close();
                }
            }
        });
    });
    row(ui, &p, "Base", |ui| {
        ui.add(egui::TextEdit::singleline(&mut how.basis).desired_width(140.0));
        ui.menu_button("…", |ui| {
            for known in ["6-31G(d)", "6-311+G(d,p)", "def2-SVP", "def2-TZVP", "cc-pVDZ", "cc-pVTZ"] {
                if ui.button(known).clicked() {
                    how.basis = known.to_owned();
                    ui.close();
                }
            }
        });
    });
    row(ui, &p, "Qué se pide", |ui| {
        let options = [
            (Task::Energy, "Energía", "Sólo la energía de la geometría dada"),
            (Task::Optimize, "Optimizar", "Busca el mínimo"),
            (Task::Frequencies, "Frecuencias", "Frecuencias en la geometría dada"),
            (Task::OptimizeAndFrequencies, "Las dos", "Optimiza y después las frecuencias"),
        ];
        if let Some(chosen) = segmented(ui, &p, &options, Some(how.task)) {
            how.task = chosen;
        }
    });
    row(ui, &p, "Memoria", |ui| {
        ui.add(DragValue::new(&mut how.memory_mb).range(128..=262144).speed(64).suffix(" MB"));
    });
    row(ui, &p, "Procesadores", |ui| {
        ui.add(DragValue::new(&mut how.processors).range(1..=256));
    });
    row(ui, &p, "Disolvente", |ui| {
        ui.add(egui::TextEdit::singleline(&mut how.solvent).desired_width(140.0).hint_text("en el vacío"));
        ui.menu_button("…", |ui| {
            for known in ["Water", "Methanol", "Acetonitrile", "DMSO", "Chloroform", "Toluene"] {
                if ui.button(known).clicked() {
                    how.solvent = known.to_owned();
                    ui.close();
                }
            }
        });
    });
    // La carga y la multiplicidad salen del dibujo si no se dicen aquí.
    let mut own_charge = how.charge.is_some();
    row(ui, &p, "Carga", |ui| {
        if ui.checkbox(&mut own_charge, "a mano").changed() {
            how.charge = own_charge.then(|| how.charge.unwrap_or(0));
        }
        if let Some(charge) = &mut how.charge {
            ui.add(DragValue::new(charge).range(-10..=10));
        }
    });
    let mut own_spin = how.multiplicity.is_some();
    row(ui, &p, "Multiplicidad", |ui| {
        if ui.checkbox(&mut own_spin, "a mano").changed() {
            how.multiplicity = own_spin.then(|| how.multiplicity.unwrap_or(1));
        }
        if let Some(spin) = &mut how.multiplicity {
            ui.add(DragValue::new(spin).range(1..=10));
        }
    });
    ui.add_space(4.0);
    ui.label(
        egui::RichText::new(
            "Sin marcar, la carga y la multiplicidad son las de lo dibujado. ChemUSON escribe la \
             entrada; el cálculo lo hace el programa.",
        )
        .size(11.5)
        .color(p.soft),
    );
    let mut open = true;
    buttons(ui, |ui| {
        if primary(ui, &p, "Guardar…").clicked() {
            app.store_prefs();
            app.ask_model(program);
            open = false;
        }
        if secondary(ui, "Cancelar").clicked() {
            open = false;
        }
    });
    open
}

fn family(symbol: &str, row: u8, column: u8, p: &Palette) -> egui::Color32 {
    let nonmetals = ["H", "C", "N", "O", "P", "S", "Se"];
    let metalloids = ["B", "Si", "Ge", "As", "Sb", "Te"];
    let hue = |r, g, b| {
        let c = egui::Color32::from_rgb(r, g, b);
        c.gamma_multiply(if p.dark { 0.38 } else { 0.24 })
    };
    match () {
        () if nonmetals.contains(&symbol) => hue(40, 160, 110),
        () if metalloids.contains(&symbol) => hue(150, 150, 40),
        () if row >= 9 => hue(170, 100, 190),
        () if column == 18 => hue(90, 120, 220),
        () if column == 17 => hue(20, 160, 180),
        () if column <= 2 => hue(220, 110, 50),
        () if column <= 12 => hue(110, 130, 160),
        () => hue(150, 120, 110),
    }
}

fn periodic_table(app: &mut App, ui: &mut Ui) -> bool {
    let p = app.palette;
    heading(ui, &p, "Tabla periódica");
    let side = (ui.available_width() / 18.0).floor();
    let origin = ui.cursor().min;
    let mut chosen = None;
    let (area, _) = ui.allocate_exact_size(Vec2::new(side * 18.0, side * 9.4), Sense::hover());
    for (symbol, name, line, column) in TABLE {
        let y = if line >= 9 { f32::from(line) - 1.6 } else { f32::from(line) - 1.0 };
        let place = origin + Vec2::new((f32::from(column) - 1.0) * side, y * side);
        let rect = egui::Rect::from_min_size(place, Vec2::splat(side)).shrink(1.0);
        let response = ui.interact(rect, ui.scope_id().with(symbol), Sense::click());
        response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, name));
        let current = app.options.element == symbol;
        ui.painter().rect_filled(rect, 4, family(symbol, line, column, &p));
        if current || response.hovered() || response.has_focus() {
            ui.painter().rect_stroke(rect, 4, Stroke::new(2.0, p.accent), egui::StrokeKind::Inside);
        }
        ui.painter().text(rect.center(), Align2::CENTER_CENTER, symbol, semibold(13.5), p.text);
        if widgets::tip(response, &p, name, "", "").clicked() {
            chosen = Some(symbol);
        }
    }
    let _ = area;
    if let Some(symbol) = chosen {
        app.options.element = symbol.into();
        app.set_tool(Tool::Atom);
        return false;
    }
    section(ui, &p, "GRUPOS");
    ui.horizontal_wrapped(|ui| {
        for group in GROUPS {
            if ui.button(group).clicked() {
                chosen = Some(group);
            }
        }
    });
    if let Some(group) = chosen {
        app.options.element = group.into();
        app.set_tool(Tool::Atom);
        return false;
    }
    buttons(ui, |ui| !secondary(ui, "Cerrar").clicked())
}

fn import(app: &mut App, ui: &mut Ui, text: &mut String, error: &mut Option<String>) -> bool {
    let p = app.palette;
    heading(ui, &p, "Insertar desde texto");
    ui.label(
        egui::RichText::new("SMILES, InChI, MOL o CML. Con varios SMILES, uno por línea.").color(p.soft),
    );
    ui.add_space(6.0);
    let field = egui::TextEdit::multiline(text)
        .desired_rows(6)
        .desired_width(f32::INFINITY)
        .font(egui::TextStyle::Monospace)
        .hint_text("CC(=O)Oc1ccccc1C(=O)O");
    let height = (ui.ctx().content_rect().height() - 260.0).clamp(120.0, 260.0);
    let field = egui::ScrollArea::vertical().max_height(height).show(ui, |ui| ui.add(field)).inner;
    if ui.memory(|m| m.focused().is_none()) {
        field.request_focus();
    }
    if let Some(error) = error {
        ui.add_space(4.0);
        ui.colored_label(p.danger, &**error);
    }
    buttons(ui, |ui| {
        let ready = !text.trim().is_empty();
        let send = ui.input(|i| i.modifiers.command && i.key_pressed(Key::Enter));
        let button = ui.add_enabled_ui(ready, |ui| primary(ui, &p, "Insertar")).inner;
        if ready && (button.on_hover_text("Ctrl+Intro").clicked() || send) {
            let text = std::mem::take(text);
            app.insert_structure(text.clone().into_bytes(), move |app, error| {
                app.dialog = Some(Dialog::Import { text, error: Some(error) });
            });
            return false;
        }
        !secondary(ui, "Cancelar").clicked()
    })
}

/// `Some(true)` guarda y `Some(false)` cancela.
fn template(ui: &mut Ui, p: &Palette, name: &mut String, category: &mut String) -> Option<bool> {
    heading(ui, p, "Plantilla");
    row(ui, p, "Nombre", |ui| {
        let field = ui.add(egui::TextEdit::singleline(name).desired_width(f32::INFINITY));
        if ui.memory(|m| m.focused().is_none()) {
            field.request_focus();
        }
    });
    row(ui, p, "Grupo", |ui| ui.add(egui::TextEdit::singleline(category).desired_width(f32::INFINITY)));
    buttons(ui, |ui| {
        if primary(ui, p, "Guardar").clicked() || ui.input(|i| i.key_pressed(Key::Enter)) {
            return Some(true);
        }
        secondary(ui, "Cancelar").clicked().then_some(false)
    })
}

fn bond_length(app: &mut App, ui: &mut Ui, bond: BondId, length: &mut f64) -> bool {
    let p = app.palette;
    heading(ui, &p, "Longitud del enlace");
    row(ui, &p, "Longitud", |ui| ui.add(DragValue::new(length).range(4.0..=400.0).max_decimals(1)));
    let default = app.tab().map_or(40.0, |t| t.editor.document.settings().bond_length);
    ui.label(egui::RichText::new(format!("La del documento es {default:.1}.")).size(12.0).color(p.faint));
    buttons(ui, |ui| {
        if primary(ui, &p, "Aplicar").clicked() || ui.input(|i| i.key_pressed(Key::Enter)) {
            let value = *length;
            app.change(|d, _| crate::inspector::set_bond_length(d, bond, value, "diálogo"));
            return false;
        }
        !secondary(ui, "Cancelar").clicked()
    })
}

fn scale(app: &mut App, ui: &mut Ui, percent: &mut f64, styles: &mut bool) -> bool {
    let p = app.palette;
    heading(ui, &p, "Cambiar tamaño");
    row(ui, &p, "Escala", |ui| {
        ui.add(DragValue::new(percent).range(2.0..=5000.0).max_decimals(0).suffix(" %"))
    });
    ui.checkbox(styles, "Escalar también letras y grosores");
    buttons(ui, |ui| {
        if primary(ui, &p, "Aplicar").clicked() || ui.input(|i| i.key_pressed(Key::Enter)) {
            let (factor, styles) = (*percent / 100.0, *styles);
            app.editor(|e| {
                if let Some(bounds) = e.selection_bounds() {
                    e.attempt(|d, s| {
                        transform::keeping(d, "Cambiar tamaño", |d| {
                            transform::scale(d, s, bounds.center(), factor, styles);
                            true
                        })
                    });
                }
            });
            return false;
        }
        !secondary(ui, "Cancelar").clicked()
    })
}

fn guide(app: &mut App, ui: &mut Ui, p: &Palette) -> bool {
    heading(ui, p, "Guía rápida");
    let height = (ui.ctx().content_rect().height() - 200.0).clamp(200.0, 560.0);
    let lines: [(&str, &[(&str, &str)]); 4] = [
        (
            "DIBUJAR",
            &[
                ("B", "Enlace: clic en un átomo para crecer, arrastra para elegir la dirección."),
                ("R", "Anillo: clic en la hoja, en un átomo o en un enlace para fusionarlo."),
                ("L", "Cadena: arrastra; el número indica los enlaces."),
                ("1 – 9", "Con el ratón sobre un átomo añade una cadena; con Mayús, un anillo."),
                ("1 – 3", "Con el ratón sobre un enlace cambia su orden."),
                ("Letras", "Con un átomo seleccionado, escribe su nueva etiqueta."),
            ],
        ),
        (
            "SELECCIONAR",
            &[
                ("V", "Clic para elegir y arrastrar para mover."),
                ("A", "Lazo. También Ctrl y arrastrar con la flecha."),
                ("Mayús", "Añade a la selección."),
                ("Doble clic", "Edita la etiqueta, el texto o la longitud."),
                ("Triple clic", "Selecciona la molécula entera."),
                ("Esc", "Cancela lo que estés arrastrando."),
            ],
        ),
        (
            "MOVERSE",
            &[
                ("Espacio", "Mantén pulsado y arrastra para desplazar la hoja."),
                ("Ctrl + rueda", "Amplía o reduce donde está el ratón."),
                ("Ctrl+1", "Ajusta la hoja a la ventana."),
            ],
        ),
        (
            "TODO LO DEMÁS",
            &[
                ("Ctrl+P", "Busca cualquier orden por su nombre."),
                ("Botón derecho", "Órdenes para lo que hay debajo del ratón."),
            ],
        ),
    ];
    egui::ScrollArea::vertical().max_height(height).show(ui, |ui| {
        for (name, rows) in lines {
            section(ui, p, name);
            for (keys, text) in rows {
                ui.horizontal(|ui| {
                    ui.allocate_ui_with_layout(
                        Vec2::new(110.0, 22.0),
                        Layout::left_to_right(Align::Center),
                        |ui| {
                            ui.set_min_width(110.0);
                            key_cap(ui, p, keys);
                        },
                    );
                    ui.add(egui::Label::new(*text).wrap());
                });
            }
        }
        section(ui, p, "ATAJOS");
        egui::Grid::new("atajos").num_columns(2).spacing([20.0, 4.0]).show(ui, |ui| {
            for command in COMMANDS {
                let keys = app.first_keys(command);
                if !keys.is_empty() {
                    ui.label(command.name);
                    key_cap(ui, p, &keys);
                    ui.end_row();
                }
            }
        });
    });
    buttons(ui, |ui| !primary(ui, p, "Cerrar").clicked())
}

fn about(app: &mut App, ui: &mut Ui, p: &Palette) -> bool {
    ui.horizontal(|ui| {
        if let Some(logo) = icons::logo(ui.ctx(), 72.0) {
            ui.image((logo.id(), Vec2::splat(72.0)));
        }
        ui.add_space(8.0);
        ui.vertical(|ui| {
            ui.add_space(8.0);
            ui.label(egui::RichText::new("ChemUSON").font(semibold(22.0)).color(p.text));
            ui.label(
                egui::RichText::new(format!("Versión {} · edición nativa", crate::VERSION)).color(p.soft),
            );
        });
    });
    ui.add_space(8.0);
    ui.label("Editor de estructuras químicas, reacciones y diagramas.");
    ui.label(
        egui::RichText::new(
            "Incluye las tipografías Adwaita Sans, Liberation y DejaVu Sans, con sus licencias libres.",
        )
        .size(12.0)
        .color(p.faint),
    );
    ui.add_space(10.0);
    updates(app, ui, p);
    buttons(ui, |ui| !primary(ui, p, "Cerrar").clicked())
}

/// La única parte del programa que sale a la red por su cuenta, y sólo
/// cuando se pulsa el botón.
fn updates(app: &mut App, ui: &mut Ui, p: &Palette) {
    use crate::updates::Found;
    match app.updates.clone() {
        None => {
            if ui.button("Buscar actualizaciones").clicked() {
                app.look_for_updates(crate::updates::RELEASES.to_owned());
            }
            ui.label(
                egui::RichText::new(
                    "Pregunta a GitHub por la última versión publicada. No se envía nada de este \
                     equipo ni se descarga nada.",
                )
                .size(11.5)
                .color(p.faint),
            );
        }
        Some(Found::Asking) => {
            ui.label(egui::RichText::new("Preguntando…").color(p.soft));
        }
        Some(Found::UpToDate) => {
            ui.label(egui::RichText::new("Ya tienes la última versión publicada.").color(p.text));
        }
        Some(Found::Newest(release)) => {
            // Se dicen las dos versiones: la publicada y la de aquí. La
            // numeración es la misma del producto de siempre —la edición
            // nativa continúa donde lo dejó la de Python—, pero lo publicado
            // puede ser anterior a lo que se está usando, así que quien mira
            // tiene que poder juzgarlo.
            ui.label(
                egui::RichText::new(format!(
                    "La última versión publicada es la {}; aquí tienes la {}.",
                    release.version,
                    crate::VERSION
                ))
                .font(semibold(13.0))
                .color(p.text),
            );
            if !release.page.is_empty() {
                ui.hyperlink_to("Ver la página de la versión", &release.page);
            }
        }
        Some(Found::Trouble(why)) => {
            ui.label(egui::RichText::new(format!("No se pudo comprobar: {why}")).color(p.soft));
            if ui.button("Volver a intentarlo").clicked() {
                app.updates = None;
            }
        }
    }
}

/// Campo que aparece encima del átomo para escribir su etiqueta.
pub fn label_editor(app: &mut App, ui: &mut Ui) {
    let Some(mut edit) = app.label.take() else { return };
    let p = app.palette;
    let Some(tab) = app.tab() else { return };
    let Some(atom) = tab.editor.document.graph().atom(edit.atom) else { return };
    let q = tab.editor.view.to_screen(chemuson_document::Point::new(atom.x, atom.y));
    let Some(rect) = tab.canvas.rect else { return };
    let place = egui::pos2(rect.min.x + q.x as f32 - 60.0, rect.min.y + q.y as f32 + 16.0);
    let mut done = None;
    let area = egui::Area::new(egui::Id::unique("etiqueta"))
        .fixed_pos(place)
        .constrain_to(rect)
        .order(egui::Order::Foreground);
    let shown = area.show(ui.ctx(), |ui| {
        Frame::popup(ui.style()).inner_margin(8).show(ui, |ui| {
            ui.set_width(196.0);
            let id = egui::Id::unique("etiqueta-campo");
            let mut output = egui::TextEdit::singleline(&mut edit.text)
                .id(id)
                .hint_text("N, OMe, 13C, NH4+…")
                .desired_width(f32::INFINITY)
                .show(ui);
            if std::mem::take(&mut edit.fresh) {
                output.response.request_focus();
                let end = egui::text::CCursor::new(edit.text.chars().count());
                output.state.cursor.set_char_range(Some(egui::text::CCursorRange::one(end)));
                output.state.store(ui.ctx(), id);
            } else if output.response.lost_focus() {
                done = Some(!ui.input(|i| i.key_pressed(Key::Escape)));
            }
            let typed = edit.text.to_lowercase();
            let found: Vec<&str> = GROUPS
                .iter()
                .copied()
                .filter(|g| !typed.is_empty() && g.to_lowercase().starts_with(&typed) && *g != edit.text)
                .take(6)
                .collect();
            if !found.is_empty() {
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = Vec2::splat(3.0);
                    for group in found {
                        if ui.small_button(group).clicked() {
                            edit.text = group.into();
                            done = Some(true);
                        }
                    }
                });
            }
        });
    });
    let outside = ui.input(|i| {
        i.pointer.any_pressed() && i.pointer.interact_pos().is_some_and(|p| !shown.response.rect.contains(p))
    });
    match done.or(outside.then_some(true)) {
        Some(true) => {
            let mut error = None;
            app.change(|d, _| {
                let text = edit.text.trim();
                if !text.is_empty() {
                    drawing::relabel(d, edit.atom, text, true);
                    error = Some(text.to_owned());
                }
            });
            if let Some(text) = error.filter(|t| chemuson_editor::labels::normalize(t).is_none()) {
                app.fail(format!("«{text}» no es una etiqueta válida."));
            }
        }
        Some(false) => {}
        None => app.label = Some(edit),
    }
    let _ = p;
}

pub fn context_menu(app: &mut App, ui: &mut Ui) {
    let Some((at, fresh)) = app.menu else { return };
    let Some(rect) = app.tab().and_then(|t| t.canvas.rect) else { return };
    let place = egui::pos2(rect.min.x + at.x as f32, rect.min.y + at.y as f32);
    let id = egui::Id::unique("menú contextual");
    let command = fresh.then_some(egui::SetOpenCommand::Bool(true));
    app.menu = Some((at, false));
    let popup = egui::Popup::new(id, ui.ctx().clone(), place, ui.layer_id())
        .kind(egui::PopupKind::Menu)
        .layout(Layout::top_down_justified(Align::Min))
        .style(egui::containers::menu::menu_style)
        .open_memory(command);
    let shown = popup.show(|ui| contextual(app, ui));
    if shown.is_none() && !fresh {
        app.menu = None;
    }
}

fn contextual(app: &mut App, ui: &mut Ui) {
    use Entry::{Line, Run, Sub};
    static BASE: &[Entry] =
        &[Run("edit.cut"), Run("edit.copy"), Run("edit.paste"), Run("edit.duplicate"), Run("edit.delete")];
    static ARRANGE: &[Entry] = &[
        Line,
        Sub(
            "Girar y voltear",
            &[Run("arrange.left_90"), Run("arrange.right_90"), Run("arrange.flip_h"), Run("arrange.flip_v")],
        ),
        Run("arrange.scale"),
        Run("edit.select_molecule"),
    ];
    static EMPTY: &[Entry] = &[
        Line,
        Run("edit.select_all"),
        Run("view.fit"),
        Line,
        Run("view.carbons"),
        Run("view.hydrogens"),
        Run("view.grid"),
    ];
    let Some(tab) = app.tab() else { return };
    let selection = tab.editor.selection.clone();
    let single_note = match (selection.atoms.is_empty(), selection.bonds.is_empty(), &selection.annotations) {
        (true, true, notes) if notes.len() == 1 => notes.first().copied(),
        _ => None,
    };
    let orbital_note = single_note.is_some_and(|note| {
        tab.editor
            .document
            .annotations()
            .any(|a| a.id == note && matches!(a.kind, chemuson_document::AnnotationKind::Orbital(_)))
    });
    if let (Some(atom), 1) = (selection.atoms.first().copied(), selection.len()) {
        ui.set_min_width(238.0);
        if ui.button("Cambiar etiqueta…").clicked() {
            app.editor(|e| e.ask_label(atom, None));
            app.handle_requests();
            ui.close();
        }
        ui.menu_button("Elemento", |ui| {
            for symbol in chemuson_editor::labels::COMMON_ELEMENTS {
                if ui.button(format!("{symbol}  {}", crate::inspector::element_name(symbol))).clicked() {
                    app.change(|d, _| drawing::relabel(d, atom, symbol, true));
                    ui.close();
                }
            }
        });
        ui.menu_button("Carga formal", |ui| {
            for charge in [-2, -1, 0, 1, 2] {
                let text = match charge {
                    0 => "Sin carga".to_owned(),
                    c if c > 0 => format!("+{c}"),
                    c => format!("−{}", -c),
                };
                if ui.button(text).clicked() {
                    app.change(|d, _| drawing::set_charge(d, atom, charge));
                    ui.close();
                }
            }
        });
        // El número del átomo, a mano, desde el propio dibujo.
        let written = app
            .tab()
            .and_then(|tab| tab.editor.document.atom_numbers().get(&atom).cloned())
            .unwrap_or_default();
        ui.menu_button("Número del átomo", |ui| {
            let key = egui::Id::unique(("número contextual", atom));
            let mut text = ui.data(|d| d.get_temp::<String>(key)).unwrap_or_else(|| written.clone());
            let field = egui::TextEdit::singleline(&mut text).hint_text("1', 3a, Ha");
            let response = ui.add(field.desired_width(150.0));
            ui.data_mut(|d| d.insert_temp(key, text.clone()));
            let enter = response.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            if enter || ui.button("Ponérselo").clicked() {
                app.set_atom_number(atom, &text);
                ui.data_mut(|d| d.remove::<String>(key));
                ui.close();
            }
        });
        if ui.button("Usar como pivote de giro").clicked() {
            app.editor(|e| e.pivot = Some(atom));
            app.say("Selecciona el fragmento unido a ese átomo y gíralo.");
            ui.close();
        }
        ui.separator();
    }
    if selection.bonds.len() == 1 && selection.len() == 1 {
        ui.set_min_width(238.0);
        ui.menu_button("Tipo de enlace", |ui| {
            for (spec, name) in chemuson_editor::tool::BONDS {
                if ui.button(name).clicked() {
                    let id = selection.bonds.first().copied().unwrap_or_default();
                    app.change(|d, _| {
                        d.begin("Cambiar tipo de enlace");
                        d.edit_bond(id, |b| {
                            (b.order, b.style, b.stereo, b.is_aromatic) =
                                (spec.order, spec.style, spec.stereo, spec.aromatic);
                            b.display_order = None;
                        });
                        d.commit();
                    });
                    ui.close();
                }
            }
        });
        for id in ["branch.left", "branch.right", "branch.invert", "branch.arrange"] {
            menu_item(app, ui, find(id));
        }
        ui.separator();
    }
    // Un objeto dibujado —un orbital, un diagrama, una placa, un texto—
    // tiene sus ajustes en el panel: desde aquí se llega a ellos.
    if single_note.is_some() {
        ui.set_min_width(238.0);
        let name =
            if orbital_note { "Color y forma de los lóbulos…" } else { "Ajustes de este objeto…" };
        if ui.button(name).clicked() {
            app.show_panel(crate::prefs::Panel::Properties);
            ui.close();
        }
        ui.separator();
    }
    if selection.is_empty() {
        menu(app, ui, &BASE[2..3]);
        menu(app, ui, EMPTY);
    } else {
        menu(app, ui, BASE);
        menu(app, ui, ARRANGE);
    }
}
