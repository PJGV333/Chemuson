//! Panel con el modelo tridimensional de la molécula elegida.

use std::collections::BTreeSet;
use std::path::Path;
use std::sync::mpsc::{Receiver, Sender};

use chemuson_chemistry::model3d::{explain, Field, Model};
use chemuson_chemistry::{abbreviations, model3d, stereo, Cancel, Fault};
use chemuson_document::{AtomId, MolGraph};
use egui::{Align2, Color32, DragValue, PointerButton, Rect, Sense, Stroke, TextureHandle, Ui, Vec2};

use crate::app::App;
use crate::ballstick::{self, Camera, Shot, Style};
use crate::files::{self, Purpose};
use crate::inspector::title;
use crate::shell::plural;
use crate::theme::semibold;
use crate::widgets::{row, secondary, section, segmented, tip, IconButton};

/// Documento, dibujo y molécula de la que salió el modelo. Mover un átomo puede dar otro isómero.
type Key = (u64, (u64, u64, u64), BTreeSet<AtomId>);
/// Fotogramas de una relajación, con el cálculo al que pertenecen.
type Frames = (Sender<(u64, Model)>, Receiver<(u64, Model)>);
/// Todo lo que cambia el dibujo.
type Look = (u64, Shot);

pub struct Viewer {
    key: Option<Key>,
    source: MolGraph,
    pub model: Option<Model>,
    /// De qué molécula es `model`. Mientras se calcula el nuevo se sigue viendo el anterior.
    shown: Option<Key>,
    error: Option<String>,
    molecules: usize,
    job: Option<Cancel>,
    frames: Frames,
    /// Distingue los fotogramas del cálculo en curso de los de otro anterior.
    run: u64,
    /// Cambia con el modelo, para volver a dibujarlo.
    version: u64,
    camera: Camera,
    fitted: bool,
    style: Style,
    without_hydrogens: bool,
    field: Field,
    picked: Vec<usize>,
    texture: Option<(Look, TextureHandle)>,
}

impl Default for Viewer {
    fn default() -> Self {
        Viewer {
            key: None,
            source: MolGraph::new(),
            model: None,
            shown: None,
            error: None,
            molecules: 0,
            job: None,
            frames: std::sync::mpsc::channel(),
            run: 0,
            version: 0,
            camera: Camera::default(),
            fitted: false,
            style: Style::default(),
            without_hydrogens: false,
            field: Field::default(),
            picked: Vec::new(),
            texture: None,
        }
    }
}

impl Viewer {
    /// Si el modelo es de lo que se pidió por última vez.
    fn is_current(&self) -> bool {
        self.model.is_some() && self.shown == self.key
    }

    fn set_model(&mut self, model: Model) {
        self.model = Some(model);
        self.shown.clone_from(&self.key);
        self.version += 1;
    }
}

const FIELDS: [(Field, &str); 3] =
    [(Field::Mmff94, "MMFF94"), (Field::Mmff94s, "MMFF94s"), (Field::Uff, "UFF")];

impl App {
    /// Si el modelo es el de lo que hay dibujado ahora: sólo entonces se mide y se exporta.
    pub fn model_is_current(&self) -> bool {
        let now = self.tab().map(|tab| (tab.id, tab.editor.document.revisions().drawing()));
        self.viewer.is_current() && self.viewer.key.as_ref().map(|key| (key.0, key.1)) == now
    }

    /// Molécula que se muestra: la seleccionada o, si no hay, la mayor.
    fn molecule_to_show(&self) -> Option<(Key, MolGraph, usize)> {
        let tab = self.tab()?;
        let document = &tab.editor.document;
        let graph = document.graph();
        let chosen = tab.editor.selection.covered_atoms(graph);
        let molecules = stereo::molecules_of(graph, graph.atoms().map(|atom| atom.id));
        let count = molecules.len();
        let touched = |molecule: &BTreeSet<AtomId>| molecule.intersection(&chosen).count();
        let best = molecules
            .into_iter()
            .enumerate()
            .max_by_key(|(index, molecule)| (touched(molecule), molecule.len(), usize::MAX - index))?
            .1;
        let mut part = MolGraph::new();
        graph.atoms().filter(|atom| best.contains(&atom.id)).for_each(|atom| {
            part.put_atom(atom.clone());
        });
        graph.bonds().filter(|b| best.contains(&b.a1_id) && best.contains(&b.a2_id)).for_each(|bond| {
            part.put_bond(bond.clone());
        });
        let drawing = document.revisions().drawing();
        Some(((tab.id, drawing, best), part, count))
    }

    fn follow_molecule(&mut self) {
        if self.tab().is_some_and(|tab| tab.editor.is_busy()) {
            return;
        }
        let Some((key, part, count)) = self.molecule_to_show() else {
            self.stop_model();
            self.viewer.key = None;
            self.viewer.model = None;
            self.viewer.error = None;
            return;
        };
        self.viewer.molecules = count;
        if self.viewer.key.as_ref() == Some(&key) {
            return;
        }
        // El modelo de otro documento no se queda ni un momento.
        if self.viewer.shown.as_ref().is_some_and(|shown| shown.0 != key.0) {
            self.viewer.model = None;
        }
        self.viewer.key = Some(key);
        self.viewer.source = part;
        self.build_model();
    }

    fn stop_model(&mut self) {
        self.viewer.run += 1;
        if let Some(job) = self.viewer.job.take() {
            job.cancel();
        }
    }

    pub fn build_model(&mut self) {
        self.stop_model();
        let viewer = &mut self.viewer;
        viewer.picked.clear();
        viewer.error = None;
        let (graph, field, run) = (viewer.source.clone(), viewer.field, viewer.run);
        let job = self.work(
            "Calculando el modelo 3D",
            move |service, cancel| model3d::generate(service, &graph, field, cancel),
            move |app, result| {
                if app.viewer.run != run {
                    return;
                }
                app.viewer.job = None;
                match result {
                    Ok(model) => {
                        let paper = paper(&model, &app.viewer.source);
                        app.viewer.camera = Camera::like_paper(&model, &paper);
                        app.viewer.fitted = false;
                        app.viewer.set_model(model);
                    }
                    // El que se veía es de otra molécula: detener el cálculo no lo hace de ésta.
                    Err(Fault::Cancelled) if !app.viewer.is_current() => {
                        app.viewer.model = None;
                        app.viewer.error = Some("Cálculo detenido.".into());
                    }
                    Err(Fault::Cancelled) => {}
                    Err(fault) => {
                        app.viewer.model = None;
                        app.viewer.error = Some(explain(&fault));
                    }
                }
            },
        );
        self.viewer.job = Some(job);
    }

    pub fn relax_model(&mut self) {
        self.stop_model();
        let viewer = &self.viewer;
        let Some(model) = viewer.model.clone() else { return };
        let (graph, field, run) = (viewer.source.clone(), viewer.field, viewer.run);
        let before = model.clone();
        let (sender, ctx) = (viewer.frames.0.clone(), self.context());
        let job = self.work(
            "Relajando la geometría",
            move |service, cancel| {
                model.relax(service, &graph, field, cancel, |frame| {
                    let _ = sender.send((run, frame));
                    ctx.request_repaint();
                })
            },
            move |app, result| {
                if app.viewer.run != run {
                    return;
                }
                app.viewer.job = None;
                match result {
                    Ok(model) => app.viewer.set_model(model),
                    Err(Fault::Cancelled) => app.say("Cálculo detenido; queda la última geometría."),
                    Err(fault) => {
                        app.viewer.set_model(before);
                        app.fail(explain(&fault));
                    }
                }
            },
        );
        self.viewer.job = Some(job);
    }

    fn receive_frames(&mut self) {
        let viewer = &mut self.viewer;
        let run = viewer.run;
        // Sólo interesa el último de los que hayan llegado.
        if let Some((_, model)) = viewer.frames.1.try_iter().filter(|(id, _)| *id == run).last() {
            viewer.set_model(model);
        }
    }

    pub fn ask_model(&mut self, format: &'static str) {
        let (extension, filter): (&str, files::Filter) = match format {
            "xyz" => ("xyz", ("Coordenadas XYZ", &["xyz"])),
            "mol" => ("mol", ("Molfile con coordenadas 3D", &["mol"])),
            "gaussian" => ("gjf", ("Entrada de Gaussian", &["gjf", "com"])),
            "orca" => ("inp", ("Entrada de ORCA", &["inp"])),
            _ => ("nw", ("Entrada de NWChem", &["nw"])),
        };
        let name = self
            .tab()
            .map(|tab| Path::new(&tab.name).with_extension(extension).to_string_lossy().into_owned());
        self.choose(Purpose::Model { format }, "Exportar modelo 3D", vec![filter], name);
    }

    pub fn export_model(&mut self, format: &str, path: &Path) {
        if !self.model_is_current() {
            return self.fail("El modelo es del dibujo anterior. Espera al nuevo.".into());
        }
        let Some(model) = &self.viewer.model else { return };
        let title = path.file_stem().map(|name| name.to_string_lossy().into_owned()).unwrap_or_default();
        let (text, extension) = match format {
            "xyz" => (Some(model.xyz(&title)), "xyz"),
            "mol" => (model.molfile(&title), "mol"),
            "gaussian" => (Some(model.quantum_input(format, &self.prefs.calculation)), "gjf"),
            "orca" => (Some(model.quantum_input(format, &self.prefs.calculation)), "inp"),
            _ => (Some(model.quantum_input(format, &self.prefs.calculation)), "nw"),
        };
        let Some(text) = text else {
            return self.fail("Un molfile V2000 admite como mucho 999 átomos.".into());
        };
        let path =
            if path.extension().is_some() { path.to_path_buf() } else { path.with_extension(extension) };
        match crate::app::files_write(&path, text.as_bytes()) {
            Ok(()) => self.say(format!("Exportado a {}", path.display())),
            Err(error) => self.fail(format!("No se pudo exportar: {error}")),
        }
    }

    /// Lleva al papel lo que se ve, sobre fondo blanco.
    fn insert_model_image(&mut self) {
        if !self.model_is_current() {
            return self.fail("El modelo es del dibujo anterior. Espera al nuevo.".into());
        }
        let viewer = &self.viewer;
        let Some(model) = &viewer.model else { return };
        const SIDE: f64 = 300.0;
        const DENSITY: f64 = 4.0;
        let mut camera = viewer.camera;
        camera.fit(model, viewer.style, (SIDE, SIDE));
        let size = (SIDE * DENSITY) as usize;
        let shot = Shot {
            camera,
            style: viewer.style,
            hydrogens: !viewer.without_hydrogens,
            size: (size, size),
            scale: DENSITY,
            background: [255; 3],
            fine: true,
        };
        let rgb = ballstick::draw(model, &shot);
        let rgba = rgb.chunks_exact(3).flat_map(|p| [p[0], p[1], p[2], 255]).collect();
        let image = chemuson_render::scene::Bitmap { width: size as u32, height: size as u32, rgba };
        if let Some(png) = chemuson_render::png::encode_bitmap(&image) {
            self.place_image(png, "image/png", Some("modelo-3d.png".into()));
        }
    }
}

/// Posición en el papel de los átomos del modelo que vienen del dibujo.
fn paper(model: &Model, source: &MolGraph) -> Vec<(usize, f64, f64)> {
    let graph = abbreviations::expand(source);
    let place = |(index, atom): (usize, &model3d::Atom)| {
        let drawn = graph.atom(atom.source?)?;
        Some((index, drawn.x, drawn.y))
    };
    model.atoms.iter().enumerate().filter_map(place).collect()
}

pub fn show(app: &mut App, ui: &mut Ui) {
    app.receive_frames();
    app.follow_molecule();
    let p = app.palette;
    let count = app.viewer.molecules;
    let detail = match (&app.viewer.model, count) {
        (Some(model), 1) => format!("{} átomos con sus hidrógenos", model.atoms.len()),
        (Some(_), _) => format!("Una de {count} moléculas; selecciona otra para verla"),
        _ => String::new(),
    };
    title(ui, app, "Modelo 3D", &detail);
    ui.add_space(6.0);
    let options = [
        (Style::Balls, "Bolas", "Bolas y varillas"),
        (Style::Sticks, "Varillas", "Sólo varillas"),
        (Style::Space, "Espacial", "Radios de Van der Waals"),
        (Style::Wire, "Alambre", "Líneas finas"),
    ];
    if let Some(style) = segmented(ui, &p, &options, Some(app.viewer.style)) {
        app.viewer.style = style;
        app.viewer.fitted = false;
    }
    ui.add_space(6.0);
    canvas(app, ui);
    if app.viewer.model.is_none() {
        if app.viewer.error.is_some() && secondary(ui, "Generar de nuevo").clicked() {
            app.build_model();
        }
        return;
    }
    measures(app, ui);
    geometry(app, ui);
    section(ui, &p, "Llevar a otro sitio");
    ui.horizontal_wrapped(|ui| {
        if !app.model_is_current() {
            ui.disable();
        }
        if secondary(ui, "Insertar imagen").clicked() {
            app.insert_model_image();
        }
        ui.menu_button("Exportar", |ui| {
            for (format, name) in [
                ("xyz", "Coordenadas XYZ…"),
                ("mol", "Molfile 3D…"),
                ("gaussian", "Entrada de Gaussian…"),
                ("orca", "Entrada de ORCA…"),
                ("nwchem", "Entrada de NWChem…"),
            ] {
                if ui.button(name).clicked() {
                    // Los tres programas de cálculo preguntan primero qué se
                    // les manda; los formatos de coordenadas, no.
                    match format {
                        "xyz" | "mol" => app.ask_model(format),
                        _ => app.dialog = Some(crate::dialogs::Dialog::Calculation(format)),
                    }
                }
            }
        });
    });
}

fn canvas(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let width = ui.available_width();
    let size = Vec2::new(width, (width * 1.02).min(420.0));
    let (rect, response) = ui.allocate_exact_size(size, Sense::click_and_drag());
    let response = response.on_hover_cursor(egui::CursorIcon::Grab);
    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Image, true, "Modelo 3D"));
    let background = p.field;
    ui.painter().rect(rect, 8, background, Stroke::new(1.0, p.line), egui::StrokeKind::Inside);
    let message = |ui: &Ui, text: &str| {
        let font = egui::FontId::proportional(13.0);
        let galley = ui.painter().layout(text.to_owned(), font, p.soft, width - 40.0);
        let at = rect.center() - galley.size() / 2.0;
        ui.painter().galley(at, galley, p.soft);
    };
    let viewer = &mut app.viewer;
    let Some(model) = viewer.model.as_ref() else {
        let text = match (&viewer.error, &viewer.job) {
            (Some(error), _) => error.as_str(),
            (None, Some(_)) => "Calculando…",
            _ => "Dibuja una molécula para ver aquí su forma.",
        };
        return message(ui, text);
    };
    let points = (f64::from(rect.width()), f64::from(rect.height()));
    if !viewer.fitted || response.double_clicked() {
        viewer.camera.fit(model, viewer.style, points);
        viewer.fitted = true;
    }
    let hydrogens = !viewer.without_hydrogens;
    let moved = response.drag_delta();
    if response.dragged_by(PointerButton::Primary) {
        viewer.camera.orbit(f64::from(moved.x) * 0.012, f64::from(moved.y) * 0.012);
    } else if response.dragged() {
        let camera = &mut viewer.camera;
        let (x, y) = (f64::from(moved.x) / camera.scale, f64::from(moved.y) / camera.scale);
        for i in 0..3 {
            camera.center[i] += camera.axes[1][i] * y - camera.axes[0][i] * x;
        }
    }
    if response.hovered() {
        let (wheel, pinch) = ui.input_mut(|i| {
            let wheel = i.smooth_scroll_delta.y;
            i.smooth_scroll_delta = Vec2::ZERO;
            (wheel, i.zoom_delta())
        });
        let factor = f64::from((wheel * 0.004).exp() * pinch);
        viewer.camera.scale = (viewer.camera.scale * factor).clamp(2.0, 400.0);
    }
    if let Some(at) = response.interact_pointer_pos().filter(|_| response.clicked()) {
        let from = at - rect.center();
        let (x, y) = (f64::from(from.x), f64::from(from.y));
        match ballstick::pick(model, &viewer.camera, viewer.style, hydrogens, x, y) {
            None => viewer.picked.clear(),
            Some(atom) => match viewer.picked.iter().position(|other| *other == atom) {
                Some(index) => {
                    viewer.picked.remove(index);
                }
                None => {
                    if viewer.picked.len() == 4 {
                        viewer.picked.clear();
                    }
                    viewer.picked.push(atom);
                }
            },
        }
    }
    let scale = f64::from(ui.ctx().pixels_per_point());
    let pixels = ((points.0 * scale) as usize - 2, (points.1 * scale) as usize - 2);
    // Mientras se mueve, sin suavizar: importa más que responda.
    let moving = response.dragged() || viewer.job.is_some();
    let shot = Shot {
        camera: viewer.camera,
        style: viewer.style,
        hydrogens,
        size: pixels,
        scale,
        background: [background.r(), background.g(), background.b()],
        fine: !moving,
    };
    let look = (viewer.version, shot);
    if viewer.texture.as_ref().map(|(old, _)| old) != Some(&look) {
        let rgb = ballstick::draw(model, &shot);
        let image = egui::ColorImage::from_rgb([pixels.0, pixels.1], &rgb);
        match &mut viewer.texture {
            Some((old, texture)) => {
                texture.set(image, egui::TextureOptions::LINEAR);
                *old = look;
            }
            None => {
                let texture = ui.ctx().load_texture("modelo-3d", image, egui::TextureOptions::LINEAR);
                viewer.texture = Some((look, texture));
            }
        }
    }
    if let Some((_, texture)) = &viewer.texture {
        let inner = Rect::from_center_size(rect.center(), rect.size() - Vec2::splat(2.0 / scale as f32));
        let whole = Rect::from_min_max(egui::Pos2::ZERO, egui::Pos2::new(1.0, 1.0));
        ui.painter().image(texture.id(), inner, whole, Color32::WHITE);
    }
    let painter = ui.painter_at(rect);
    let place = |atom: usize| {
        let [x, y, _] = viewer.camera.view(model.atoms[atom].at);
        rect.center() + Vec2::new((x * viewer.camera.scale) as f32, (-y * viewer.camera.scale) as f32)
    };
    for pair in viewer.picked.windows(2) {
        let line = [place(pair[0]), place(pair[1])];
        painter.extend(egui::Shape::dashed_line(&line, Stroke::new(1.5, p.accent), 5.0, 4.0));
    }
    for (order, &atom) in viewer.picked.iter().enumerate() {
        let r = (ballstick::radius(&model.atoms[atom].element, viewer.style) * viewer.camera.scale) as f32;
        let r = r.max(5.0) + 2.5;
        painter.circle_stroke(place(atom), r, Stroke::new(2.0, p.accent));
        let badge = place(atom) + Vec2::splat(r * 0.72);
        painter.circle_filled(badge, 7.5, p.accent);
        painter.text(badge, Align2::CENTER_CENTER, order + 1, semibold(10.5), p.on_accent);
    }
    let current = app.model_is_current();
    if app.viewer.job.is_some() || !current {
        ui.painter().text(
            rect.left_bottom() + Vec2::new(10.0, -8.0),
            Align2::LEFT_BOTTOM,
            if current { "Calculando…" } else { "Del dibujo anterior: calculando…" },
            egui::FontId::proportional(11.5),
            p.soft,
        );
    }
    let corner = Rect::from_min_size(rect.right_top() + Vec2::new(-38.0, 6.0), Vec2::splat(32.0));
    // Aparte, para que el botón no mueva lo que viene detrás del dibujo.
    let mut over = ui.new_child(egui::UiBuilder::new().max_rect(corner));
    if IconButton::new("fit", "Encajar la molécula").show(&mut over, &p).clicked() {
        app.viewer.fitted = false;
        ui.ctx().request_repaint();
    }
}

fn measures(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    section(ui, &p, "Medidas");
    let viewer = &mut app.viewer;
    let Some(model) = viewer.model.as_mut() else { return };
    let Some(now) = model.measure(&viewer.picked) else {
        let text = "Pulsa dos átomos para medir su distancia, tres para un ángulo y cuatro para un diedro.";
        ui.label(egui::RichText::new(text).size(12.0).color(p.faint));
        return;
    };
    let (name, unit, range, speed) = match viewer.picked.len() {
        2 => ("Distancia", " Å", 0.5..=6.0, 0.01),
        3 => ("Ángulo", "°", 20.0..=180.0, 0.5),
        _ => ("Diedro", "°", -180.0..=180.0, 1.0),
    };
    let names: Vec<String> = viewer.picked.iter().map(|i| model.atoms[*i].element.clone()).collect();
    let mut value = now;
    let mut problem = None;
    let decimals = if viewer.picked.len() == 2 { 3 } else { 1 };
    row(ui, &p, name, |ui| {
        let field =
            DragValue::new(&mut value).suffix(unit).speed(speed).range(range).fixed_decimals(decimals);
        let help = "Escribe o arrastra para cambiarla; se mueve el lado del último átomo.";
        if tip(ui.add(field), &p, name, help, "").changed() && (value - now).abs() > 1e-6 {
            problem = Some(model.adjust(&viewer.picked, value));
        }
    });
    ui.label(egui::RichText::new(names.join(" – ")).size(12.0).color(p.faint));
    match problem {
        Some(Ok(())) => viewer.version += 1,
        Some(Err(text)) => app.say(text),
        None => {}
    }
}

fn geometry(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    section(ui, &p, "Geometría");
    row(ui, &p, "Método", |ui| {
        let current =
            FIELDS.iter().find(|(field, _)| *field == app.viewer.field).map_or("", |(_, name)| name);
        egui::ComboBox::from_id_salt("campo-3d").selected_text(current).show_ui(ui, |ui| {
            for (field, name) in FIELDS {
                ui.selectable_value(&mut app.viewer.field, field, name);
            }
        });
    });
    let mut shown = !app.viewer.without_hydrogens;
    if ui.checkbox(&mut shown, "Mostrar hidrógenos").changed() {
        app.viewer.without_hydrogens = !shown;
        app.viewer.picked.clear();
    }
    if let Some(model) = &app.viewer.model {
        if let Some(energy) = model.energy {
            row(ui, &p, "Energía", |ui| {
                let help = format!(
                    "Calculada con {}. Sólo sirve para comparar formas de la misma molécula.",
                    model.method
                );
                let text = format!("{} kcal/mol", format!("{energy:.2}").replace('.', ",").replace('-', "−"));
                tip(ui.label(text), &p, "Energía", &help, "");
            });
        }
        if !model.note.is_empty() {
            let text = "No se pudo optimizar; se muestra la geometría inicial.";
            ui.label(egui::RichText::new(text).size(12.0).color(p.warning));
        }
        let radicals = model.electrons;
        if radicals > 0 {
            let text = format!("{radicals} {} sin aparear", plural(radicals as usize, "electrón"));
            ui.label(egui::RichText::new(text).size(12.0).color(p.faint));
        }
    }
    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        if app.viewer.job.is_some() {
            if secondary(ui, "Detener").clicked() {
                if let Some(job) = &app.viewer.job {
                    job.cancel();
                }
            }
            return;
        }
        if secondary(ui, "Relajar").clicked() {
            app.relax_model();
        }
        if secondary(ui, "Generar de nuevo").clicked() {
            app.build_model();
        }
    });
}
