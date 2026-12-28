//! Inserción y ajuste de diagramas de niveles, placas de CCF y geles.

use chemuson_document::{AnnotationKind, Document, Point, Selection};
use chemuson_editor::diagrams::{self, Geometry, Ordering, FIRST_ROW, SECOND_ROW};
use chemuson_editor::insert;
use chemuson_editor::tool::Tool;
use chemuson_render::plate::Plate;
use egui::{ComboBox, DragValue, Key, Stroke, StrokeKind, TextureHandle, Ui, Vec2};
use serde_json::{json, Value};

use crate::app::App;
use crate::dialogs::{buttons, heading};
use crate::inspector::note_edit;
use crate::widgets::{primary, row, secondary, section, segmented, IconButton};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Kind {
    #[default]
    Atomic,
    Molecular,
    Field,
    Tlc,
    Gel,
}

/// Lo elegido en el diálogo de inserción.
pub struct Builder {
    kind: Kind,
    element: String,
    charge: i32,
    compact: bool,
    pair: [&'static str; 2],
    pair_charge: i32,
    d_electrons: usize,
    ordering: Ordering,
    geometry: Geometry,
    low_spin: bool,
    lanes: usize,
    preview: Option<(String, TextureHandle)>,
}

impl Default for Builder {
    fn default() -> Self {
        Builder {
            kind: Kind::default(),
            element: "Fe".into(),
            charge: 0,
            compact: false,
            pair: ["O", "O"],
            pair_charge: 0,
            d_electrons: 6,
            ordering: Ordering::default(),
            geometry: Geometry::default(),
            low_spin: false,
            lanes: 4,
            preview: None,
        }
    }
}

impl Builder {
    fn place(&self, document: &mut Document, center: Point) -> Option<u64> {
        let value = match self.kind {
            Kind::Atomic => diagrams::atomic(self.element.trim(), self.charge, self.compact)?,
            Kind::Molecular => {
                diagrams::molecular_as(self.pair[0], self.pair[1], self.pair_charge, self.ordering)?
            }
            Kind::Field => diagrams::ligand_field(self.d_electrons, self.geometry, self.low_spin),
            Kind::Tlc | Kind::Gel => {
                let gel = self.kind == Kind::Gel;
                document.begin("Insertar placa");
                let id = insert::plate(document, gel, self.lanes, center);
                document.edit_annotation(id, |note| {
                    if let AnnotationKind::Plate(value) = &mut note.kind {
                        let plate = Plate::read(value);
                        value["pos"] = json!([center.x - plate.width / 2.0, center.y - plate.height / 2.0]);
                    }
                });
                document.commit();
                return Some(id);
            }
        };
        Some(insert::composite(document, value, center))
    }

    /// Lo que distingue un dibujo de otro, para no repetirlo sin motivo.
    fn key(&self) -> String {
        format!(
            "{:?}{}{}{}{:?}{}{}{:?}{}{}",
            self.kind,
            self.element,
            self.charge,
            self.compact,
            self.pair,
            self.pair_charge,
            self.d_electrons,
            self.geometry,
            self.low_spin,
            self.lanes
        )
    }
}

/// Devuelve si el diálogo sigue abierto.
pub fn dialog(app: &mut App, ui: &mut Ui, b: &mut Builder) -> bool {
    let p = app.palette;
    heading(ui, &p, "Insertar diagrama");
    let kinds = [
        (Kind::Atomic, "Átomo o ion", "Configuración electrónica"),
        (Kind::Molecular, "Molécula", "Orbitales moleculares de una diatómica"),
        (Kind::Field, "Complejo", "Desdoblamiento de los orbitales d"),
        (Kind::Tlc, "Placa CCF", "Cromatografía en capa fina"),
        (Kind::Gel, "Gel", "Electroforesis"),
    ];
    if let Some(kind) = segmented(ui, &p, &kinds, Some(b.kind)) {
        b.kind = kind;
    }
    ui.add_space(10.0);
    let charge = |ui: &mut Ui, value: &mut i32, range| {
        row(ui, &p, "Carga", |ui| ui.add(DragValue::new(value).range(range).speed(0.05)));
    };
    match b.kind {
        Kind::Atomic => {
            row(ui, &p, "Elemento", |ui| {
                ui.add(egui::TextEdit::singleline(&mut b.element).desired_width(70.0))
            });
            charge(ui, &mut b.charge, -4..=8);
            ui.checkbox(&mut b.compact, "Líneas en lugar de cajas en p, d y f");
        }
        Kind::Molecular => {
            row(ui, &p, "Átomos", |ui| {
                for (side, chosen) in b.pair.iter_mut().enumerate() {
                    ComboBox::from_id_salt(("átomo", side)).selected_text(*chosen).width(64.0).show_ui(
                        ui,
                        |ui| {
                            for symbol in FIRST_ROW.iter().chain(SECOND_ROW.iter()) {
                                ui.selectable_value(chosen, *symbol, *symbol);
                            }
                        },
                    );
                }
            });
            charge(ui, &mut b.pair_charge, -3..=3);
            // El orden de los 2p no se impone: la regla es el valor de
            // partida, pero quien dibuja manda. En la primera fila no hay
            // orbitales p que ordenar.
            let first_row = b.pair.iter().all(|symbol| FIRST_ROW.contains(symbol));
            if !first_row {
                row(ui, &p, "Orden 2p", |ui| {
                    for choice in [Ordering::Usual, Ordering::SigmaAbove, Ordering::SigmaBelow] {
                        ui.selectable_value(&mut b.ordering, choice, choice.name());
                    }
                });
            }
        }
        Kind::Field => {
            row(ui, &p, "Electrones d", |ui| {
                ui.add(DragValue::new(&mut b.d_electrons).range(0..=10).speed(0.05))
            });
            row(ui, &p, "Geometría", |ui| {
                ui.selectable_value(&mut b.geometry, Geometry::Octahedral, "Octaédrica");
                ui.selectable_value(&mut b.geometry, Geometry::Tetrahedral, "Tetraédrica");
                ui.selectable_value(&mut b.geometry, Geometry::SquarePlanar, "Plana cuadrada");
            });
            row(ui, &p, "Espín", |ui| {
                ui.selectable_value(&mut b.low_spin, false, "Alto");
                ui.selectable_value(&mut b.low_spin, true, "Bajo");
            });
        }
        Kind::Tlc | Kind::Gel => {
            row(ui, &p, "Calles", |ui| ui.add(DragValue::new(&mut b.lanes).range(1..=24).speed(0.05)));
        }
    }
    ui.add_space(10.0);
    let ready = preview(ui, &p, b);
    buttons(ui, |ui| {
        let accept = ui.add_enabled_ui(ready, |ui| primary(ui, &p, "Insertar").clicked()).inner;
        if ready && (accept || ui.input(|i| i.key_pressed(Key::Enter))) {
            app.editor(|e| {
                let center = e.insertion_point();
                if let Some(id) = e.edit(|d, _| b.place(d, center)) {
                    e.set_tool(Tool::Select);
                    e.select(Selection { annotations: [id].into(), ..Selection::default() });
                }
            });
            return false;
        }
        !secondary(ui, "Cancelar").clicked()
    })
}

/// Vista previa sobre papel; `false` si los datos no dan un diagrama.
fn preview(ui: &mut Ui, p: &crate::theme::Palette, b: &mut Builder) -> bool {
    let size = Vec2::new(ui.available_width(), 280.0);
    let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
    ui.painter().rect(rect, 8, egui::Color32::WHITE, Stroke::new(1.0, p.line), StrokeKind::Inside);
    let key = b.key();
    if b.preview.as_ref().map(|(old, _)| old) != Some(&key) {
        let mut document = Document::new();
        b.preview = b.place(&mut document, Point::default()).and_then(|_| {
            let scale = ui.ctx().pixels_per_point();
            let (w, h) = ((size.x * scale) as u32, (size.y * scale) as u32);
            let image = crate::canvas::preview(&document, w, h, f64::from(12.0 * scale))?;
            let image = egui::ColorImage::from_rgba_unmultiplied([w as usize, h as usize], &image.rgba);
            Some((key, ui.ctx().load_texture("diagrama", image, egui::TextureOptions::LINEAR)))
        });
    }
    let Some((_, texture)) = &b.preview else {
        let text = match b.kind {
            Kind::Atomic if chemuson_document::elements::atomic_number(b.element.trim()).is_none() => {
                "Escribe el símbolo de un elemento."
            }
            _ => "Esa carga no es posible.",
        };
        let font = egui::FontId::proportional(13.0);
        ui.painter().text(rect.center(), egui::Align2::CENTER_CENTER, text, font, egui::Color32::GRAY);
        return false;
    };
    let whole = egui::Rect::from_min_max(egui::Pos2::ZERO, egui::Pos2::new(1.0, 1.0));
    ui.painter().image(texture.id(), rect, whole, egui::Color32::WHITE);
    true
}

/// Cambia los datos de un diagrama o una placa como un paso deshacible.
fn change(app: &mut App, id: u64, key: &str, edit: impl FnOnce(&mut Value)) {
    note_edit(app, id, key, |note| {
        if let AnnotationKind::Diagram(value) | AnnotationKind::Plate(value) = &mut note.kind {
            edit(value);
        }
    });
}

fn plain(html: &str) -> String {
    let base = chemuson_document::TextStyle::default();
    chemuson_document::RichText::from_html(html, base).text()
}

pub fn edit_diagram(app: &mut App, ui: &mut Ui, id: u64, value: &Value) {
    let p = app.palette;
    let data = &value["semantic_diagram"];
    section(ui, &p, "DIAGRAMA");
    row(ui, &p, "Título", |ui| {
        let mut text = data["title"].as_str().unwrap_or_default().to_owned();
        if ui.add(egui::TextEdit::singleline(&mut text).desired_width(f32::INFINITY)).changed() {
            change(app, id, "título", |v| v["semantic_diagram"]["title"] = json!(text));
        }
    });
    for (key, name) in
        [("show_summary", "Mostrar el resumen"), ("show_lane_titles", "Mostrar los títulos de columna")]
    {
        let mut shown = data["metadata"][key].as_bool().unwrap_or(true);
        if ui.checkbox(&mut shown, name).changed() {
            change(app, id, key, |v| v["semantic_diagram"]["metadata"][key] = json!(shown));
        }
    }
    section(ui, &p, "ELECTRONES");
    // Mover electrones a mano es legítimo, pero el diagrama deja de ser el
    // estado fundamental y eso se dice aquí y en el propio dibujo.
    if data["metadata"]["ground_state"] == json!(false) {
        ui.horizontal_wrapped(|ui| {
            ui.label(
                egui::RichText::new("Estado excitado: no es el fundamental").color(p.warning).size(12.0),
            );
        });
        if secondary(ui, "Volver al fundamental").clicked() {
            change(app, id, "fundamental", diagrams::reset_to_ground);
        }
        ui.add_space(4.0);
    }
    let list = |key: &str| data[key].as_array().map(Vec::as_slice).unwrap_or_default();
    let several = list("lanes").len() > 1 && data["kind"] != "atomic";
    for (index, level) in list("levels").iter().enumerate() {
        let mut name = plain(level["label"].as_str().unwrap_or_default());
        if several {
            let lane = list("lanes").iter().find(|lane| lane["id"] == level["lane_id"]);
            let lane = lane.and_then(|lane| lane["title"].as_str()).unwrap_or_default();
            // En una molécula homonuclear, los dos átomos se llaman igual.
            let side = match level["lane_id"].as_str() {
                Some("left_atom") => " (izq.)",
                Some("right_atom") => " (der.)",
                _ => "",
            };
            name = format!("{}{side} · {name}", plain(lane));
        }
        let mut electrons = diagrams::electrons_of(level);
        let limit = level["degeneracy"].as_u64().unwrap_or(1) as usize * 2;
        ui.push_id(index, |ui| {
            row(ui, &p, &name, |ui| {
                if ui.add(DragValue::new(&mut electrons).range(0..=limit).speed(0.04)).changed() {
                    change(app, id, &format!("nivel{index}"), |v| {
                        diagrams::set_electrons(v, index, electrons)
                    });
                }
            });
        });
    }
}

const UNITS: [(&str, &str); 3] =
    [("Distance", "Distancia"), ("Mass(kDa)", "Masa (kDa)"), ("log(Mass/kDa)", "log(masa)")];

/// Ajusta el número de calles y el ancho de la placa en proporción.
fn set_lanes(value: &mut Value, lanes: usize) {
    let plate = Plate::read(value);
    value["width"] = json!(plate.width / plate.lanes as f64 * lanes as f64);
    value["lanes"] = json!(lanes);
    if !value["lanes_data"].is_array() {
        value["lanes_data"] = json!([]);
    }
    if let Some(data) = value["lanes_data"].as_array_mut() {
        data.resize_with(lanes, || json!({plate.mark_key(): []}));
    }
}

/// Punto nuevo en una calle, algo más abajo que el último.
fn add_mark(value: &mut Value, lane: usize) {
    let plate = Plate::read(value);
    let (top, bottom) = plate.run();
    let lane = &mut value["lanes_data"][lane];
    if !lane[plate.mark_key()].is_array() {
        lane[plate.mark_key()] = json!([]);
    }
    if let Some(marks) = lane[plate.mark_key()].as_array_mut() {
        let last = marks.last().and_then(|mark| mark["y"].as_f64()).unwrap_or((top + bottom) / 2.0 - 24.0);
        let y = if last + 24.0 > bottom { top + 12.0 } else { last + 24.0 };
        marks.push(if plate.gel {
            json!({"x": 0.0, "y": y, "width": 32.0, "height": 7.0, "color": "#ff1e293b", "show_label": true})
        } else {
            json!({"x": 0.0, "y": y, "width": 18.0, "height": 10.0, "color": "#b30f172a", "show_rf_label": true})
        });
    }
}

pub fn edit_plate(app: &mut App, ui: &mut Ui, id: u64, value: &Value) {
    let p = app.palette;
    let plate = Plate::read(value);
    let key = plate.mark_key();
    section(ui, &p, if plate.gel { "GEL" } else { "PLACA CCF" });
    row(ui, &p, "Calles", |ui| {
        let mut lanes = plate.lanes;
        if ui.add(DragValue::new(&mut lanes).range(1..=24).speed(0.05)).changed() {
            change(app, id, "calles", |v| set_lanes(v, lanes));
        }
    });
    let label = if plate.gel { "Mostrar valores" } else { "Mostrar Rf" };
    let mut toggles = vec![("show_labels", label)];
    if plate.gel {
        toggles.push(("show_scale", "Mostrar escala"));
    }
    for (field, name) in toggles {
        let mut on = value[field].as_bool().unwrap_or(true);
        if ui.checkbox(&mut on, name).changed() {
            change(app, id, field, |v| v[field] = json!(on));
        }
    }
    let unit = value["scale_unit"].as_str().unwrap_or("Distance").to_owned();
    if plate.gel {
        row(ui, &p, "Escala", |ui| {
            let name = UNITS.iter().find(|(key, _)| *key == unit).map_or("Distancia", |(_, name)| name);
            ComboBox::from_id_salt("escala-gel").selected_text(name).show_ui(ui, |ui| {
                for (key, name) in UNITS {
                    if ui.selectable_label(unit == key, name).clicked() {
                        change(app, id, "escala", |v| v["scale_unit"] = json!(key));
                    }
                }
            });
        });
        if unit != "Distance" {
            row(ui, &p, "Masas", |ui| {
                let mut low = value["mass_min_kda"].as_f64().unwrap_or(10.0);
                let mut high = value["mass_max_kda"].as_f64().unwrap_or(250.0);
                let a = ui.add(DragValue::new(&mut low).range(0.1..=high * 0.9).max_decimals(1)).changed();
                let b = ui.add(DragValue::new(&mut high).range(low * 1.1..=5000.0).max_decimals(0)).changed();
                if a || b {
                    change(app, id, "masas", |v| {
                        v["mass_min_kda"] = json!(low);
                        v["mass_max_kda"] = json!(high);
                    });
                }
            });
        }
    }
    section(ui, &p, if plate.gel { "BANDAS" } else { "MANCHAS" });
    let marks = chemuson_render::plate::marks(value);
    for lane in 0..plate.lanes {
        ui.push_id(lane, |ui| {
            ui.horizontal(|ui| {
                ui.label(egui::RichText::new(format!("Calle {}", lane + 1)).color(p.soft));
                if IconButton::new("plus", &format!("Añadir a la calle {}", lane + 1)).show(ui, &p).clicked()
                {
                    change(app, id, "añadir", |v| {
                        if v["lanes_data"].as_array().map_or(0, Vec::len) < plate.lanes {
                            set_lanes(v, plate.lanes);
                        }
                        add_mark(v, lane);
                    });
                }
            });
            for mark in marks.iter().filter(|mark| mark.lane == lane) {
                let index = mark.index;
                ui.push_id(index, |ui| {
                    ui.horizontal(|ui| {
                        ui.add_space(12.0);
                        let mut reading = plate.value_at(value, mark.center.y);
                        let mass = unit == "Mass(kDa)" && plate.gel;
                        let field = DragValue::new(&mut reading)
                            .speed(if mass { 0.5 } else { 0.005 })
                            .fixed_decimals(if mass { 1 } else { 2 })
                            .prefix(if plate.gel { "" } else { "Rf " });
                        if ui.add(field).changed() {
                            change(app, id, &format!("marca{lane}-{index}"), |v| {
                                let y = plate.y_for(v, reading);
                                v["lanes_data"][lane][key][index]["y"] = json!(y);
                            });
                        }
                        let data = &value["lanes_data"][lane][key][index];
                        let current = data["color"].as_str().map(str::to_owned);
                        let (_, rest) = current
                            .as_deref()
                            .unwrap_or("#ff000000")
                            .split_at_checked(1)
                            .unwrap_or(("", "0"));
                        let color = u32::from_str_radix(rest, 16).unwrap_or(0)
                            | if rest.len() < 8 { 0xff00_0000 } else { 0 };
                        let [a, r, g, b] = color.to_be_bytes();
                        let mut rgba = [r, g, b, a];
                        if ui.color_edit_button_srgba_unmultiplied(&mut rgba).changed() {
                            let [r, g, b, a] = rgba;
                            change(app, id, &format!("color{lane}-{index}"), |v| {
                                v["lanes_data"][lane][key][index]["color"] =
                                    json!(format!("#{a:02x}{r:02x}{g:02x}{b:02x}"));
                            });
                        }
                        if IconButton::new("trash", &format!("Quitar {} de la calle {}", index + 1, lane + 1))
                            .show(ui, &p)
                            .clicked()
                        {
                            change(app, id, "quitar", |v| {
                                if let Some(marks) = v["lanes_data"][lane][key].as_array_mut() {
                                    marks.remove(index);
                                }
                            });
                        }
                    });
                });
            }
        });
    }
}
