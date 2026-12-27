//! Barra de herramientas y opciones de la herramienta activa.

use chemuson_document::{Document, Point};
use chemuson_editor::tool::{ARROWS, BONDS, BRACKETS, SYMBOLS};
use chemuson_editor::{insert, BondSpec, ChargeMode, RingSpec, Symbol, Tool};
use chemuson_render::{diagram, orbital};
use egui::{Align2, Color32, Rect, Sense, Ui, Vec2};

use crate::app::App;
use crate::commands::find;
use crate::widgets::{self, separator, IconButton};

/// Última variante usada de cada familia.
#[derive(Clone, Debug)]
pub struct LastTools {
    pub arrow: String,
    pub bracket: String,
    pub orbital: String,
    pub energy: String,
    pub charge: ChargeMode,
    pub symbol: Symbol,
}

impl Default for LastTools {
    fn default() -> Self {
        LastTools {
            arrow: "forward".into(),
            bracket: "[]".into(),
            orbital: orbital::DEFAULT_KIND.into(),
            energy: "sublevel_p".into(),
            charge: ChargeMode::Cycle,
            symbol: Symbol::Radical,
        }
    }
}

const BOND_ICONS: [&str; 11] = [
    "bond-flat",
    "bond-double",
    "bond-triple",
    "bond-aromatic",
    "bond-wedge",
    "bond-hashed",
    "bond-wavy",
    "bond-bold",
    "bond-interaction",
    "bond-coordination",
    "bond-flex",
];

fn arrow_icon(kind: &str) -> String {
    let name = match kind {
        "curved_fishhook" => "arrow-curved-fishhook".to_owned(),
        other => format!("arrow-{}", other.replace('_', "-")),
    };
    name
}

pub fn bond_index(spec: &BondSpec) -> usize {
    BONDS.iter().position(|(b, _)| b == spec).unwrap_or(0)
}

/// Dos herramientas de la misma familia comparten botón.
fn same_family(a: &Tool, b: &Tool) -> bool {
    std::mem::discriminant(a) == std::mem::discriminant(b)
}

pub fn rail(app: &mut App, ui: &mut Ui) {
    let last = app.last.clone();
    // Herramienta, icono, nombre, ayuda y tecla.
    type Item = (Tool, &'static str, &'static str, &'static str, &'static str);
    let tools: [&[Item]; 5] = [
        &[
            (
                Tool::Select,
                "pointer",
                "Seleccionar",
                "Clic para elegir, arrastrar para mover. En vacío, recuadro; con Ctrl, lazo.",
                "V",
            ),
            (Tool::Lasso, "lasso", "Lazo", "Rodea lo que quieras seleccionar.", "A"),
            (Tool::Tilt, "tilt", "Inclinar en 3D", "Arrastra para girar la molécula fuera del plano.", ""),
        ],
        &[
            (
                Tool::Bond,
                BOND_ICONS[bond_index(&app.options.bond)],
                "Enlace",
                "Clic en un átomo para crecer; arrastra para elegir dirección.",
                "B",
            ),
            (Tool::Chain, "chain", "Cadena", "Arrastra para dibujar una cadena en zigzag.", "L"),
            (
                Tool::Ring,
                ring_icon(app.options.ring),
                "Anillo",
                "Clic en la hoja, en un átomo o en un enlace para fusionar.",
                "R",
            ),
            (Tool::Atom, "atom", "Átomo o grupo", "Cambia el elemento de un átomo o crea uno nuevo.", "C"),
        ],
        &[
            (Tool::Charge(last.charge), "charge", "Carga formal", "Cambia la carga del átomo.", ""),
            (
                Tool::Symbol(last.symbol),
                "corner",
                "Electrones y símbolos",
                "Radicales, pares solitarios y cargas parciales.",
                "",
            ),
            (Tool::Wavy, "wavy-anchor", "Punto de unión", "Marca ondulada donde se corta la estructura.", ""),
        ],
        &[
            (Tool::Text, "text", "Texto", "Clic para escribir.", "T"),
            (Tool::Arrow(last.arrow), "arrow-forward", "Flecha", "Arrastra de principio a fin.", "N"),
            (
                Tool::Bracket(last.bracket),
                "bracket",
                "Corchetes y marcos",
                "Arrastra el recuadro que quieres rodear.",
                "G",
            ),
            (
                Tool::Orbital(last.orbital),
                "orbital",
                "Orbital",
                "Clic en un átomo o arrastra para orientarlo.",
                "O",
            ),
            (
                Tool::Energy(last.energy),
                "energy-levels",
                "Diagrama de orbitales",
                "Cajas de electrones y niveles de energía.",
                "E",
            ),
        ],
        &[(Tool::Erase, "eraser", "Borrar", "Clic o arrastra sobre lo que quieras borrar.", "X")],
    ];
    let current = app.tool();
    let height: f32 = tools.iter().map(|g| g.len() as f32 * 34.0 + 9.0).sum();
    // En pantallas bajas la barra pasa a dos columnas.
    let columns = if ui.available_height() < height + 6.0 { 2 } else { 1 };
    let mut chosen = None;
    ui.spacing_mut().item_spacing = Vec2::new(2.0, 2.0);
    for (i, group) in tools.iter().enumerate() {
        if i > 0 {
            let (rect, _) = ui.allocate_exact_size(Vec2::new(ui.available_width(), 7.0), Sense::hover());
            let line = egui::Stroke::new(1.0, app.palette.line);
            ui.painter().hline(
                rect.shrink2(Vec2::new(6.0, 0.0)).x_range(),
                rect.center().y.round() + 0.5,
                line,
            );
        }
        for row in group.chunks(columns) {
            ui.horizontal(|ui| {
                for (tool, icon, name, help, keys) in row {
                    let button = IconButton {
                        help,
                        keys,
                        selected: same_family(&current, tool),
                        size: Vec2::splat(32.0),
                        ..IconButton::new(icon, name)
                    };
                    let response = if *name == "Electrones y símbolos" {
                        symbol_button(ui, app, button)
                    } else {
                        button.show(ui, &app.palette)
                    };
                    if response.clicked() {
                        chosen = Some(tool.clone());
                    }
                }
            });
        }
    }
    if let Some(tool) = chosen {
        app.set_tool(tool);
    }
}

/// Dos puntos sobre una letra: electrones.
fn symbol_button(ui: &mut Ui, app: &App, button: IconButton<'_>) -> egui::Response {
    let (selected, icon) = (button.selected, IconButton { icon: "", ..button });
    let response = icon.show(ui, &app.palette);
    let color = widgets::tint(&response, selected, true, &app.palette);
    let c = response.rect.center();
    ui.painter().text(
        c + Vec2::new(0.0, 2.5),
        Align2::CENTER_CENTER,
        "A",
        egui::FontId::proportional(14.0),
        color,
    );
    for x in [-3.0, 3.0] {
        ui.painter().circle_filled(c + Vec2::new(x, -8.5), 1.7, color);
    }
    response
}

fn ring_icon(ring: RingSpec) -> &'static str {
    match (ring.size, ring.aromatic) {
        (6, true) => "benzene",
        (5, true) => "cp",
        (3, _) => "ring3",
        (4, _) => "ring4",
        (5, _) => "ring5",
        (7, _) => "ring7",
        (8, _) => "ring8",
        _ => "ring",
    }
}

/// Opciones de la herramienta activa, en la barra de acciones.
pub fn options(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    match app.tool() {
        Tool::Select | Tool::Lasso | Tool::Tilt => {
            if app.editing_text() {
                crate::inspector::text_bar(app, ui);
            } else {
                arrange(app, ui);
            }
        }
        Tool::Text => crate::inspector::text_bar(app, ui),
        Tool::Bond => {
            let current = bond_index(&app.options.bond);
            for (i, (spec, name)) in BONDS.iter().enumerate() {
                if matches!(i, 4 | 7) {
                    separator(ui, &p);
                }
                let button = IconButton { selected: i == current, ..IconButton::new(BOND_ICONS[i], name) };
                if button.show(ui, &p).clicked() {
                    app.options.bond = *spec;
                }
            }
            separator(ui, &p);
            constraints(app, ui);
        }
        Tool::Chain => constraints(app, ui),
        Tool::Ring => {
            const RINGS: [(usize, bool, &str); 9] = [
                (6, true, "Benceno"),
                (5, true, "Anillo aromático de cinco"),
                (3, false, "Ciclopropano"),
                (4, false, "Ciclobutano"),
                (5, false, "Ciclopentano"),
                (6, false, "Ciclohexano"),
                (7, false, "Cicloheptano"),
                (8, false, "Ciclooctano"),
                (9, false, "Otro tamaño"),
            ];
            for (size, aromatic, name) in RINGS.iter().take(8) {
                let ring = RingSpec { size: *size, aromatic: *aromatic };
                let selected = app.options.ring == ring;
                if (IconButton { selected, ..IconButton::new(ring_icon(ring), name) }).show(ui, &p).clicked()
                {
                    app.options.ring = ring;
                }
            }
            separator(ui, &p);
            ui.label("Átomos");
            let mut size = app.options.ring.size;
            if ui.add(egui::DragValue::new(&mut size).range(3..=20)).changed() {
                app.options.ring = RingSpec { size, aromatic: false };
            }
        }
        Tool::Atom => {
            elements(app, ui);
        }
        Tool::Charge(mode) => {
            let modes = [
                (ChargeMode::Cycle, "charge", "Recorrer 0, +1, −1"),
                (ChargeMode::Plus, "charge-plus", "Sumar una carga"),
                (ChargeMode::Minus, "charge-minus", "Restar una carga"),
            ];
            for (value, icon, name) in modes {
                if (IconButton { selected: mode == value, ..IconButton::new(icon, name) })
                    .show(ui, &p)
                    .clicked()
                {
                    app.set_tool(Tool::Charge(value));
                }
            }
        }
        Tool::Symbol(current) => {
            for (symbol, name) in SYMBOLS {
                let text = match symbol {
                    Symbol::Plus => "+",
                    Symbol::Minus => "−",
                    Symbol::Radical => "•",
                    Symbol::LonePair => "••",
                    Symbol::RadicalCation => "•+",
                    Symbol::RadicalAnion => "•−",
                    Symbol::PartialPlus => "δ+",
                    Symbol::PartialMinus => "δ−",
                };
                if text_button(ui, app, text, name, current == symbol).clicked() {
                    app.set_tool(Tool::Symbol(symbol));
                }
            }
        }
        Tool::Arrow(current) => {
            for (kind, name) in ARROWS {
                let icon = arrow_icon(kind);
                if (IconButton { selected: current == kind, ..IconButton::new(&icon, name) })
                    .show(ui, &p)
                    .clicked()
                {
                    app.set_tool(Tool::Arrow(kind.into()));
                }
            }
        }
        Tool::Bracket(current) => {
            for (kind, name) in BRACKETS {
                let selected = current == kind;
                let response = match kind {
                    "corner" | "frame" => IconButton { selected, ..IconButton::new(kind, name) }.show(ui, &p),
                    "rounded_frame" => {
                        IconButton { selected, ..IconButton::new("rounded-frame", name) }.show(ui, &p)
                    }
                    _ => text_button(ui, app, kind, name, selected),
                };
                if response.clicked() {
                    app.set_tool(Tool::Bracket(kind.into()));
                }
            }
        }
        Tool::Orbital(current) => {
            let label = orbital::display_name(&current);
            egui::ComboBox::from_id_salt("orbitales")
                .selected_text(label)
                .width(230.0)
                .height(420.0)
                .show_ui(ui, |ui| {
                    for row in orbital::PALETTE {
                        ui.horizontal(|ui| {
                            for kind in row {
                                let build = |d: &mut Document| _ = insert::orbital(d, kind, Point::default());
                                let name = orbital::display_name(kind);
                                if thumbnail(ui, app, kind, &name, Vec2::splat(46.0), current == *kind, build)
                                {
                                    app.set_tool(Tool::Orbital((*kind).into()));
                                    ui.close();
                                }
                            }
                        });
                    }
                });
        }
        Tool::Energy(current) => {
            let label = diagram::preset_of(&current).name;
            egui::ComboBox::from_id_salt("energia").selected_text(label).width(200.0).height(420.0).show_ui(
                ui,
                |ui| {
                    for preset in diagram::PRESETS.iter() {
                        if ui.selectable_label(current == preset.kind, preset.name).clicked() {
                            app.set_tool(Tool::Energy(preset.kind.into()));
                        }
                    }
                },
            );
            ui.label(
                egui::RichText::new("Con el diagrama activo: ↑ ↓ rellenan y ← → cambian de caja.")
                    .color(p.faint)
                    .size(12.0),
            );
        }
        Tool::Place(placement) => {
            ui.label(egui::RichText::new(&placement.name).font(crate::theme::semibold(13.0)));
            ui.label(egui::RichText::new("Clic para colocar; Esc para terminar.").color(p.faint));
        }
        Tool::Erase => {
            _ = ui.label(
                egui::RichText::new("Clic o arrastra para borrar. Mayús no borra anotaciones.")
                    .color(p.faint),
            )
        }
        Tool::Sphere => _ = ui.label("Clic para colocar un centro de coordinación."),
        Tool::Wavy => _ = ui.label(egui::RichText::new("Clic en un átomo terminal.").color(p.faint)),
    }
}

fn constraints(app: &mut App, ui: &mut Ui) {
    ui.checkbox(&mut app.options.fixed_angles, "Ángulos fijos")
        .on_hover_text("Ajusta la dirección a pasos de 30°.");
    ui.checkbox(&mut app.options.fixed_lengths, "Longitud fija")
        .on_hover_text("Usa siempre la longitud de enlace del documento.");
}

fn elements(app: &mut App, ui: &mut Ui) {
    let current = app.options.element.clone();
    for symbol in chemuson_editor::labels::COMMON_ELEMENTS {
        if text_button(ui, app, symbol, crate::inspector::element_name(symbol), current == symbol).clicked() {
            app.options.element = symbol.into();
        }
    }
    separator(ui, &app.palette);
    let mut text = current;
    let field = egui::TextEdit::singleline(&mut text).desired_width(64.0).hint_text("Grupo");
    let response = ui.add(field).on_hover_text("Elemento, isótopo, carga o abreviatura: 13C, NH4+, Boc, R1…");
    if response.changed() {
        app.options.element = text;
    }
    if ui.button("Tabla periódica").clicked() {
        app.dialog = Some(crate::dialogs::Dialog::PeriodicTable);
    }
}

fn arrange(app: &mut App, ui: &mut Ui) {
    let groups: [&[&str]; 4] = [
        &["arrange.left_90", "arrange.right_90", "arrange.flip_h", "arrange.flip_v", "branch.arrange"],
        &["arrange.align_left", "arrange.align_center", "arrange.align_right"],
        &["arrange.align_top", "arrange.align_middle", "arrange.align_bottom"],
        &["arrange.distribute_h", "arrange.distribute_v"],
    ];
    for (i, group) in groups.iter().enumerate() {
        if ui.available_width() < group.len() as f32 * 32.0 {
            break;
        }
        if i > 0 {
            separator(ui, &app.palette);
        }
        for id in *group {
            command_button(app, ui, id);
        }
    }
}

/// Botón de una orden.
pub fn command_button(app: &mut App, ui: &mut Ui, id: &str) -> egui::Response {
    let command = find(id);
    let keys = app.first_keys(command);
    let button = IconButton {
        help: command.help,
        keys: &keys,
        enabled: app.can(command.need),
        ..IconButton::new(command.icon, command.name.trim_end_matches('…'))
    };
    let response = button.show(ui, &app.palette);
    if response.clicked() {
        app.run(command);
    }
    response
}

pub fn text_button(ui: &mut Ui, app: &App, text: &str, name: &str, selected: bool) -> egui::Response {
    let p = &app.palette;
    let (rect, response) = ui.allocate_exact_size(Vec2::splat(30.0), Sense::click());
    response.widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, true, selected, name));
    widgets::surface(ui, rect, &response, selected, true, p);
    let color = widgets::tint(&response, selected, true, p);
    let font = if selected { crate::theme::semibold(14.0) } else { egui::FontId::proportional(14.0) };
    ui.painter().text(rect.center(), Align2::CENTER_CENTER, text, font, color);
    widgets::tip(response, p, name, "", "")
}

/// Botón con el dibujo real de lo que inserta.
pub fn thumbnail(
    ui: &mut Ui,
    app: &App,
    key: &str,
    name: &str,
    size: Vec2,
    selected: bool,
    build: impl FnOnce(&mut Document),
) -> bool {
    let p = &app.palette;
    let (rect, response) = ui.allocate_exact_size(size, Sense::click());
    response.widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, true, selected, name));
    // Siempre sobre papel: los colores del dibujo están pensados para blanco.
    let paper = rect.shrink(1.0);
    let line = match () {
        () if selected => egui::Stroke::new(2.0, p.accent),
        () if response.hovered() || response.has_focus() => egui::Stroke::new(1.5, p.accent),
        () => egui::Stroke::new(1.0, p.line),
    };
    ui.painter().rect(paper, 6, Color32::WHITE, line, egui::StrokeKind::Inside);
    if ui.is_rect_visible(rect) {
        if let Some(texture) = app.thumbnail(ui.ctx(), key, paper.size() - Vec2::splat(4.0), build) {
            let uv = Rect::from_min_max(egui::Pos2::ZERO, egui::pos2(1.0, 1.0));
            ui.painter().image(texture, paper.shrink(2.0), uv, Color32::WHITE);
        }
    }
    widgets::tip(response, p, name, "", "").clicked()
}

pub fn bond_icon(index: usize) -> &'static str {
    BOND_ICONS[index]
}
