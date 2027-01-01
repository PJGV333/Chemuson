//! Ventana principal: menús, barra de acciones, pestañas, herramientas y estado.

use egui::{
    Align, Align2, CornerRadius, Event, Frame, Key, Layout, Margin, Panel as Side, Rect, Sense, Stroke, Ui,
    Vec2,
};

use crate::app::{file_name, App};
use crate::commands::{find, tool_for, Command, Entry, COMMANDS, MENUS};
use crate::prefs::Panel;
use crate::theme::{semibold, Appearance};
use crate::toolbox::{self, command_button};
use crate::widgets::{self, separator, tip, IconButton};
use crate::{dialogs, icons, inspector};

#[derive(Default)]
pub struct Search {
    pub text: String,
    pub index: usize,
}

pub fn show(app: &mut App, ui: &mut Ui) {
    let free = app.dialog.is_none() && app.search.is_none() && app.label.is_none();
    let keyboard = free && !egui::Popup::is_any_open(ui.ctx()) && !ui.ctx().egui_wants_keyboard_input();
    shortcuts(app, ui, free);
    let p = app.palette;
    let bar = |fill, margin| Frame::new().fill(fill).inner_margin(margin);
    Side::top("menus")
        .exact_size(36.0)
        .resizable(false)
        .frame(bar(p.bar, Margin::symmetric(8, 3)))
        .show(ui, |ui| menus(app, ui));
    Side::top("acciones")
        .exact_size(42.0)
        .resizable(false)
        .frame(bar(p.bar, Margin::symmetric(8, 5)))
        .show(ui, |ui| actions(app, ui));
    Side::top("pestañas")
        .exact_size(34.0)
        .resizable(false)
        .frame(bar(p.panel, Margin::symmetric(8, 0)))
        .show(ui, |ui| tabs(app, ui));
    Side::bottom("estado")
        .exact_size(28.0)
        .resizable(false)
        .frame(bar(p.bar, Margin::symmetric(10, 2)))
        .show(ui, |ui| status(app, ui));
    let compact = ui.available_height() < 604.0;
    Side::left("herramientas")
        .exact_size(if compact { 78.0 } else { 44.0 })
        .resizable(false)
        .frame(bar(p.bar, Margin::symmetric(5, 6)))
        .show(ui, |ui| toolbox::rail(app, ui));
    if app.prefs.inspector {
        let side = Side::right("panel")
            .default_size(app.prefs.inspector_width)
            .size_range(248.0..=460.0)
            .resizable(true)
            .frame(Frame::new().fill(p.panel))
            .show(ui, |ui| inspector::show(app, ui));
        app.prefs.inspector_width = side.response.rect.width();
    }
    egui::CentralPanel::no_frame().show(ui, |ui| {
        app.prepare(ui.available_size());
        if keyboard {
            app.pick_keys(ui);
        }
        let shown = app.guide_shown();
        let (wheel, index) = (app.prefs.wheel, app.active);
        let Some(tab) = app.tabs.get_mut(index) else { return };
        let outcome = tab.canvas.show(ui, &mut tab.editor, &p, wheel, keyboard, &shown);
        for at in outcome.picked {
            app.pick_number(at);
        }
        app.handle_requests();
        if let [letter] = outcome.typed.chars().collect::<Vec<_>>()[..] {
            if let Some(tool) = tool_for(letter, &app.last) {
                app.set_tool(tool);
            }
        }
        welcome(app, ui);
        dialogs::label_editor(app, ui);
        dialogs::context_menu(app, ui);
    });
    dialogs::show(app, ui.ctx());
    search(app, ui.ctx());
    toast(app, ui.ctx());
    copied_away(app, ui);
}

/// Lo que un campo de texto ha querido copiar sale por el portapapeles de
/// ChemUSON, que es el único que esta aplicación tiene. Se recoge al final
/// del fotograma, cuando los campos ya han visto sus pulsaciones.
fn copied_away(app: &mut App, ui: &Ui) {
    let copied: Vec<String> = ui.ctx().output_mut(|out| {
        let mut taken = Vec::new();
        out.commands.retain(|command| match command {
            egui::OutputCommand::CopyText(text) => {
                taken.push(text.clone());
                false
            }
            _ => true,
        });
        taken
    });
    for text in copied {
        app.field_copied(text);
    }
}

/// Atajos de órdenes. Se retiran del fotograma para que no los vea nadie más.
fn shortcuts(app: &mut App, ui: &Ui, free: bool) {
    let writing = ui.ctx().egui_wants_keyboard_input();
    let typing = app.editing_text();
    let mut run: Vec<&'static Command> = Vec::new();
    // Portapapeles dentro de un campo de texto de la ventana. egui no lo
    // tiene: en ChemUSON el portapapeles es propio, así que estas tres
    // pulsaciones se convierten aquí en lo que egui entiende.
    let mut field: Vec<Key> = Vec::new();
    ui.input_mut(|i| {
        i.events.retain(|event| {
            let Event::Key { key, pressed: true, modifiers, .. } = event else { return true };
            let clipboard = modifiers.command && !modifiers.alt && !modifiers.shift;
            if writing && clipboard && matches!(key, Key::V | Key::C | Key::X) {
                field.push(*key);
                return false;
            }
            let plain = !modifiers.command && !modifiers.alt;
            // Suprimir, flechas y letras sueltas las decide el lienzo.
            if plain && !key.name().starts_with('F') {
                return true;
            }
            let Some(command) = app.command_for(*key, *modifiers) else { return true };
            if !free || (writing && !matches!(command.id, "app.search" | "app.quit" | "file.save")) {
                return true;
            }
            // En un texto, Ctrl+Mayús+= es superíndice y Ctrl+= subíndice.
            if typing && matches!(key, Key::Equals | Key::Plus | Key::Comma | Key::Period) {
                return true;
            }
            run.push(command);
            false
        });
    });
    for key in field {
        match key {
            Key::V => app.paste_into_field(),
            Key::C => app.field_event(Event::Copy),
            _ => app.field_event(Event::Cut),
        }
    }
    if typing && free && !writing {
        inspector::text_shortcuts(app, ui);
    }
    for command in run {
        app.run(command);
    }
}

fn menus(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    ui.horizontal_centered(|ui| {
        ui.spacing_mut().item_spacing.x = 2.0;
        if let Some(logo) = icons::logo(ui.ctx(), 24.0) {
            ui.image((logo.id(), Vec2::splat(24.0)));
        }
        ui.add_space(6.0);
        ui.spacing_mut().button_padding = Vec2::new(9.0, 5.0);
        // Con poco ancho, un solo botón reúne los menús.
        let bar = ui.style_mut();
        bar.visuals.widgets.inactive.weak_bg_fill = egui::Color32::TRANSPARENT;
        for state in [
            &mut bar.visuals.widgets.inactive,
            &mut bar.visuals.widgets.hovered,
            &mut bar.visuals.widgets.open,
        ] {
            state.bg_stroke = Stroke::NONE;
        }
        if ui.available_width() < 640.0 {
            ui.menu_button("Menú", |ui| {
                for (name, entries) in MENUS {
                    ui.menu_button(*name, |ui| menu(app, ui, entries));
                }
            });
        } else {
            menu_bar(app, ui);
        }
        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            ui.spacing_mut().item_spacing.x = 4.0;
            let inspector = app.prefs.inspector;
            let button =
                IconButton { keys: "F4", selected: inspector, ..IconButton::new("panel", "Panel lateral") };
            if button.show(ui, &p).clicked() {
                app.prefs.inspector = !inspector;
            }
            let (icon, name) = match app.prefs.appearance {
                Appearance::System => ("monitor", "Colores del sistema"),
                Appearance::Light => ("sun", "Colores claros"),
                Appearance::Dark => ("moon", "Colores oscuros"),
            };
            if (IconButton { help: "Pulsa para cambiar.", ..IconButton::new(icon, name) })
                .show(ui, &p)
                .clicked()
            {
                app.prefs.appearance = match app.prefs.appearance {
                    Appearance::System => Appearance::Light,
                    Appearance::Light => Appearance::Dark,
                    Appearance::Dark => Appearance::System,
                };
            }
            ui.add_space(4.0);
            let width = (ui.available_width() - 20.0).min(250.0);
            if width > 120.0 {
                let (rect, response) = ui.allocate_exact_size(Vec2::new(width, 28.0), Sense::click());
                response
                    .widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, "Buscar una orden"));
                let line = if response.hovered() || response.has_focus() { p.line_strong } else { p.line };
                ui.painter().rect(rect, 6, p.panel, Stroke::new(1.0, line), egui::StrokeKind::Inside);
                let icon =
                    Rect::from_center_size(rect.left_center() + Vec2::new(15.0, 0.0), Vec2::splat(15.0));
                icons::paint(ui, "search", icon, p.faint);
                let font = egui::FontId::proportional(12.5);
                ui.painter().text(
                    rect.left_center() + Vec2::new(28.0, 0.0),
                    Align2::LEFT_CENTER,
                    "Buscar una orden",
                    font.clone(),
                    p.faint,
                );
                ui.painter().text(
                    rect.right_center() - Vec2::new(9.0, 0.0),
                    Align2::RIGHT_CENTER,
                    "Ctrl+P",
                    font,
                    p.faint,
                );
                if response.clicked() {
                    app.open_search();
                }
            }
        });
    });
}

/// Con un menú abierto, pasar por encima de otro título lo abre.
fn menu_bar(app: &mut App, ui: &mut Ui) {
    let any = egui::Popup::is_any_open(ui.ctx());
    for (name, entries) in MENUS {
        let response = ui.menu_button(*name, |ui| menu(app, ui, entries)).response;
        let id = egui::Popup::default_response_id(&response);
        if any && response.hovered() && !egui::Popup::is_id_open(ui.ctx(), id) {
            egui::Popup::open_id(ui.ctx(), id);
        }
    }
}

pub fn menu(app: &mut App, ui: &mut Ui, entries: &[Entry]) {
    ui.set_min_width(238.0);
    for entry in entries {
        match entry {
            Entry::Line => _ = ui.separator(),
            Entry::Sub(name, entries) => _ = ui.menu_button(*name, |ui| menu(app, ui, entries)),
            Entry::Run(id) => menu_item(app, ui, find(id)),
            Entry::Recent => {
                let recent = app.prefs.recent.clone();
                ui.add_enabled_ui(!recent.is_empty(), |ui| {
                    ui.menu_button("Abrir reciente", |ui| {
                        ui.set_min_width(260.0);
                        for path in recent {
                            if ui.button(file_name(&path)).on_hover_text(path.display().to_string()).clicked()
                            {
                                app.open_path(&path);
                                ui.close();
                            }
                        }
                        ui.separator();
                        if ui.button("Vaciar la lista").clicked() {
                            app.prefs.recent.clear();
                        }
                    });
                });
            }
        }
    }
}

pub fn menu_item(app: &mut App, ui: &mut Ui, command: &'static Command) {
    let keys = app.first_keys(command);
    let checked = command.checked.is_some_and(|c| c(app));
    let text = if checked { format!("✓  {}", command.name) } else { command.name.to_owned() };
    let button = egui::Button::new(text).shortcut_text(keys);
    if ui.add_enabled(app.can(command.need), button).clicked() {
        app.run(command);
        ui.close();
    }
}

fn actions(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    ui.horizontal_centered(|ui| {
        ui.spacing_mut().item_spacing.x = 2.0;
        for id in ["file.new", "file.open", "file.save"] {
            command_button(app, ui, id);
        }
        separator(ui, &p);
        for id in ["edit.undo", "edit.redo"] {
            command_button(app, ui, id);
        }
        separator(ui, &p);
        for id in ["edit.cut", "edit.copy", "edit.paste"] {
            command_button(app, ui, id);
        }
        separator(ui, &p);
        ui.add_space(4.0);
        toolbox::options(app, ui);
    });
}

fn tabs(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let (mut activate, mut close) = (None, None);
    ui.spacing_mut().item_spacing.x = 2.0;
    egui::ScrollArea::horizontal()
        .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysHidden)
        .show(ui, |ui| {
            ui.horizontal_centered(|ui| {
                for (i, tab) in app.tabs.iter().enumerate() {
                    let current = i == app.active;
                    let font = if current { semibold(12.5) } else { egui::FontId::proportional(12.5) };
                    let mut job = egui::text::LayoutJob::simple_singleline(
                        tab.name.clone(),
                        font,
                        if current { p.text } else { p.soft },
                    );
                    job.wrap = egui::text::TextWrapping::truncate_at_width(180.0);
                    let galley = ui.painter().layout_job(job);
                    let size = Vec2::new(galley.size().x + 50.0, 33.0);
                    let (rect, response) = ui.allocate_exact_size(size, Sense::click());
                    response.widget_info(|| {
                        egui::WidgetInfo::selected(egui::Role::RadioButton, true, current, &tab.name)
                    });
                    if current {
                        ui.painter().rect_filled(rect, CornerRadius { nw: 6, ne: 6, sw: 0, se: 0 }, p.bar);
                        let line = Rect::from_min_size(rect.min, Vec2::new(rect.width(), 2.0));
                        ui.painter().rect_filled(line, 1, p.accent);
                        ui.scroll_to_rect(rect, None);
                    } else if response.hovered() || response.has_focus() {
                        ui.painter().rect_filled(rect.shrink2(Vec2::new(0.0, 3.0)), 6, p.hover);
                    }
                    let place = rect.left_center() + Vec2::new(14.0, -galley.size().y / 2.0);
                    ui.painter().galley(place, galley, p.text);
                    let cross =
                        Rect::from_center_size(rect.right_center() - Vec2::new(17.0, 0.0), Vec2::splat(20.0));
                    let button = ui.interact(cross, response.id.with("cerrar"), Sense::click());
                    let name = format!("Cerrar {}", tab.name);
                    button.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, &name));
                    if tab.is_modified() && !button.hovered() {
                        ui.painter().circle_filled(cross.center(), 3.5, p.accent);
                    } else if current || response.hovered() || button.hovered() {
                        if button.hovered() {
                            ui.painter().rect_filled(cross, 4, p.press);
                        }
                        icons::paint(
                            ui,
                            "x",
                            Rect::from_center_size(cross.center(), Vec2::splat(13.0)),
                            p.soft,
                        );
                    }
                    let full = tab
                        .path
                        .as_ref()
                        .map_or_else(|| "Sin guardar todavía".to_owned(), |p| p.display().to_string());
                    let response = tip(response, &p, &tab.name, &full, "");
                    if button.clicked() || response.middle_clicked() {
                        close = Some(i);
                    } else if response.clicked() {
                        activate = Some(i);
                    }
                }
                let button = IconButton { keys: "Ctrl+N", ..IconButton::new("plus", "Documento nuevo") };
                if button.show(ui, &p).clicked() {
                    app.new_tab();
                }
            });
        });
    if let Some(i) = activate {
        app.activate(i);
    }
    if let Some(i) = close {
        app.ask_close(i);
    }
}

fn status(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
        ui.set_min_height(30.0);
        ui.style_mut().override_font_id = Some(egui::FontId::proportional(12.0));
        let Some(tab) = app.tabs.get_mut(app.active) else { return };
        let all = tab.editor.issues();
        let issues = all.iter().filter(|issue| issue.problem.is_severe()).count();
        let unsure = all.len() - issues;
        let review = tab.editor.document.stereo().needs_attention();
        let selection = &tab.editor.selection;
        let text = if selection.is_empty() {
            let graph = tab.editor.document.graph();
            match graph.atoms().len() {
                0 => "Hoja vacía".to_owned(),
                n => format!(
                    "{n} {} · {} {}",
                    plural(n, "átomo"),
                    graph.bonds().len(),
                    plural(graph.bonds().len(), "enlace")
                ),
            }
        } else {
            let parts = [
                (selection.atoms.len(), "átomo"),
                (selection.bonds.len(), "enlace"),
                (selection.annotations.len(), "objeto"),
            ];
            let parts: Vec<String> = parts
                .iter()
                .filter(|(n, _)| *n > 0)
                .map(|(n, name)| format!("{n} {}", plural(*n, name)))
                .collect();
            format!("Selección: {}", parts.join(", "))
        };
        ui.label(egui::RichText::new(text).color(p.soft));
        if issues > 0 {
            ui.add_space(8.0);
            let label = format!("{issues} {}", plural(issues, "aviso"));
            let button = egui::Button::new(egui::RichText::new(label).color(p.danger)).frame(false);
            if ui.add(button).on_hover_text("Ver los avisos de valencia").clicked() {
                app.show_panel(Panel::Issues);
            }
        }
        // Lo que sólo está sin declarar se dice en voz baja: no es un error.
        if unsure > 0 {
            ui.add_space(8.0);
            let label = format!("{unsure} sin declarar");
            let button = egui::Button::new(egui::RichText::new(label).color(p.soft)).frame(false);
            if ui.add(button).on_hover_text("Ver los átomos cuyo estado no está declarado").clicked() {
                app.show_panel(Panel::Issues);
            }
        }
        if review {
            ui.add_space(8.0);
            let button =
                egui::Button::new(egui::RichText::new("R/S por decidir").color(p.danger)).frame(false);
            if ui.add(button).on_hover_text("Ver la estereoquímica pendiente").clicked() {
                app.show_panel(Panel::Issues);
            }
        }
        if let Some(job) = app.jobs.running.iter().find(|job| job.is_visible()) {
            ui.add_space(8.0);
            ui.label(egui::RichText::new(format!("{}…", job.name)).color(p.soft));
            if ui.link("Cancelar").clicked() {
                job.cancel.cancel();
            }
        }
        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            command_button(app, ui, "view.fit");
            command_button(app, ui, "view.zoom_in");
            let scale = app.tab().map_or(1.0, |t| t.editor.view.scale);
            let button = egui::Button::new(format!("{:.0} %", scale * 100.0)).min_size(Vec2::new(58.0, 24.0));
            egui::containers::menu::MenuButton::from_button(button).ui(ui, |ui| {
                for percent in [25, 50, 75, 100, 150, 200, 400, 800] {
                    if ui.button(format!("{percent} %")).clicked() {
                        app.editor(|e| e.zoom(f64::from(percent) / 100.0 / e.view.scale));
                        ui.close();
                    }
                }
                ui.separator();
                menu_item(app, ui, find("view.fit"));
                menu_item(app, ui, find("view.fit_content"));
            });
            command_button(app, ui, "view.zoom_out");
            if let Some(tab) = app.tab() {
                let q = tab.editor.pointer();
                let mm = |v: f64| v * 25.4 / 96.0;
                ui.add_space(10.0);
                ui.label(egui::RichText::new(format!("{:.1} × {:.1} mm", mm(q.x), mm(q.y))).color(p.faint));
            }
        });
    });
}

pub fn plural(n: usize, name: &str) -> String {
    if n == 1 {
        name.to_owned()
    } else {
        format!("{name}s")
    }
}

/// Primeros pasos sobre una hoja vacía. No tapa el ratón.
fn welcome(app: &mut App, ui: &mut Ui) {
    let Some(tab) = app.tab() else { return };
    let empty = tab.editor.document.is_empty()
        && !tab.editor.is_busy()
        && *tab.editor.tool() == chemuson_editor::Tool::Select;
    let Some(rect) = tab.canvas.rect.filter(|_| empty) else { return };
    let ink = crate::theme::LIGHT;
    let painter = ui.painter_at(rect);
    let mut y = rect.center().y - 60.0;
    let x = rect.center().x;
    painter.text(egui::pos2(x, y), Align2::CENTER_CENTER, "Hoja en blanco", semibold(18.0), ink.soft);
    y += 34.0;
    for (keys, text) in [
        ("B", "dibujar enlaces"),
        ("R", "colocar anillos"),
        ("T", "escribir texto"),
        ("Ctrl+O", "abrir un documento"),
        ("Ctrl+P", "buscar cualquier orden"),
    ] {
        painter.text(egui::pos2(x - 16.0, y), Align2::RIGHT_CENTER, keys, semibold(13.0), ink.accent);
        painter.text(
            egui::pos2(x - 4.0, y),
            Align2::LEFT_CENTER,
            text,
            egui::FontId::proportional(13.0),
            ink.faint,
        );
        y += 22.0;
    }
}

fn search(app: &mut App, ctx: &egui::Context) {
    let Some(mut state) = app.search.take() else { return };
    let p = app.palette;
    let mut chosen = None;
    let (up, down, enter) = ctx.input_mut(|i| {
        let none = egui::Modifiers::NONE;
        (
            i.consume_key(none, Key::ArrowUp),
            i.consume_key(none, Key::ArrowDown),
            i.consume_key(none, Key::Enter),
        )
    });
    let id = egui::Id::unique("buscador");
    let area = egui::Modal::default_area(id).anchor(Align2::CENTER_TOP, Vec2::new(0.0, 84.0));
    let frame = Frame::popup(&ctx.global_style()).inner_margin(10);
    let modal = egui::Modal::new(id)
        .area(area)
        .frame(frame)
        .backdrop_color(egui::Color32::from_black_alpha(60))
        .show(ctx, |ui| {
            ui.set_width(480.0);
            let field = egui::TextEdit::singleline(&mut state.text)
                .hint_text("Buscar una orden")
                .desired_width(f32::INFINITY);
            let response = ui.add(field.margin(Margin::symmetric(8, 7)));
            response.request_focus();
            if response.changed() {
                state.index = 0;
            }
            let found = matches(&state.text);
            if down {
                state.index = (state.index + 1).min(found.len().saturating_sub(1));
            }
            if up {
                state.index = state.index.saturating_sub(1);
            }
            ui.add_space(4.0);
            egui::ScrollArea::vertical().max_height(360.0).show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 1.0;
                for (i, command) in found.iter().enumerate() {
                    let enabled = app.can(command.need);
                    let (rect, response) =
                        ui.allocate_exact_size(Vec2::new(ui.available_width(), 32.0), Sense::click());
                    response.widget_info(|| {
                        egui::WidgetInfo::selected(
                            egui::Role::Button,
                            enabled,
                            i == state.index,
                            command.name,
                        )
                    });
                    widgets::surface(ui, rect, &response, i == state.index, enabled, &p);
                    let color = widgets::tint(&response, i == state.index, enabled, &p);
                    if !command.icon.is_empty() {
                        let place = Rect::from_center_size(
                            rect.left_center() + Vec2::new(18.0, 0.0),
                            Vec2::splat(17.0),
                        );
                        icons::paint(ui, command.icon, place, color);
                    }
                    let font = egui::FontId::proportional(13.0);
                    ui.painter().text(
                        rect.left_center() + Vec2::new(36.0, 0.0),
                        Align2::LEFT_CENTER,
                        command.name,
                        font.clone(),
                        color,
                    );
                    ui.painter().text(
                        rect.right_center() - Vec2::new(10.0, 0.0),
                        Align2::RIGHT_CENTER,
                        app.first_keys(command),
                        font,
                        p.faint,
                    );
                    if i == state.index && (up || down) {
                        ui.scroll_to_rect(rect, None);
                    }
                    if enabled && (response.clicked() || (enter && i == state.index)) {
                        chosen = Some(*command);
                    }
                }
                if found.is_empty() {
                    ui.label(egui::RichText::new("Ninguna orden coincide.").color(p.faint));
                }
            });
        });
    match chosen {
        Some(command) => app.run(command),
        None if modal.should_close() => {}
        None => app.search = Some(state),
    }
}

fn fold(text: &str) -> String {
    text.to_lowercase()
        .chars()
        .map(|c| match c {
            'á' => 'a',
            'é' => 'e',
            'í' => 'i',
            'ó' => 'o',
            'ú' | 'ü' => 'u',
            other => other,
        })
        .collect()
}

/// Órdenes que contienen todas las palabras, primero las que las llevan en el nombre.
pub fn matches(text: &str) -> Vec<&'static Command> {
    let words: Vec<String> = fold(text).split_whitespace().map(str::to_owned).collect();
    let mut found: Vec<(usize, &'static Command)> = COMMANDS
        .iter()
        .filter_map(|c| {
            let (name, help) = (fold(c.name), fold(c.help));
            if !words.iter().all(|w| name.contains(w) || help.contains(w)) {
                return None;
            }
            let first = words.first().map_or(0, |w| match name.find(w.as_str()) {
                Some(0) => 0,
                Some(_) => 1,
                None => 2,
            });
            Some((first, c))
        })
        .collect();
    found.sort_by_key(|(score, _)| *score);
    found.into_iter().map(|(_, c)| c).collect()
}

fn toast(app: &mut App, ctx: &egui::Context) {
    let Some(toast) = &app.toast else { return };
    let left = toast.until.saturating_duration_since(std::time::Instant::now());
    if left.is_zero() {
        app.toast = None;
        return;
    }
    ctx.request_repaint_after(left);
    let p = app.palette;
    let (text, error) = (toast.text.clone(), toast.error);
    let mut dismiss = false;
    egui::Area::new(egui::Id::unique("aviso"))
        .anchor(Align2::CENTER_BOTTOM, Vec2::new(0.0, -44.0))
        .order(egui::Order::Tooltip)
        .show(ctx, |ui| {
            let line = if error { p.danger } else { p.line_strong };
            Frame::popup(ui.style())
                .stroke(Stroke::new(1.0, line))
                .inner_margin(Margin::symmetric(14, 8))
                .show(ui, |ui| {
                    ui.set_max_width(520.0);
                    ui.horizontal(|ui| {
                        if error {
                            let (rect, _) = ui.allocate_exact_size(Vec2::splat(18.0), Sense::hover());
                            icons::paint(ui, "warning", rect, p.danger);
                        }
                        ui.label(egui::RichText::new(text).color(p.text));
                        if error && ui.button("Cerrar").clicked() {
                            dismiss = true;
                        }
                    });
                });
        });
    if dismiss {
        app.toast = None;
    }
}
