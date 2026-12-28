//! Controles propios de la interfaz.

use egui::{
    Align2, Color32, CornerRadius, Rect, Response, Role, Sense, Stroke, StrokeKind, Ui, Vec2, WidgetInfo,
};

use crate::icons;
use crate::theme::{semibold, Palette};

/// Ayuda emergente: nombre, función y atajo.
pub fn tip(response: Response, p: &Palette, name: &str, help: &str, keys: &str) -> Response {
    response.on_hover_ui(|ui| {
        ui.set_max_width(300.0);
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new(name).font(semibold(13.0)).color(p.text));
            if !keys.is_empty() {
                key_cap(ui, p, keys);
            }
        });
        if !help.is_empty() {
            ui.label(egui::RichText::new(help).size(12.0).color(p.soft));
        }
    })
}

pub fn key_cap(ui: &mut Ui, p: &Palette, keys: &str) {
    egui::Frame::new()
        .fill(p.hover)
        .stroke(Stroke::new(1.0, p.line))
        .corner_radius(4)
        .inner_margin(egui::Margin::symmetric(5, 1))
        .show(ui, |ui| ui.label(egui::RichText::new(keys).size(11.0).color(p.soft)));
}

pub struct IconButton<'a> {
    pub icon: &'a str,
    pub name: &'a str,
    pub help: &'a str,
    pub keys: &'a str,
    pub selected: bool,
    pub enabled: bool,
    pub size: Vec2,
    /// Marca de que hay variantes.
    pub more: bool,
}

impl<'a> IconButton<'a> {
    pub fn new(icon: &'a str, name: &'a str) -> Self {
        IconButton {
            icon,
            name,
            help: "",
            keys: "",
            selected: false,
            enabled: true,
            size: Vec2::splat(30.0),
            more: false,
        }
    }

    pub fn show(self, ui: &mut Ui, p: &Palette) -> Response {
        let sense = if self.enabled { Sense::click() } else { Sense::hover() };
        let (rect, response) = ui.allocate_exact_size(self.size, sense);
        response.widget_info(|| WidgetInfo::selected(Role::Button, self.enabled, self.selected, self.name));
        if ui.is_rect_visible(rect) {
            surface(ui, rect, &response, self.selected, self.enabled, p);
            let color = tint(&response, self.selected, self.enabled, p);
            let side = 19.0f32.min(rect.height() - 8.0);
            icons::paint(ui, self.icon, Rect::from_center_size(rect.center(), Vec2::splat(side)), color);
            if self.more {
                let c = rect.right_bottom() - Vec2::splat(4.0);
                let points = vec![c, c - Vec2::new(4.5, 0.0), c - Vec2::new(0.0, 4.5)];
                ui.painter().add(egui::Shape::convex_polygon(
                    points,
                    color.gamma_multiply(0.7),
                    Stroke::NONE,
                ));
            }
        }
        tip(response, p, self.name, self.help, self.keys)
    }
}

pub fn tint(response: &Response, selected: bool, enabled: bool, p: &Palette) -> Color32 {
    match () {
        () if !enabled => p.faint.gamma_multiply(0.5),
        () if selected => p.accent_strong,
        () if response.hovered() => p.text,
        () => p.soft,
    }
}

/// Fondo de un botón según su estado.
pub fn surface(ui: &Ui, rect: Rect, response: &Response, selected: bool, enabled: bool, p: &Palette) {
    let fill = match () {
        () if !enabled => Color32::TRANSPARENT,
        () if response.is_pointer_button_down_on() => p.press,
        () if selected => p.accent_soft,
        () if response.hovered() => p.hover,
        () => Color32::TRANSPARENT,
    };
    let rect = rect.shrink(1.0);
    ui.painter().rect_filled(rect, CornerRadius::same(6), fill);
    if response.has_focus() {
        ui.painter().rect_stroke(rect, 6, Stroke::new(2.0, p.accent), StrokeKind::Inside);
    }
}

/// Botón principal de un diálogo.
pub fn primary(ui: &mut Ui, p: &Palette, text: &str) -> Response {
    let label = egui::RichText::new(text).color(p.on_accent).font(semibold(13.0));
    ui.add(egui::Button::new(label).fill(p.accent).stroke(Stroke::NONE).min_size(Vec2::new(88.0, 30.0)))
}

pub fn secondary(ui: &mut Ui, text: &str) -> Response {
    ui.add(egui::Button::new(text).min_size(Vec2::new(80.0, 30.0)))
}

/// Título de un apartado del panel lateral.
pub fn section(ui: &mut Ui, p: &Palette, title: &str) {
    ui.add_space(10.0);
    ui.label(egui::RichText::new(title).font(semibold(12.0)).color(p.faint));
    ui.add_space(2.0);
}

/// Fila «etiqueta — control» con los controles alineados.
pub fn row<R>(ui: &mut Ui, p: &Palette, label: &str, add: impl FnOnce(&mut Ui) -> R) -> R {
    ui.horizontal(|ui| {
        let width = (ui.available_width() * 0.42).clamp(84.0, 128.0);
        let font = egui::FontId::proportional(12.5);
        let text = egui::text::LayoutJob::simple(label.to_owned(), font, p.soft, width);
        let galley = ui.painter().layout_job(text);
        // Una etiqueta larga ocupa varias líneas —«Masa monoisotópica (Da)»—
        // y con la altura fija se montaba encima de la fila siguiente.
        let tall = galley.size().y.max(28.0);
        let (rect, response) = ui.allocate_exact_size(Vec2::new(width, tall), Sense::hover());
        response.widget_info(|| WidgetInfo::labeled(Role::Label, true, label));
        let at = Align2::LEFT_CENTER.align_size_within_rect(galley.size(), rect).min;
        ui.painter().galley(at, galley, p.soft);
        add(ui)
    })
    .inner
}

/// Alternativas en una sola pieza; devuelve la elegida al pulsar.
pub fn segmented<T: Copy + PartialEq>(
    ui: &mut Ui,
    p: &Palette,
    options: &[(T, &str, &str)],
    current: Option<T>,
) -> Option<T> {
    let mut chosen = None;
    let width = (ui.available_width() / options.len() as f32).min(96.0);
    let spacing = std::mem::take(&mut ui.spacing_mut().item_spacing.x);
    let start = ui.cursor().min;
    let total = Rect::from_min_size(start, Vec2::new(width * options.len() as f32, 28.0));
    ui.painter().rect(total, 6, p.field, Stroke::new(1.0, p.line), StrokeKind::Inside);
    ui.horizontal(|ui| {
        for (value, text, help) in options {
            let selected = current == Some(*value);
            let (rect, response) = ui.allocate_exact_size(Vec2::new(width, 28.0), Sense::click());
            response.widget_info(|| WidgetInfo::selected(Role::RadioButton, true, selected, *help));
            surface(ui, rect, &response, selected, true, p);
            let color = tint(&response, selected, true, p);
            if icons::exists(text) {
                icons::paint(ui, text, Rect::from_center_size(rect.center(), Vec2::splat(17.0)), color);
            } else {
                let font = if selected { semibold(12.5) } else { egui::FontId::proportional(12.5) };
                ui.painter().text(rect.center(), Align2::CENTER_CENTER, text, font, color);
            }
            if tip(response, p, help, "", "").clicked() {
                chosen = Some(*value);
            }
        }
    });
    ui.spacing_mut().item_spacing.x = spacing;
    chosen
}

pub fn separator(ui: &mut Ui, p: &Palette) {
    let (rect, _) = ui.allocate_exact_size(Vec2::new(9.0, 22.0), Sense::hover());
    ui.painter().vline(rect.center().x.round() + 0.5, rect.y_range(), Stroke::new(1.0, p.line));
}

/// Muestras de color; `None` es el color automático.
pub fn swatches(ui: &mut Ui, p: &Palette, current: Option<&str>) -> Option<Option<String>> {
    const COLORS: [(&str, &str); 9] = [
        ("#000000", "Negro"),
        ("#5b6472", "Gris"),
        ("#c62828", "Rojo"),
        ("#d2691e", "Naranja"),
        ("#b8860b", "Ocre"),
        ("#2e7d32", "Verde"),
        ("#00838f", "Turquesa"),
        ("#1565c0", "Azul"),
        ("#6a1b9a", "Morado"),
    ];
    let mut chosen = None;
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = Vec2::splat(3.0);
        let automatic = std::iter::once((None, "Automático"));
        for (color, name) in automatic.chain(COLORS.iter().map(|(c, n)| (Some(*c), *n))) {
            let selected = current.map(str::to_lowercase).as_deref() == color;
            let (rect, response) = ui.allocate_exact_size(Vec2::splat(22.0), Sense::click());
            response.widget_info(|| WidgetInfo::selected(Role::ColorWell, true, selected, name));
            let dot = rect.shrink(4.0);
            match color.and_then(|c| Color32::from_hex(c).ok()) {
                Some(color) => {
                    _ = ui.painter().rect(dot, 4, color, Stroke::new(1.0, p.line_strong), StrokeKind::Inside)
                }
                None => {
                    ui.painter().rect(dot, 4, p.field, Stroke::new(1.0, p.line_strong), StrokeKind::Inside);
                    let slash = [dot.left_bottom(), dot.right_top()];
                    ui.painter().line_segment(slash, Stroke::new(1.5, p.danger));
                }
            }
            if selected || response.hovered() || response.has_focus() {
                let line = Stroke::new(if selected { 2.0 } else { 1.0 }, p.accent);
                ui.painter().rect_stroke(rect.shrink(1.0), 6, line, StrokeKind::Inside);
            }
            if tip(response, p, name, "", "").clicked() {
                chosen = Some(color.map(str::to_owned));
            }
        }
    });
    chosen
}
