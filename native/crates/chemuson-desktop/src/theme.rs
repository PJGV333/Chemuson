//! Colores, tipografía y medidas de la interfaz.

use std::sync::Arc;

use egui::{
    Color32, Context, CornerRadius, FontData, FontDefinitions, FontFamily, FontId, Margin, Shadow, Stroke,
    TextStyle, Vec2,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Appearance {
    #[default]
    System,
    Light,
    Dark,
}

/// Paleta: azul marino para la estructura y turquesa para lo activo.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Palette {
    pub dark: bool,
    /// Fondo de las barras.
    pub bar: Color32,
    pub panel: Color32,
    pub field: Color32,
    /// Alrededor del papel.
    pub desk: Color32,
    pub line: Color32,
    pub line_strong: Color32,
    pub text: Color32,
    pub soft: Color32,
    pub faint: Color32,
    pub accent: Color32,
    pub accent_strong: Color32,
    pub accent_soft: Color32,
    pub on_accent: Color32,
    pub hover: Color32,
    pub press: Color32,
    pub danger: Color32,
    pub warning: Color32,
    pub ok: Color32,
}

const fn hex(v: u32) -> Color32 {
    Color32::from_rgb((v >> 16) as u8, (v >> 8) as u8, v as u8)
}

pub const LIGHT: Palette = Palette {
    dark: false,
    bar: hex(0xFFFFFF),
    panel: hex(0xF7F9FB),
    field: hex(0xFFFFFF),
    desk: hex(0xE4EAF0),
    line: hex(0xDDE4EB),
    line_strong: hex(0xB9C5D1),
    text: hex(0x12233A),
    soft: hex(0x44566B),
    faint: hex(0x5E6F83),
    accent: hex(0x0A7A8C),
    accent_strong: hex(0x075E6E),
    accent_soft: hex(0xDDF1F3),
    on_accent: hex(0xFFFFFF),
    hover: hex(0xEDF2F6),
    press: hex(0xDFE8EE),
    danger: hex(0xC62A2F),
    warning: hex(0xA85B00),
    ok: hex(0x0B7A53),
};

pub const DARK: Palette = Palette {
    dark: true,
    bar: hex(0x15233A),
    panel: hex(0x182943),
    field: hex(0x101C30),
    desk: hex(0x0C1626),
    line: hex(0x2A3E5C),
    line_strong: hex(0x48607F),
    text: hex(0xEAF1F8),
    soft: hex(0xBCCADA),
    faint: hex(0x93A6BC),
    accent: hex(0x35C6D6),
    accent_strong: hex(0x7FE3EC),
    accent_soft: hex(0x17455A),
    on_accent: hex(0x062630),
    hover: hex(0x213653),
    press: hex(0x2A4365),
    danger: hex(0xFF8A85),
    warning: hex(0xF5BD5B),
    ok: hex(0x5FD3A4),
};

/// Contraste WCAG entre dos colores.
pub fn contrast(a: Color32, b: Color32) -> f64 {
    let light = |c: Color32| {
        let channel = |v: u8| {
            let v = f64::from(v) / 255.0;
            if v <= 0.040_45 {
                v / 12.92
            } else {
                ((v + 0.055) / 1.055).powf(2.4)
            }
        };
        0.2126 * channel(c.r()) + 0.7152 * channel(c.g()) + 0.0722 * channel(c.b())
    };
    let (a, b) = (light(a), light(b));
    (a.max(b) + 0.05) / (a.min(b) + 0.05)
}

pub fn strong() -> FontFamily {
    FontFamily::Name("fuerte".into())
}

pub fn semibold(size: f32) -> FontId {
    FontId::new(size, strong())
}

pub fn install_fonts(ctx: &Context) {
    let mut fonts = FontDefinitions::empty();
    let mut add = |name: &str, data: &'static [u8]| {
        fonts.font_data.insert(name.into(), Arc::new(FontData::from_static(data)));
    };
    add("ui", include_bytes!("../assets/fonts/ui-400.ttf"));
    add("ui-fuerte", include_bytes!("../assets/fonts/ui-600.ttf"));
    add("sans", chemuson_render::font::SANS);
    add("mono", chemuson_render::font::MONO);
    fonts.families.insert(FontFamily::Proportional, vec!["ui".into(), "sans".into()]);
    fonts.families.insert(strong(), vec!["ui-fuerte".into(), "sans".into()]);
    fonts.families.insert(FontFamily::Monospace, vec!["mono".into(), "sans".into()]);
    ctx.set_fonts(fonts);
}

pub fn apply(ctx: &Context, p: &Palette) {
    let visuals = if p.dark { egui::Visuals::dark() } else { egui::Visuals::light() };
    let mut style = egui::Style { visuals, ..Default::default() };
    style.text_styles = [
        (TextStyle::Small, FontId::proportional(11.5)),
        (TextStyle::Body, FontId::proportional(13.0)),
        (TextStyle::Button, FontId::proportional(13.0)),
        (TextStyle::Heading, semibold(16.0)),
        (TextStyle::Monospace, FontId::monospace(12.5)),
    ]
    .into();
    let s = &mut style.spacing;
    s.item_spacing = Vec2::new(8.0, 6.0);
    s.button_padding = Vec2::new(10.0, 5.0);
    s.interact_size = Vec2::new(28.0, 28.0);
    s.menu_margin = Margin::same(6);
    s.window_margin = Margin::same(18);
    s.tooltip_width = 320.0;
    s.scroll.floating = true;
    s.icon_width = 17.0;
    s.icon_width_inner = 9.0;
    s.combo_width = 80.0;
    let round = CornerRadius::same(6);
    let v = &mut style.visuals;
    v.override_text_color = None;
    v.weak_text_color = Some(p.faint);
    v.hyperlink_color = p.accent_strong;
    v.panel_fill = p.bar;
    v.window_fill = p.bar;
    v.window_stroke = Stroke::new(1.0, if p.dark { p.line_strong } else { p.line });
    v.window_corner_radius = CornerRadius::same(10);
    v.menu_corner_radius = CornerRadius::same(8);
    v.faint_bg_color = p.hover;
    v.extreme_bg_color = p.field;
    v.text_edit_bg_color = Some(p.field);
    v.error_fg_color = p.danger;
    v.warn_fg_color = p.warning;
    let shade = Color32::from_black_alpha(if p.dark { 110 } else { 38 });
    v.window_shadow = Shadow { offset: [0, 8], blur: 28, spread: 0, color: shade };
    v.popup_shadow = Shadow { offset: [0, 4], blur: 14, spread: 0, color: shade };
    v.selection.bg_fill = p.accent_soft;
    v.selection.stroke = Stroke::new(1.0, p.accent_strong);
    v.slider_trailing_fill = true;
    v.disabled_alpha = 0.42;
    v.interact_cursor = None;
    let w = &mut v.widgets;
    let look = |state: &mut egui::style::WidgetVisuals, fill: Color32, line: Color32, text: Color32| {
        state.bg_fill = fill;
        state.weak_bg_fill = fill;
        state.bg_stroke = Stroke::new(1.0, line);
        state.fg_stroke = Stroke::new(1.0, text);
        state.corner_radius = round;
        state.expansion = 0.0;
    };
    look(&mut w.noninteractive, p.bar, p.line, p.text);
    look(&mut w.inactive, p.field, p.line, p.text);
    look(&mut w.hovered, p.hover, p.line_strong, p.text);
    look(&mut w.active, p.press, p.accent, p.text);
    look(&mut w.open, p.hover, p.line_strong, p.text);
    w.active.fg_stroke = Stroke::new(1.5, p.accent_strong);
    ctx.set_theme(if p.dark { egui::Theme::Dark } else { egui::Theme::Light });
    ctx.all_styles_mut(|target| *target = style.clone());
}
