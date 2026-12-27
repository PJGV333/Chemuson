//! Diagramas de energía: filas de cajas, niveles atómicos, orbitales
//! moleculares y diagramas compuestos con calles y conectores.

use chemuson_document::{EnergyDiagram, Point, Rect, RichText, TextStyle};
use kurbo::Affine;
use serde_json::Value;

use crate::font::{Font, PX_PER_PT};
use crate::scene::{polygon, polyline, Color, Prim};
use crate::text;

pub struct Preset {
    pub kind: &'static str,
    pub name: &'static str,
    pub label: &'static str,
    pub right: bool,
    pub slots: usize,
}

const fn preset(
    kind: &'static str,
    name: &'static str,
    label: &'static str,
    right: bool,
    slots: usize,
) -> Preset {
    Preset { kind, name, label, right, slots }
}

pub const PRESETS: [Preset; 10] = [
    preset("sublevel_s", "Subnivel s", "s", false, 1),
    preset("custom_level", "Nivel personalizable", "", false, 1),
    preset("sublevel_p", "Subnivel p", "p", false, 3),
    preset("sublevel_d", "Subnivel d", "d", false, 5),
    preset("sublevel_f", "Subnivel f", "f", false, 7),
    preset("hybrid_sp", "Híbrido sp", "sp", true, 2),
    preset("hybrid_sp2", "Híbrido sp²", "sp2", true, 3),
    preset("hybrid_sp3", "Híbrido sp³", "sp3", true, 4),
    preset("levels_aufbau", "Niveles de energía", "", false, 56),
    preset("mo_2s_2p", "Orbital molecular 2s/2p", "", false, 16),
];

pub fn preset_of(kind: &str) -> &'static Preset {
    PRESETS.iter().find(|p| p.kind == kind).unwrap_or(&PRESETS[0])
}

pub fn default_size(kind: &str, bond_length: f64) -> (f64, f64) {
    let unit = (bond_length * 0.72).max(26.0);
    match kind {
        "levels_aufbau" => (unit * 12.5, unit * 15.5),
        "mo_2s_2p" => (unit * 12.5, unit * 9.5),
        _ => {
            let preset = preset_of(kind);
            let label = if preset.label.is_empty() { 0.0 } else { unit * 1.25 };
            (unit * preset.slots as f64 - unit * 0.16 + label, unit * 1.34)
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spin {
    Up,
    Down,
}

/// Flechas de una caja según el texto o el número guardado.
pub fn spins(occupancy: &str) -> &'static [Spin] {
    use Spin::{Down, Up};
    match occupancy.trim().to_lowercase().as_str() {
        "u" | "up" | "arriba" | "↑" | "1" => &[Up],
        "d" | "down" | "abajo" | "↓" => &[Down],
        "2" | "pair" | "paired" | "par" | "ud" | "du" | "↑↓" | "↓↑" => &[Up, Down],
        "uu" | "upup" | "arribaarriba" | "↑↑" => &[Up, Up],
        "dd" | "downdown" | "abajoabajo" | "↓↓" => &[Down, Down],
        _ => &[],
    }
}

/// Ocupación que resulta de añadir una flecha a una caja.
pub fn add_spin(current: &str, spin: Spin) -> &'static str {
    match (spins(current), spin) {
        ([], Spin::Up) => "up",
        ([], Spin::Down) => "down",
        ([Spin::Up], Spin::Up) | ([Spin::Up, _], Spin::Up) => "upup",
        ([Spin::Down], Spin::Down) | ([Spin::Up, Spin::Down], Spin::Down) => "downdown",
        ([Spin::Down, Spin::Down], Spin::Down) => "downdown",
        _ => "pair",
    }
}

struct Look {
    stroke: Color,
    fill: Option<Color>,
    label: Color,
    up: Color,
    down: Color,
    connector: Color,
    boxes: bool,
    bases: bool,
    own_fill: bool,
}

impl Look {
    fn read(kind: &str, style: &Value) -> Look {
        let molecular = kind == "mo_2s_2p";
        let color = |key: &str, default: Color| Color::or(style.get(key).and_then(Value::as_str), default);
        let flag = |key: &str, default: bool| style.get(key).and_then(Value::as_bool).unwrap_or(default);
        Look {
            stroke: color("stroke_color", Color::rgb(0x22, 0x22, 0x22)),
            fill: flag("fill_visible", !molecular).then(|| color("fill_color", Color::WHITE)),
            label: color("label_color", Color::rgb(0x30, 0x50, 0xf8)),
            up: color("arrow_up_color", Color::rgb(0x11, 0x11, 0x11)),
            down: color("arrow_down_color", Color::rgb(0xd9, 0x4a, 0x4a)),
            connector: color(
                "connector_color",
                if molecular { Color::rgb(0x7a, 0x7a, 0x7a) } else { Color::rgb(0xc7, 0x5a, 0x2c) },
            ),
            boxes: flag("box_stroke_visible", !molecular),
            bases: flag("box_base_visible", false),
            own_fill: style.get("fill_color").is_some_and(|v| v.as_str().is_some_and(|s| !s.is_empty())),
        }
    }
}

/// Grupo de cajas degeneradas con su rótulo.
struct Group {
    slots: Vec<Rect>,
    label: String,
    label_box: Rect,
    fill: Option<Color>,
}

impl Group {
    fn bounds(&self) -> Rect {
        self.slots.iter().copied().reduce(Rect::union).unwrap_or_default()
    }
}

struct Plan {
    groups: Vec<Group>,
    font: Font,
    /// Enlaces entre grupos, como líneas quebradas.
    connectors: Vec<Vec<Point>>,
}

fn row_of_slots(center: Point, count: usize, width: f64, height: f64, gap: f64) -> Vec<Rect> {
    let total = count as f64 * width + (count as f64 - 1.0) * gap;
    (0..count)
        .map(|i| {
            let x = center.x - total / 2.0 + i as f64 * (width + gap);
            Rect::new(x, center.y - height / 2.0, width, height)
        })
        .collect()
}

pub fn slot_count(item: &EnergyDiagram) -> usize {
    match item.kind.as_str() {
        "levels_aufbau" | "mo_2s_2p" => preset_of(&item.kind).slots,
        _ if item.slot_count > 0 => item.slot_count.min(20) as usize,
        _ => preset_of(&item.kind).slots,
    }
}

fn arial(size: f64, bold: bool) -> Font {
    Font { size, ..Font::resolve("Arial", 10.0, bold, false) }
}

fn plan(item: &EnergyDiagram) -> Plan {
    match item.kind.as_str() {
        "levels_aufbau" => levels_plan(item.rect.w, item.rect.h),
        "mo_2s_2p" => molecular_plan(item.rect.w, item.rect.h),
        _ => row_plan(item),
    }
}

/// Texto con índices tipográficos para los rótulos habituales (`sp3`).
fn label_content(raw: &str, font: Font, color: Color) -> RichText {
    let base = TextStyle {
        family: "Arial".into(),
        size_pt: font.size / PX_PER_PT,
        bold: font.bold,
        color: color.hex(),
        ..TextStyle::default()
    };
    if raw.contains('<') && raw.contains('>') {
        let mut rich = RichText::from_html(raw, base.clone());
        rich.restyle(|style| {
            style.size_pt = base.size_pt;
            style.family.clone_from(&base.family);
        });
        return rich;
    }
    let plain = RichText::plain(raw, base);
    match raw {
        "sp2" | "sp3" => plain.from_markup(&format!("sp^{{{}}}", &raw[2..])),
        _ => plain,
    }
}

fn row_plan(item: &EnergyDiagram) -> Plan {
    let (w, h) = (item.rect.w, item.rect.h);
    let count = slot_count(item);
    let font = arial((h * 0.38).round().max(9.0), true);
    let preset = preset_of(&item.kind);
    let label = item.label.as_deref().unwrap_or(preset.label).trim().to_owned();
    let right = item.label_side.as_deref().map_or(preset.right, |side| side == "right");
    let label_width = if label.is_empty() {
        0.0
    } else {
        text::layout(&label_content(&label, font, Color::BLACK), -1.0).width - 2.0 * text::MARGIN + 6.0
    };
    let margin = (w * 0.05).max(4.0);
    let gap = (h * 0.10).clamp(2.0, 4.0);
    let reserved = if label.is_empty() { 0.0 } else { label_width + (h * 0.18).max(4.0) };
    let from = margin + if right { 0.0 } else { reserved };
    let to = w - margin - if right { reserved } else { 0.0 };
    let height = (h - (h * 0.18).max(4.0) * 2.0).max(8.0);
    let available = (to - from - gap * (count as f64 - 1.0)).max(8.0);
    let width = (available / count as f64).min((h * 0.82).max(10.0)).max(6.0);
    let total = width * count as f64 + gap * (count as f64 - 1.0);
    let start = from + ((to - from - total) / 2.0).max(0.0);
    let slots = row_of_slots(Point::new(start + total / 2.0, h / 2.0), count, width, height, gap);
    let x = if right { w - margin - label_width } else { margin };
    let label_box = Rect::new(x, 0.0, label_width, h);
    Plan { groups: vec![Group { slots, label, label_box, fill: None }], font, connectors: Vec::new() }
}

const LEVELS: [(&str, usize, char); 18] = [
    ("1s", 1, 's'),
    ("2s", 1, 's'),
    ("2p", 3, 'p'),
    ("3s", 1, 's'),
    ("3p", 3, 'p'),
    ("4s", 1, 's'),
    ("3d", 5, 'd'),
    ("4p", 3, 'p'),
    ("5s", 1, 's'),
    ("4d", 5, 'd'),
    ("5p", 3, 'p'),
    ("6s", 1, 's'),
    ("4f", 7, 'f'),
    ("5d", 5, 'd'),
    ("6p", 3, 'p'),
    ("7s", 1, 's'),
    ("5f", 7, 'f'),
    ("6d", 5, 'd'),
];

fn levels_plan(w: f64, h: f64) -> Plan {
    let height = (h * 0.032).max(10.0);
    let gap = (w * 0.006).max(1.5);
    let width = (w * 0.16 / 7.0).max(6.0);
    let font = arial((h * 0.022).round().max(8.0), false);
    let usable = (h * 0.86).max(1.0);
    let groups: Vec<Group> = LEVELS
        .iter()
        .enumerate()
        .map(|(index, (label, count, family))| {
            let (column, fill) = match family {
                's' => (0.22, Color::rgb(0xc9, 0xef, 0xf8)),
                'p' => (0.43, Color::rgb(0xe7, 0xf6, 0xae)),
                'd' => (0.66, Color::rgb(0xf6, 0xe4, 0xa8)),
                _ => (0.86, Color::rgb(0xf4, 0xd5, 0xea)),
            };
            let y = h * 0.92 - usable * index as f64 / (LEVELS.len() - 1) as f64;
            let slots = row_of_slots(Point::new(w * column, y), *count, width, height, gap);
            // El rótulo va a la izquierda: debajo chocaría con el nivel siguiente.
            let advance = font.advance(label) + 6.0;
            let label_box = Rect::new(slots[0].x - advance - 1.0, y - height / 2.0, advance, height);
            Group { slots, label: (*label).to_owned(), label_box, fill: Some(fill) }
        })
        .collect();
    let pad = (w * 0.01).max(3.0);
    let connectors = groups
        .windows(2)
        .map(|pair| {
            let (a, b) = (pair[0].bounds(), pair[1].bounds());
            let (right, left) = (a.right() + pad, pair[0].label_box.x - pad * 0.5);
            // Siempre se sale por el lado que mira al nivel siguiente.
            let (from, to, middle) = if (a.center().x - b.center().x).abs() < 1.0 {
                (right, b.right() + pad, right + pad * 2.0)
            } else if a.center().x < b.center().x {
                let to = pair[1].label_box.x - pad * 0.5;
                (right, to, (right + to) / 2.0)
            } else {
                (left, b.right() + pad, (left + b.right() + pad) / 2.0)
            };
            let (from, to) = (Point::new(from, a.center().y), Point::new(to, b.center().y));
            vec![from, Point::new(middle, from.y), Point::new(middle, to.y), to]
        })
        .collect();
    Plan { groups, font, connectors }
}

fn molecular_plan(w: f64, h: f64) -> Plan {
    let font = arial((h * 0.055).round().max(8.0), false);
    let height = (h * 0.075).max(12.0);
    let gap = (w * 0.01).max(2.0);
    let group = |x: f64, y: f64, count: usize, width: f64, label: &str, side: f64| {
        let slots = row_of_slots(Point::new(x, h * y), count, width, height, gap);
        let bounds = slots.iter().copied().reduce(Rect::union).unwrap_or_default();
        let advance = font.advance(label) + 6.0;
        let line = font.line_height();
        let x = if side < 0.0 { bounds.x - advance - 4.0 } else { bounds.right() + 4.0 };
        let label_box = Rect::new(x, bounds.center().y - line / 2.0, advance, line);
        Group { slots, label: label.to_owned(), label_box, fill: None }
    };
    let side = (w * 0.038).max(12.0);
    let center = (w * 0.048).max(14.0);
    let mut groups = Vec::new();
    // El orden fija a qué caja corresponde cada ocupación guardada.
    for (label, count, y) in [("2p", 3, 0.26), ("2s", 1, 0.72)] {
        groups.push(group(w * 0.17, y, count, side, label, -1.0));
        groups.push(group(w * 0.83, y, count, side, label, 1.0));
    }
    for (label, count, y) in [
        ("σ*2p", 1, 0.10),
        ("π*2p", 2, 0.24),
        ("π2p", 2, 0.56),
        ("σ2p", 1, 0.70),
        ("σ*2s", 1, 0.50),
        ("σ2s", 1, 0.84),
    ] {
        // Los niveles próximos en altura se separan en horizontal.
        let shift = if label == "σ*2s" { 0.11 } else { 0.0 };
        groups.push(group(w * (0.5 + shift), y, count, center, label, 1.0));
    }
    let mut connectors = Vec::new();
    for (atomic, targets) in [(0, &[4usize, 5, 6, 7][..]), (1, &[4, 5, 6, 7]), (2, &[8, 9]), (3, &[8, 9])] {
        let source = groups[atomic].bounds();
        for target in targets {
            let bounds = groups[*target].bounds();
            let left = atomic % 2 == 0;
            let from =
                Point::new(if left { source.right() + 3.0 } else { source.x - 3.0 }, source.center().y);
            let to = if left { bounds.x - 3.0 } else { groups[*target].label_box.right() + 1.0 };
            connectors.push(vec![from, Point::new(to, bounds.center().y)]);
        }
    }
    Plan { groups, font, connectors }
}

/// Cajas en el orden de las ocupaciones, con origen en la esquina del diagrama.
pub fn slots(item: &EnergyDiagram) -> Vec<Rect> {
    plan(item).groups.into_iter().flat_map(|group| group.slots).collect()
}

fn spin_arrow(slot: Rect, x: f64, spin: Spin, color: Color) -> Prim {
    let (from, to, s) = match spin {
        Spin::Up => (slot.bottom() - slot.h * 0.14, slot.y + slot.h * 0.18, 1.0),
        Spin::Down => (slot.y + slot.h * 0.14, slot.bottom() - slot.h * 0.18, -1.0),
    };
    let (dx, dy) = ((slot.w * 0.12).max(2.0), (slot.h * 0.15).max(2.0) * s);
    let mut path = polyline(&[Point::new(x, from), Point::new(x, to)]);
    path.extend(polyline(&[Point::new(x - dx, to + dy), Point::new(x, to), Point::new(x + dx, to + dy)]));
    Prim::stroke(path, (slot.h * 0.065).max(1.1), color)
}

fn centered(prims: &mut Vec<Prim>, content: &RichText, rect: Rect) {
    let layout = text::layout(content, -1.0);
    let place =
        Affine::translate((rect.x + (rect.w - layout.width) / 2.0, rect.y + (rect.h - layout.height) / 2.0));
    prims.extend(layout.prims.into_iter().map(|mut prim| {
        prim.transform(place);
        prim
    }));
}

/// Dibuja un diagrama con el origen en la esquina de su rectángulo.
pub fn draw_energy(item: &EnergyDiagram) -> Vec<Prim> {
    let (w, h) = (item.rect.w, item.rect.h);
    let look = Look::read(&item.kind, &item.style);
    let plan = plan(item);
    let mut prims = Vec::new();
    let molecular = item.kind == "mo_2s_2p";
    let pen = match item.kind.as_str() {
        "levels_aufbau" | "mo_2s_2p" => (w * 0.0028).max(0.8),
        _ => (h * 0.05).max(1.0),
    };
    if item.kind == "levels_aufbau" {
        let (x, top) = (w * 0.05, h * 0.05);
        prims.push(Prim::line(Point::new(x, h * 0.96), Point::new(x, top), pen * 1.3, look.stroke));
        let head = [Point::new(x - 3.0, top + 6.0), Point::new(x, top), Point::new(x + 3.0, top + 6.0)];
        prims.push(Prim::stroke(polyline(&head), pen * 1.3, look.stroke));
        let title = label_content("E", arial(plan.font.size * 1.25, true), look.label);
        centered(&mut prims, &title, Rect::new(x - 10.0, top - 15.0, 20.0, 12.0));
    }
    if molecular {
        let font = arial((h * 0.05).round().max(8.0), true);
        for (x, title) in [(0.17, "Atómicos"), (0.5, "Moleculares"), (0.83, "Atómicos")] {
            let rect = Rect::new(w * x - 50.0, 0.0, 100.0, font.line_height());
            centered(&mut prims, &label_content(title, font, look.label), rect);
        }
    }
    for points in &plan.connectors {
        let width = (w * 0.0028).max(1.0);
        prims.push(if molecular {
            Prim::dashed(polyline(points), width, look.connector, &[3.0, 3.5])
        } else {
            Prim::stroke(polyline(points), width, look.connector)
        });
    }
    let mut index = 0;
    for group in &plan.groups {
        let fill = match (look.fill, group.fill) {
            (Some(_), Some(family)) if !look.own_fill => Some(family),
            (fill, _) => fill,
        };
        for slot in &group.slots {
            let shape = polygon(&slot.corners());
            if let Some(fill) = fill {
                prims.push(Prim::fill(shape.clone(), fill));
            }
            if look.boxes {
                prims.push(Prim::stroke(shape, pen, look.stroke));
            } else if look.bases {
                let inset = (slot.w * 0.08).max(1.5);
                let y = slot.bottom() - (pen * 0.55).max(1.0);
                let ends = (Point::new(slot.x + inset, y), Point::new(slot.right() - inset, y));
                prims.push(Prim::line(ends.0, ends.1, pen, look.stroke));
            } else if molecular {
                let y = slot.center().y;
                let ends = (Point::new(slot.x, y), Point::new(slot.right(), y));
                prims.push(Prim::line(ends.0, ends.1, pen * 1.6, look.stroke));
            }
            let spins = item.occupancies.get(index).map_or(&[][..], |occupancy| spins(occupancy));
            for (i, spin) in spins.iter().enumerate() {
                let at = if spins.len() == 1 { 0.5 } else { 0.34 + 0.32 * i as f64 };
                let color = if *spin == Spin::Up { look.up } else { look.down };
                prims.push(spin_arrow(*slot, slot.x + slot.w * at, *spin, color));
            }
            index += 1;
        }
        if !group.label.is_empty() {
            centered(&mut prims, &label_content(&group.label, plan.font, look.label), group.label_box);
        }
    }
    prims
}

/// Parte editable de un diagrama compuesto.
#[derive(Clone, Debug, PartialEq)]
pub enum Part {
    Title,
    Lane(String),
    Level(String),
    Summary,
}

enum Item {
    Connector(Point, Point, bool),
    Level(String, EnergyDiagram),
    Text { part: Part, raw: String, size_pt: f64, bold: bool, color: Color, center: f64, top: f64 },
}

const LEVEL_HEIGHT: f64 = 30.0;
const ENERGY_SCALE: f64 = 48.0;

fn string(value: &Value, key: &str) -> String {
    value.get(key).and_then(Value::as_str).unwrap_or_default().to_owned()
}
fn number(value: &Value, key: &str, default: f64) -> f64 {
    value.get(key).and_then(Value::as_f64).filter(|v| v.is_finite()).unwrap_or(default)
}
fn list<'a>(value: &'a Value, key: &str) -> &'a [Value] {
    value.get(key).and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default()
}

fn text_block(raw: &str, size_pt: f64, bold: bool, color: Color) -> text::TextLayout {
    text::layout(&label_content(raw, arial(size_pt * PX_PER_PT, bold), color), -1.0)
}

fn level_width(level: &Value, degeneracy: f64) -> f64 {
    let width = number(level, "width", 96.0);
    if width > 0.0 && (width - 96.0).abs() > 0.01 {
        return width.max(28.0);
    }
    let slot = if string(level, "representation") == "bar" { 16.0 } else { 18.0 };
    let label = string(level, "label").trim().chars().count() as f64;
    let label = if label > 0.0 { (label * 6.2 + 8.0).clamp(18.0, 74.0) } else { 0.0 };
    (degeneracy * slot + (degeneracy - 1.0) * 4.0 + label + 14.0).max(42.0)
}

fn composite(value: &Value) -> Vec<Item> {
    let data = &value["semantic_diagram"];
    let lanes: Vec<(String, String, f64)> = list(data, "lanes")
        .iter()
        .map(|lane| (string(lane, "id"), string(lane, "title"), number(lane, "x", 0.0)))
        .collect();
    let mut levels: Vec<(String, EnergyDiagram)> = Vec::new();
    for level in list(data, "levels") {
        let lane = string(level, "lane_id");
        let Some((_, _, x)) = lanes.iter().find(|(id, _, _)| *id == lane) else { continue };
        let degeneracy = number(level, "degeneracy", 1.0).max(1.0).floor();
        let width = level_width(level, degeneracy);
        let y = -number(level, "energy", 0.0) * ENERGY_SCALE;
        let bar = string(level, "representation") == "bar";
        let occupancies = list(level, "occupancies").iter().map(|v| match v.as_i64() {
            Some(0) => "empty".to_owned(),
            Some(1) => "up".to_owned(),
            Some(_) => "pair".to_owned(),
            None => v.as_str().unwrap_or("empty").to_owned(),
        });
        levels.push((
            string(level, "id"),
            EnergyDiagram {
                rect: Rect::new(x - width / 2.0, y - LEVEL_HEIGHT / 2.0, width, LEVEL_HEIGHT),
                rotation: 0.0,
                kind: "custom_level".into(),
                slot_count: degeneracy as i64,
                label: Some(string(level, "label")),
                label_side: Some(if *x > 80.0 { "right" } else { "left" }.into()),
                occupancies: occupancies.collect(),
                style: if bar {
                    serde_json::json!({"fill_visible": false, "box_stroke_visible": false, "box_base_visible": true})
                } else {
                    Value::Null
                },
                metadata: Value::Null,
            },
        ));
    }
    let mut items = Vec::new();
    for connector in list(data, "connectors") {
        let find = |key| {
            let id = string(connector, key);
            levels.iter().find(|(level, _)| *level == id).map(|(_, item)| item.rect)
        };
        let (Some(a), Some(b)) = (find("source_level_id"), find("target_level_id")) else { continue };
        let (dx, dy) = (b.center().x - a.center().x, b.center().y - a.center().y);
        let ends = if dx.abs() >= dy.abs() {
            let (from, to) = if dx >= 0.0 { (a.right(), b.x) } else { (a.x, b.right()) };
            (Point::new(from, a.center().y), Point::new(to, b.center().y))
        } else {
            let (from, to) = if dy >= 0.0 { (a.bottom(), b.y) } else { (a.y, b.bottom()) };
            (Point::new(a.center().x, from), Point::new(b.center().x, to))
        };
        items.push(Item::Connector(ends.0, ends.1, string(connector, "style") == "solid"));
    }
    let top = levels.iter().map(|(_, item)| item.rect.y).fold(f64::INFINITY, f64::min);
    let bottom = levels.iter().map(|(_, item)| item.rect.bottom()).fold(f64::NEG_INFINITY, f64::max);
    let (top, bottom) = if levels.is_empty() { (0.0, 0.0) } else { (top, bottom) };
    items.extend(levels.into_iter().map(|(id, level)| Item::Level(id, level)));
    let metadata = &data["metadata"];
    let flag = |key: &str| metadata.get(key).and_then(Value::as_bool).unwrap_or(true);
    let xs = || lanes.iter().map(|lane| lane.2);
    let middle = if lanes.is_empty() {
        0.0
    } else {
        (xs().fold(f64::INFINITY, f64::min) + xs().fold(f64::NEG_INFINITY, f64::max)) / 2.0
    };
    let mut title_bottom = top;
    let titled = || lanes.iter().filter(|(_, title, _)| flag("show_lane_titles") && !title.trim().is_empty());
    let height = titled().map(|(_, title, _)| text_block(title.trim(), 8.0, true, Color::BLACK).height);
    if let Some(height) = height.reduce(f64::max) {
        title_bottom = top - height - 18.0;
        for (id, title, x) in titled() {
            items.push(Item::Text {
                part: Part::Lane(id.clone()),
                raw: title.trim().to_owned(),
                size_pt: 8.0,
                bold: true,
                color: Color::rgb(0x4a, 0x4a, 0x4a),
                center: *x,
                top: title_bottom,
            });
        }
    }
    let title = string(data, "title");
    if !title.trim().is_empty() {
        let color = Color::rgb(0x20, 0x20, 0x20);
        let top = title_bottom - text_block(&title, 10.0, true, color).height - 10.0;
        items.push(Item::Text {
            part: Part::Title,
            raw: title,
            size_pt: 10.0,
            bold: true,
            color,
            center: middle,
            top,
        });
    }
    let lines: Vec<&str> = list(metadata, "summary_lines")
        .iter()
        .filter_map(|l| Some(l.as_str()?.trim()))
        .filter(|l| !l.is_empty())
        .collect();
    if !lines.is_empty() && flag("show_summary") {
        items.push(Item::Text {
            part: Part::Summary,
            raw: lines.join("\n"),
            size_pt: 7.5,
            bold: false,
            color: Color::rgb(0x55, 0x55, 0x55),
            center: middle,
            top: bottom + 12.0,
        });
    }
    items
}

fn item_rect(item: &Item) -> Rect {
    match item {
        Item::Connector(a, b, _) => {
            Rect::new(a.x.min(b.x), a.y.min(b.y), (a.x - b.x).abs(), (a.y - b.y).abs()).grown(0.625)
        }
        Item::Level(_, level) => level.rect,
        Item::Text { raw, size_pt, bold, color, center, top, .. } => {
            let layout = text_block(raw, *size_pt, *bold, *color);
            Rect::new(center - layout.width / 2.0, *top, layout.width, layout.height)
        }
    }
}

/// Tamaño natural de un diagrama compuesto recién creado.
pub fn natural_size(value: &Value) -> (f64, f64) {
    let bounds = composite(value).iter().map(item_rect).reduce(Rect::union).unwrap_or_default();
    (bounds.w.max(1.0), bounds.h.max(1.0))
}

/// Elementos con sus posiciones finales y el factor de los textos.
fn placed(value: &Value) -> (Vec<(Item, Rect)>, f64) {
    let items = composite(value);
    let rects: Vec<Rect> = items.iter().map(item_rect).collect();
    let bounds = rects.iter().copied().reduce(Rect::union).unwrap_or_default();
    let sx = number(value, "width", bounds.w).max(1.0) / bounds.w.max(1.0);
    let sy = number(value, "height", bounds.h).max(1.0) / bounds.h.max(1.0);
    let map = |p: Point| Point::new((p.x - bounds.x) * sx, (p.y - bounds.y) * sy);
    let result = items
        .into_iter()
        .zip(rects)
        .map(|(mut item, rect)| {
            let corner = map(Point::new(rect.x, rect.y));
            let rect = Rect::new(corner.x, corner.y, rect.w * sx, rect.h * sy);
            match &mut item {
                Item::Connector(a, b, _) => (*a, *b) = (map(*a), map(*b)),
                Item::Level(_, level) => level.rect = rect,
                Item::Text { .. } => {}
            }
            (item, rect)
        })
        .collect();
    (result, sx.min(sy))
}

/// Partes editables con su rectángulo local.
pub fn parts(value: &Value) -> Vec<(Part, Rect)> {
    placed(value)
        .0
        .into_iter()
        .filter_map(|(item, rect)| match item {
            Item::Level(id, _) => Some((Part::Level(id), rect)),
            Item::Text { part, .. } => Some((part, rect)),
            Item::Connector(..) => None,
        })
        .collect()
}

pub fn draw(value: &Value) -> Vec<Prim> {
    let (items, scale) = placed(value);
    let mut prims = Vec::new();
    for (item, rect) in items {
        match item {
            Item::Connector(a, b, solid) => {
                let (line, color) = (polyline(&[a, b]), Color::rgb(0x7a, 0x7a, 0x7a));
                prims.push(if solid {
                    Prim::stroke(line, 1.25, color)
                } else {
                    Prim::dashed(line, 1.25, color, &[4.0, 4.5])
                });
            }
            Item::Level(_, level) => {
                let place = Affine::translate((rect.x, rect.y));
                prims.extend(draw_energy(&level).into_iter().map(|mut prim| {
                    prim.transform(place);
                    prim
                }));
            }
            Item::Text { raw, size_pt, bold, color, .. } => {
                let font = arial((size_pt * scale).max(1.0) * PX_PER_PT, bold);
                centered(&mut prims, &label_content(&raw, font, color), rect);
            }
        }
    }
    prims
}
