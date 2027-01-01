//! Lienzo: pasa ratón y teclado al editor y pinta la hoja y las marcas.

use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::Arc;

use chemuson_document::{Document, Point, Rect as Area};
use chemuson_editor::editor::Handle;
use chemuson_editor::{Button, Editor, Key, Mark, Modifiers, Tint, Tool};
use chemuson_render::raster::{self, View};
use chemuson_render::scene::Bitmap;
use chemuson_render::{ObjectRef, Scene};
use egui::{
    pos2, vec2, Color32, CursorIcon, Event, FontId, PointerButton, Pos2, Rect, Sense, Shape, Stroke,
    StrokeKind, Ui,
};
use resvg::tiny_skia as sk;

use crate::guide::Shown;
use crate::prefs::Wheel;
use crate::raster::{picture_shape, threads_for, Picture};
use crate::theme::Palette;

#[derive(Clone, Copy, PartialEq)]
struct Key2 {
    uid: u64,
    content: u64,
    view: View,
    size: (usize, usize),
    scale: f32,
    dark: bool,
    marks: u64,
    guide: u64,
}

#[derive(Default)]
pub struct Canvas {
    cached: Option<(Key2, Arc<Picture>)>,
    revision: u64,
    /// El botón se pulsó dentro del lienzo y aún no se ha soltado.
    pressed: Option<PointerButton>,
    last_click: Option<(f64, Pos2, u32)>,
    pub rect: Option<Rect>,
    /// El ratón está sobre la hoja: lo que el editor cree señalado, lo está.
    pub pointed: bool,
    /// Lo que tarda en dibujarse la hoja, en milisegundos.
    pub draw_ms: f64,
    /// Lo que ocupa el dibujo, recordado mientras no cambie el contenido.
    extent: Option<(u64, u64, Area)>,
}

pub struct Outcome {
    /// Texto que el editor no ha usado: puede ser un atajo de herramienta.
    pub typed: String,
    /// Dónde se ha pulsado mientras se numera a mano.
    pub picked: Vec<Point>,
}

fn keys(m: egui::Modifiers) -> Modifiers {
    Modifiers { shift: m.shift, ctrl: m.command || m.ctrl, alt: m.alt }
}

fn editor_key(key: egui::Key) -> Option<Key> {
    use egui::Key as K;
    Some(match key {
        K::ArrowLeft => Key::Left,
        K::ArrowRight => Key::Right,
        K::ArrowUp => Key::Up,
        K::ArrowDown => Key::Down,
        K::Home => Key::Home,
        K::End => Key::End,
        K::Delete => Key::Delete,
        K::Backspace => Key::Backspace,
        K::Enter => Key::Enter,
        K::Escape => Key::Escape,
        K::Space => Key::Space,
        K::Num0 => Key::Digit(0),
        K::Num1 => Key::Digit(1),
        K::Num2 => Key::Digit(2),
        K::Num3 => Key::Digit(3),
        K::Num4 => Key::Digit(4),
        K::Num5 => Key::Digit(5),
        K::Num6 => Key::Digit(6),
        K::Num7 => Key::Digit(7),
        K::Num8 => Key::Digit(8),
        K::Num9 => Key::Digit(9),
        _ => return None,
    })
}

impl Canvas {
    pub fn is_dragging(&self) -> bool {
        self.pressed.is_some()
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        editor: &mut Editor,
        p: &Palette,
        wheel: Wheel,
        keyboard: bool,
        guide: &Shown,
    ) -> Outcome {
        let (rect, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Canvas, true, "Hoja de dibujo"));
        self.rect = Some(rect);
        editor.resize(f64::from(rect.width()), f64::from(rect.height()));
        let bars = self.scrollbars(ui, editor, rect);
        let over = response.contains_pointer() && !bars.busy;
        self.pointed = over;
        let mut picked = guide.picking.then(Vec::new);
        let typed = self.input(ui, editor, rect, over, (wheel, keyboard), &mut picked);
        self.paint(ui, editor, rect, p, guide);
        bars.paint(ui, rect, p);
        if over || self.pressed.is_some() {
            ui.ctx().set_cursor_icon(cursor(editor, self.pressed.is_some()));
        }
        Outcome { typed, picked: picked.unwrap_or_default() }
    }

    /// Barras de desplazamiento del lienzo, una por eje y sólo cuando hay
    /// algo fuera de la vista. Arrastrarlas mueve el papel bajo la ventana,
    /// que es lo mismo que hace el botón central, pero diciendo además
    /// cuánto dibujo queda a cada lado.
    fn scrollbars(&mut self, ui: &mut Ui, editor: &mut Editor, rect: Rect) -> Bars {
        let mut bars = Bars::default();
        if rect.width() < BAR * 6.0 || rect.height() < BAR * 6.0 {
            return bars;
        }
        let content = match (self.extent, editor.document.uid(), editor.document.revisions()) {
            (Some((uid, seen, area)), now, r) if (uid, seen) == (now, r.content) => area,
            (_, uid, r) => {
                let area = content_area(&editor.document);
                self.extent = area.map(|area| (uid, r.content, area));
                match area {
                    Some(area) => area,
                    None => return bars,
                }
            }
        };
        let (scale, origin) = (editor.view.scale, editor.view.origin);
        let seen =
            Area::new(origin.x, origin.y, f64::from(rect.width()) / scale, f64::from(rect.height()) / scale);
        // El recorrido es lo que ocupa el dibujo, con un margen, y lo que se
        // esté viendo: si el papel cabe entero en la ventana no hay barras, y
        // si el usuario se ha ido lejos con el botón central, la barra dice
        // dónde está.
        const MARGIN: f64 = 40.0;
        let room = Area::new(
            content.x - MARGIN,
            content.y - MARGIN,
            content.w + MARGIN * 2.0,
            content.h + MARGIN * 2.0,
        )
        .union(seen);
        for vertical in [false, true] {
            let (low, span, visible) =
                if vertical { (room.y, room.h, seen.h) } else { (room.x, room.w, seen.w) };
            let slack = span - visible;
            if slack <= 1.0 / scale {
                continue;
            }
            let long = if vertical { rect.height() } else { rect.width() } - BAR;
            let track = if vertical {
                Rect::from_min_size(pos2(rect.max.x - BAR, rect.min.y), vec2(BAR, long))
            } else {
                Rect::from_min_size(pos2(rect.min.x, rect.max.y - BAR), vec2(long, BAR))
            };
            let at = if vertical { origin.y } else { origin.x };
            let part = (visible / span).clamp(0.08, 1.0) as f32;
            let thick = if vertical { track.height() } else { track.width() };
            let length = (thick * part).max(BAR * 2.0).min(thick);
            let travel = thick - length;
            let place = (((at - low) / slack).clamp(0.0, 1.0) as f32) * travel;
            let thumb = if vertical {
                Rect::from_min_size(track.min + vec2(2.0, place), vec2(BAR - 4.0, length))
            } else {
                Rect::from_min_size(track.min + vec2(place, 2.0), vec2(length, BAR - 4.0))
            };
            let id = ui.scope_id().with(("barra del lienzo", vertical));
            let answer = ui.interact(track, id, Sense::click_and_drag());
            let pointer = ui.input(|i| i.pointer.interact_pos());
            let mut moved = 0.0_f32;
            if answer.drag_started() {
                // Pulsar en el carril lleva el cursor allí de una vez.
                if let Some(at) = pointer.filter(|at| !thumb.contains(*at)) {
                    let want = if vertical { at.y - track.min.y } else { at.x - track.min.x };
                    moved = want - length / 2.0 - place;
                }
            }
            moved += if vertical { answer.drag_delta().y } else { answer.drag_delta().x };
            if moved != 0.0 && travel > 0.0 {
                let step = f64::from(moved / travel) * slack;
                let value = (at + step).clamp(low, low + slack);
                if vertical {
                    editor.view.origin.y = value;
                } else {
                    editor.view.origin.x = value;
                }
            }
            bars.busy |= answer.dragged() || answer.hovered();
            bars.bars.push((track, thumb, answer.dragged() || answer.hovered()));
        }
        bars
    }

    fn input(
        &mut self,
        ui: &Ui,
        editor: &mut Editor,
        rect: Rect,
        over: bool,
        (wheel, keyboard): (Wheel, bool),
        picked: &mut Option<Vec<Point>>,
    ) -> String {
        let mut typed = String::new();
        let (events, now, held) = ui.input(|i| (i.events.clone(), i.time, i.modifiers));
        let at = |p: Pos2| Point::new(f64::from(p.x - rect.min.x), f64::from(p.y - rect.min.y));
        let mut skip_text = false;
        // En orden, sin juntar movimientos: el trazo pasa por donde pasó el ratón.
        for event in events {
            match event {
                Event::PointerMoved(p) if over || self.pressed.is_some() => editor.motion(at(p), keys(held)),
                Event::PointerButton { pos, button, pressed: true, modifiers } if over => {
                    if self.pressed.is_some() {
                        continue;
                    }
                    if let (Some(picked), PointerButton::Primary) = (picked.as_mut(), button) {
                        picked.push(editor.view.to_scene(at(pos)));
                        continue;
                    }
                    let clicks = match self.last_click {
                        Some((time, place, n)) if now - time < 0.4 && place.distance(pos) < 5.0 => n % 3 + 1,
                        _ => 1,
                    };
                    self.last_click = Some((now, pos, clicks));
                    self.pressed = Some(button);
                    ui.memory_mut(|m| {
                        if let Some(id) = m.focused() {
                            m.surrender_focus(id);
                        }
                    });
                    editor.motion(at(pos), keys(modifiers));
                    editor.press(editor_button(button), at(pos), keys(modifiers), clicks);
                }
                Event::PointerButton { pos, button, pressed: false, modifiers }
                    if self.pressed == Some(button) =>
                {
                    self.pressed = None;
                    editor.motion(at(pos), keys(modifiers));
                    editor.release(editor_button(button), at(pos), keys(modifiers));
                }
                Event::MouseWheel { unit, delta, modifiers, .. } if over => {
                    let step = match unit {
                        egui::MouseWheelUnit::Point => 1.0,
                        egui::MouseWheelUnit::Line => 48.0,
                        egui::MouseWheelUnit::Page => rect.height(),
                    };
                    let place = ui.input(|i| i.pointer.hover_pos()).unwrap_or(rect.center());
                    let mut keys = keys(modifiers);
                    // En un panel táctil siempre se desplaza con dos dedos.
                    if wheel == Wheel::Zoom && unit != egui::MouseWheelUnit::Point && !keys.alt && !keys.shift
                    {
                        keys.ctrl = !keys.ctrl;
                    }
                    editor.wheel(at(place), f64::from(delta.x * step), f64::from(delta.y * step), keys);
                }
                Event::Zoom(factor) if over => {
                    let place = ui.input(|i| i.pointer.hover_pos()).unwrap_or(rect.center());
                    let scale = editor.view.scale * f64::from(factor);
                    editor.zoom_at(at(place), scale);
                }
                Event::Key { key, pressed: true, modifiers, physical_key, .. } if keyboard => {
                    // Con Mayúsculas la tecla «3» da otro signo: vale la física.
                    let digit = physical_key.and_then(editor_key).filter(|k| matches!(k, Key::Digit(_)));
                    if let Some(key) = editor_key(key).or(digit.filter(|_| modifiers.shift)) {
                        if matches!(key, Key::Digit(_)) && editor.is_editing_text() {
                            continue;
                        }
                        skip_text =
                            editor.key(key, keys(modifiers)) && matches!(key, Key::Digit(_) | Key::Space);
                        if editor.is_editing_text() && key == Key::Space {
                            skip_text = false;
                        }
                    }
                }
                Event::Key { key, pressed: false, .. } => {
                    if let Some(key) = editor_key(key) {
                        editor.key_released(key);
                    }
                }
                Event::Text(text) | Event::Ime(egui::ImeEvent::Commit(text)) if keyboard => {
                    if !std::mem::take(&mut skip_text) && !editor.type_text(&text) {
                        typed.push_str(&text);
                    }
                }
                Event::WindowFocused(false) => editor.key_released(Key::Space),
                _ => {}
            }
        }
        typed
    }

    fn paint(&mut self, ui: &mut Ui, editor: &mut Editor, rect: Rect, p: &Palette, guide: &Shown) {
        let scale = ui.ctx().pixels_per_point();
        let snap = |v: f32| (v * scale).round() as i32;
        let size = (snap(rect.max.x) - snap(rect.min.x), snap(rect.max.y) - snap(rect.min.y));
        if size.0 <= 0 || size.1 <= 0 {
            return;
        }
        // Los resaltados van debajo de la tinta y no se suman entre sí.
        let marks = guide.marks.iter().cloned().chain(editor.overlay());
        let (under, over): (Vec<Mark>, Vec<Mark>) =
            marks.partition(|m| matches!(m, Mark::Band { .. } | Mark::Disc { .. }));
        let mut hash = DefaultHasher::new();
        for mark in &under {
            let (values, tint) = match mark {
                Mark::Band { from, to, width, tint } => ([from.x, from.y, to.x, to.y, *width], tint),
                Mark::Disc { center, radius, tint } => ([center.x, center.y, *radius, 0.0, 0.0], tint),
                _ => continue,
            };
            values.map(f64::to_bits).hash(&mut hash);
            (*tint as u8).hash(&mut hash);
        }
        let key = Key2 {
            marks: hash.finish(),
            guide: guide.stamp,
            uid: editor.document.uid(),
            content: editor.document.revisions().content,
            view: editor.view,
            size: (size.0 as usize, size.1 as usize),
            scale,
            dark: p.dark,
        };
        let picture = match &self.cached {
            Some((old, picture)) if *old == key => picture.clone(),
            _ => {
                let started = std::time::Instant::now();
                self.revision += 1;
                let mut scene = editor.scene();
                if guide.instead {
                    // Los del documento se apartan mientras tanto: dos números por átomo no se leen.
                    let whole = Arc::make_mut(&mut scene);
                    whole.nodes.retain(|node| !matches!(node.object, ObjectRef::Number(_)));
                    whole.nodes.extend(guide.nodes.iter().cloned());
                    whole.sort();
                }
                let view = View { origin: key.view.origin, scale: key.view.scale * f64::from(scale) };
                let picture = Arc::new(sheet(
                    &editor.document,
                    &scene,
                    &under,
                    view,
                    key.size,
                    p,
                    scale,
                    self.revision,
                ));
                self.draw_ms = started.elapsed().as_secs_f64() * 1000.0;
                self.cached = Some((key, picture.clone()));
                picture
            }
        };
        ui.painter().add(picture_shape(rect, picture));
        let painter = ui.painter_at(rect);
        let mut caret = rect;
        for mark in over {
            if let Mark::Outline { points, tint: Tint::Caret, .. } = &mark {
                let at = |q: Point| rect.min + vec2(q.x as f32, q.y as f32);
                caret = Rect::from_two_pos(at(points[0]), at(points[1]));
            }
            for shape in shapes(&mark, rect.min, p, ui) {
                painter.add(shape);
            }
        }
        if editor.document.settings().show_rulers {
            rulers(ui, editor, rect, p);
        }
        if editor.is_editing_text() {
            ui.ctx().output_mut(|o| {
                o.ime = Some(egui::output::IMEOutput {
                    purpose: egui::IMEPurpose::Normal,
                    rect,
                    cursor_rect: caret,
                    should_interrupt_composition: false,
                });
            });
        }
    }
}

fn editor_button(button: PointerButton) -> Button {
    match button {
        PointerButton::Secondary => Button::Right,
        PointerButton::Middle => Button::Middle,
        _ => Button::Left,
    }
}

fn cursor(editor: &mut Editor, pressed: bool) -> CursorIcon {
    if editor.is_panning() {
        return if pressed { CursorIcon::Grabbing } else { CursorIcon::Grab };
    }
    let at = editor.view.to_screen(editor.pointer());
    let handle = editor.handles().into_iter().find(|(_, p)| p.distance(at) <= 9.0);
    if let (Some((handle, _)), false) = (handle, pressed) {
        return match handle {
            Handle::Rotate => CursorIcon::Alias,
            Handle::Corner(0 | 2) => CursorIcon::ResizeNwSe,
            Handle::Corner(_) => CursorIcon::ResizeNeSw,
            Handle::TextWidth => CursorIcon::ResizeHorizontal,
            _ => CursorIcon::Crosshair,
        };
    }
    match editor.tool() {
        Tool::Select | Tool::Lasso => match editor.hovered() {
            Some(object) if editor.is_selected(object) => CursorIcon::Move,
            Some(_) => CursorIcon::PointingHand,
            None if *editor.tool() == Tool::Lasso => CursorIcon::Crosshair,
            None => CursorIcon::Default,
        },
        Tool::Text => CursorIcon::Text,
        Tool::Tilt => CursorIcon::AllScroll,
        _ => CursorIcon::Crosshair,
    }
}

/// Zona blanca: la página y lo que se haya dibujado fuera de ella.
pub fn paper(document: &Document, scene: &Scene) -> (Area, Area) {
    let s = document.settings();
    let page = Area::new(0.0, 0.0, s.paper_width, s.paper_height);
    let all = scene.bounds().map_or(page, |b| page.union(b.grown(20.0)));
    (page, all)
}

#[allow(clippy::too_many_arguments)]
fn sheet(
    document: &Document,
    scene: &Scene,
    marks: &[Mark],
    view: View,
    size: (usize, usize),
    p: &Palette,
    scale: f32,
    revision: u64,
) -> Picture {
    let (width, height) = size;
    let mut pixels = vec![0u32; width * height];
    let step = height.div_ceil(threads_for((width * height) as i64));
    std::thread::scope(|scope| {
        for (i, rows) in pixels.chunks_mut(step * width).enumerate() {
            scope.spawn(move || {
                let origin = Point::new(view.origin.x, view.origin.y + (i * step) as f64 / view.scale);
                let lift = (i * step) as f32;
                band(document, scene, (marks, scale, lift), View { origin, ..view }, width, rows, p);
            });
        }
    });
    Picture { width, height, pixels, revision }
}

#[allow(clippy::too_many_arguments)]
fn band(
    document: &Document,
    scene: &Scene,
    marks: (&[Mark], f32, f32),
    view: View,
    width: usize,
    rows: &mut [u32],
    p: &Palette,
) {
    let height = rows.len() / width;
    let Some(mut pixmap) = sk::Pixmap::new(width as u32, height as u32) else { return };
    let color = |c: Color32| sk::Color::from_rgba8(c.r(), c.g(), c.b(), c.a());
    pixmap.fill(color(p.desk));
    let area = |r: Area, grow: f64| {
        let (a, b) =
            (view.to_screen(Point::new(r.x, r.y)), view.to_screen(Point::new(r.right(), r.bottom())));
        sk::Rect::from_ltrb(
            (a.x.round() - grow) as f32,
            (a.y.round() - grow) as f32,
            (b.x.round() + grow) as f32,
            (b.y.round() + grow) as f32,
        )
    };
    let mut fill = |rect: Option<sk::Rect>, color: sk::Color| {
        if let Some(rect) = rect {
            let paint =
                sk::Paint { shader: sk::Shader::SolidColor(color), anti_alias: false, ..Default::default() };
            pixmap.fill_rect(rect, &paint, sk::Transform::identity(), None);
        }
    };
    let (page, all) = paper(document, scene);
    for grow in [3.0, 2.0, 1.0] {
        fill(area(all, grow), color(Color32::from_black_alpha(if p.dark { 50 } else { 14 })));
    }
    fill(area(all, 0.0), sk::Color::WHITE);
    if document.settings().show_grid {
        let unit = document.settings().bond_length;
        let line = color(Color32::from_rgb(0xE4, 0xEB, 0xF1));
        if unit * view.scale >= 7.0 {
            for i in (all.x / unit).ceil() as i64..=(all.right() / unit).floor() as i64 {
                let x = view.to_screen(Point::new(i as f64 * unit, 0.0)).x.round() as f32;
                let (top, bottom) = (
                    view.to_screen(Point::new(0.0, all.y)).y,
                    view.to_screen(Point::new(0.0, all.bottom())).y,
                );
                fill(sk::Rect::from_ltrb(x, top as f32, x + 1.0, bottom as f32), line);
            }
            for i in (all.y / unit).ceil() as i64..=(all.bottom() / unit).floor() as i64 {
                let y = view.to_screen(Point::new(0.0, i as f64 * unit)).y.round() as f32;
                let (left, right) = (
                    view.to_screen(Point::new(all.x, 0.0)).x,
                    view.to_screen(Point::new(all.right(), 0.0)).x,
                );
                fill(sk::Rect::from_ltrb(left as f32, y, right as f32, y + 1.0), line);
            }
        }
    }
    if all != page {
        // Límite de la página cuando el dibujo se sale.
        if let Some(rect) = area(page, 0.0) {
            let line = color(Color32::from_rgb(0xB9, 0xC5, 0xD1));
            fill(sk::Rect::from_ltrb(rect.left(), rect.top(), rect.right(), rect.top() + 1.0), line);
            fill(sk::Rect::from_ltrb(rect.left(), rect.bottom() - 1.0, rect.right(), rect.bottom()), line);
            fill(sk::Rect::from_ltrb(rect.left(), rect.top(), rect.left() + 1.0, rect.bottom()), line);
            fill(sk::Rect::from_ltrb(rect.right() - 1.0, rect.top(), rect.right(), rect.bottom()), line);
        }
    }
    highlight(&mut pixmap, marks);
    raster::draw(&mut pixmap.as_mut(), scene.nodes.iter(), view);
    for (to, from) in rows.iter_mut().zip(pixmap.pixels()) {
        *to = u32::from(from.red()) << 16 | u32::from(from.green()) << 8 | u32::from(from.blue());
    }
}

/// Resalta átomos y enlaces. Cada tono se compone aparte: donde un átomo
/// pisa un enlace no se oscurece.
fn highlight(target: &mut sk::Pixmap, (marks, scale, lift): (&[Mark], f32, f32)) {
    for tint in [Tint::Hover, Tint::Selection] {
        let mut layer = None;
        let color = ink(tint);
        let paint = sk::Paint {
            shader: sk::Shader::SolidColor(sk::Color::from_rgba8(color.r(), color.g(), color.b(), 255)),
            anti_alias: true,
            ..Default::default()
        };
        let at = |q: &Point| (q.x as f32 * scale, q.y as f32 * scale - lift);
        for mark in marks {
            let (path, width) = match mark {
                Mark::Band { from, to, width, tint: own } if *own == tint => {
                    let mut path = sk::PathBuilder::new();
                    path.move_to(at(from).0, at(from).1);
                    path.line_to(at(to).0, at(to).1);
                    (path.finish(), Some(*width as f32 * scale))
                }
                Mark::Disc { center, radius, tint: own } if *own == tint => {
                    (sk::PathBuilder::from_circle(at(center).0, at(center).1, *radius as f32 * scale), None)
                }
                _ => continue,
            };
            let Some(path) = path else { continue };
            if layer.is_none() {
                layer = sk::Pixmap::new(target.width(), target.height());
            }
            let Some(layer) = &mut layer else { return };
            match width {
                Some(width) => {
                    let stroke = sk::Stroke { width, line_cap: sk::LineCap::Round, ..Default::default() };
                    layer.stroke_path(&path, &paint, &stroke, sk::Transform::identity(), None);
                }
                None => {
                    layer.fill_path(&path, &paint, sk::FillRule::Winding, sk::Transform::identity(), None)
                }
            }
        }
        if let Some(layer) = layer {
            let paint = sk::PixmapPaint {
                opacity: if tint == Tint::Hover { 0.26 } else { 0.32 },
                ..Default::default()
            };
            target.draw_pixmap(0, 0, layer.as_ref(), &paint, sk::Transform::identity(), None);
        }
    }
}

/// Colores de las marcas: siempre van sobre papel blanco.
fn ink(tint: Tint) -> Color32 {
    match tint {
        Tint::Selection => Color32::from_rgb(0x0A, 0x7A, 0x8C),
        Tint::Hover => Color32::from_rgb(0x35, 0xB6, 0xC6),
        Tint::Handle | Tint::Guide => Color32::from_rgb(0x3D, 0x6E, 0x8C),
        Tint::Caret => Color32::from_rgb(0x12, 0x23, 0x3A),
        Tint::TextRange => Color32::from_rgb(0x35, 0xB6, 0xC6),
        Tint::Error => Color32::from_rgb(0xD1, 0x35, 0x3A),
        Tint::Pivot => Color32::from_rgb(0xC9, 0x6A, 0x00),
    }
}

fn shapes(mark: &Mark, origin: Pos2, p: &Palette, ui: &Ui) -> Vec<Shape> {
    let at = |q: Point| pos2(origin.x + q.x as f32, origin.y + q.y as f32);
    match mark {
        Mark::Band { .. } | Mark::Disc { .. } => Vec::new(),
        Mark::Ring { center, radius, tint } => {
            vec![Shape::circle_stroke(at(*center), *radius as f32, Stroke::new(1.8, ink(*tint)))]
        }
        Mark::Outline { points, tint, dashed, filled } => {
            let points: Vec<Pos2> = points.iter().map(|q| at(*q)).collect();
            let mut shapes = Vec::new();
            if *tint == Tint::Caret {
                let visible = ui.input(|i| i.time.fract() < 0.55);
                ui.ctx().request_repaint_after(std::time::Duration::from_millis(500));
                return if visible {
                    vec![Shape::line_segment([points[0], points[1]], Stroke::new(1.6, ink(*tint)))]
                } else {
                    shapes
                };
            }
            if *filled {
                let mut mesh = egui::Mesh::default();
                // Abanico desde el primer punto; basta para rectángulos.
                if points.len() == 4 {
                    for q in &points {
                        mesh.colored_vertex(
                            *q,
                            ink(*tint).gamma_multiply(if *tint == Tint::TextRange { 0.35 } else { 0.1 }),
                        );
                    }
                    mesh.add_triangle(0, 1, 2);
                    mesh.add_triangle(0, 2, 3);
                    shapes.push(Shape::mesh(mesh));
                }
            }
            if *tint == Tint::TextRange {
                return shapes;
            }
            let stroke = Stroke::new(if *tint == Tint::Selection { 1.4 } else { 1.0 }, ink(*tint));
            let mut line = points;
            if line.len() > 2 {
                line.push(line[0]);
            }
            if *dashed {
                shapes.extend(Shape::dashed_line(&line, stroke, 5.0, 3.5));
            } else {
                shapes.push(Shape::line(line, stroke));
            }
            shapes
        }
        Mark::Grip { at: q, handle } => {
            let c = at(*q);
            let line = Stroke::new(1.5, ink(Tint::Selection));
            match handle {
                Handle::Corner(_) => {
                    let r = Rect::from_center_size(c, vec2(8.0, 8.0));
                    vec![Shape::Rect(egui::epaint::RectShape::new(
                        r,
                        2,
                        Color32::WHITE,
                        line,
                        StrokeKind::Middle,
                    ))]
                }
                _ => vec![Shape::circle_filled(c, 5.0, Color32::WHITE), Shape::circle_stroke(c, 5.0, line)],
            }
        }
        Mark::Label { at: q, text } => {
            let galley = ui.painter().layout_no_wrap(text.clone(), FontId::proportional(12.5), p.on_accent);
            let rect = Rect::from_min_size(at(*q), galley.size() + vec2(12.0, 6.0));
            vec![
                Shape::rect_filled(rect, 5, p.accent),
                Shape::galley(rect.min + vec2(6.0, 3.0), galley, p.on_accent),
            ]
        }
    }
}

/// Reglas en milímetros, con la escala de impresión del documento.
fn rulers(ui: &Ui, editor: &Editor, rect: Rect, p: &Palette) {
    const THICK: f32 = 20.0;
    const MM: f64 = 96.0 / 25.4;
    let painter = ui.painter_at(rect);
    let unit = MM * editor.view.scale;
    let step =
        [1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0].into_iter().find(|s| s * unit >= 5.0).unwrap_or(200.0);
    let major = step * 10.0;
    let line = Stroke::new(1.0, p.line_strong);
    for vertical in [false, true] {
        let bar = if vertical {
            Rect::from_min_size(rect.min, vec2(THICK, rect.height()))
        } else {
            Rect::from_min_size(rect.min, vec2(rect.width(), THICK))
        };
        painter.rect_filled(bar, 0, p.panel);
        let (origin, length) = if vertical {
            (editor.view.origin.y, f64::from(rect.height()))
        } else {
            (editor.view.origin.x, f64::from(rect.width()))
        };
        let first = (origin / MM / step).floor() as i64;
        let last = ((origin + length / editor.view.scale) / MM / step).ceil() as i64;
        for i in first..=last {
            let value = i as f64 * step;
            let at = ((value * MM - origin) * editor.view.scale) as f32;
            if at < THICK {
                continue;
            }
            let big = (value / major).fract().abs() < 1e-9;
            let size = if big { 9.0 } else { 4.0 };
            if vertical {
                painter.hline(bar.max.x - size..=bar.max.x, rect.min.y + at, line);
            } else {
                painter.vline(rect.min.x + at, bar.max.y - size..=bar.max.y, line);
            }
            if big {
                let place = if vertical {
                    pos2(bar.min.x + 2.0, rect.min.y + at + 1.0)
                } else {
                    pos2(rect.min.x + at + 3.0, bar.min.y + 1.0)
                };
                painter.text(
                    place,
                    egui::Align2::LEFT_TOP,
                    format!("{value:.0}"),
                    FontId::proportional(9.0),
                    p.faint,
                );
            }
        }
    }
}

/// Miniatura de lo que construye `build`, para botones y plantillas.
pub fn preview(document: &Document, width: u32, height: u32, margin: f64) -> Option<Bitmap> {
    let scene = chemuson_render::build(document);
    let bounds = scene.bounds()?.grown(1.0);
    let (w, h) = (f64::from(width), f64::from(height));
    let scale = ((w - 2.0 * margin) / bounds.w).min((h - 2.0 * margin) / bounds.h).min(3.0);
    let c = bounds.center();
    let view = View { origin: Point::new(c.x - w / scale / 2.0, c.y - h / scale / 2.0), scale };
    let mut pixmap = sk::Pixmap::new(width, height)?;
    raster::draw(&mut pixmap.as_mut(), scene.nodes.iter(), view);
    let rgba = pixmap.pixels().iter().flat_map(|q| {
        let c = q.demultiply();
        [c.red(), c.green(), c.blue(), c.alpha()]
    });
    Some(Bitmap { width, height, rgba: rgba.collect() })
}

/// Alto y ancho de las barras de desplazamiento del lienzo.
const BAR: f32 = 12.0;

/// Las barras ya medidas, para pintarlas encima del dibujo.
#[derive(Default)]
struct Bars {
    busy: bool,
    bars: Vec<(Rect, Rect, bool)>,
}

impl Bars {
    fn paint(&self, ui: &Ui, rect: Rect, p: &Palette) {
        let painter = ui.painter_at(rect);
        for (track, thumb, lit) in &self.bars {
            painter.rect_filled(*track, 0, p.panel.gamma_multiply(0.85));
            let color = if *lit { p.accent } else { p.line_strong };
            painter.rect_filled(*thumb, BAR / 2.0 - 2.0, color);
        }
    }
}

/// Lo que ocupa el dibujo, átomos y anotaciones, para saber cuánto queda
/// fuera de la ventana.
fn content_area(document: &Document) -> Option<Area> {
    let mut points: Vec<Point> = document.graph().atoms().map(|atom| Point::new(atom.x, atom.y)).collect();
    let seen = std::cell::RefCell::new(Vec::new());
    for annotation in document.annotations() {
        let mut copy = annotation.clone();
        copy.map_points(
            |q| {
                seen.borrow_mut().push(q);
                q
            },
            0.0,
        );
    }
    points.extend(seen.into_inner());
    Area::from_points(points)
}
