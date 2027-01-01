//! La aplicación completa sin ventana: recibe sucesos y devuelve píxeles.
//! Lo usan las pruebas de interacción y las capturas reproducibles.

use std::time::{Duration, Instant};

use egui::{pos2, Event, Modifiers, PointerButton, Pos2};

use crate::app::App;
use crate::raster::Painter;

/// Lo que se pinta en un fotograma en vez de la aplicación.
type Drawing<'a> = Box<dyn FnOnce(&mut egui::Ui) + 'a>;

pub struct Harness {
    pub app: App,
    pub ctx: egui::Context,
    pub painter: Painter,
    pub size: (f32, f32),
    pub scale: f32,
    pub pointer: Pos2,
    pub modifiers: Modifiers,
    /// El sistema usa colores oscuros.
    pub dark: bool,
    time: f64,
    events: Vec<Event>,
    pub cursor: egui::CursorIcon,
    accessible: Option<egui::accesskit::TreeUpdate>,
    /// Duración de cada fotograma.
    pub times: Vec<Duration>,
}

impl Harness {
    pub fn new(mut app: App, width: f32, height: f32, scale: f32) -> Harness {
        let ctx = egui::Context::default();
        app.start(&ctx);
        let mut harness = Harness {
            app,
            ctx,
            painter: Painter::default(),
            size: (width, height),
            scale,
            pointer: pos2(0.0, 0.0),
            modifiers: Modifiers::NONE,
            dark: false,
            time: 0.0,
            events: Vec::new(),
            cursor: egui::CursorIcon::Default,
            accessible: None,
            times: Vec::new(),
        };
        harness.settle();
        harness
    }

    pub fn frame(&mut self) {
        self.run(None);
    }

    /// Un fotograma dibujado a mano, sin la aplicación: para hojas de
    /// contactos y otras láminas que no son una pantalla del programa.
    pub fn draw(&mut self, add: impl FnOnce(&mut egui::Ui)) {
        self.run(Some(Box::new(add)));
    }

    fn run(&mut self, add: Option<Drawing<'_>>) {
        let mut add = add;
        self.time += 1.0 / 60.0;
        let mut events = std::mem::take(&mut self.events);
        events.insert(0, Event::ModifiersChanged(self.modifiers));
        let mut input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(Pos2::ZERO, egui::vec2(self.size.0, self.size.1))),
            time: Some(self.time),
            events,
            focused: true,
            max_texture_side: Some(8192),
            ..Default::default()
        };
        if let Some(info) = input.viewports.get_mut(&egui::ViewportId::ROOT) {
            info.native_pixels_per_point = Some(self.scale);
        }
        let started = Instant::now();
        self.app.system_dark = Some(self.dark);
        let app = &mut self.app;
        let output = self.ctx.run_ui(input, |ui| match add.take() {
            Some(add) => add(ui),
            None => app.frame(ui),
        });
        self.cursor = output.platform_output.cursor_icon;
        self.accessible = output.platform_output.accesskit_update.clone();
        let scale = output.pixels_per_point;
        let primitives = self.ctx.tessellate(output.shapes, scale);
        let size = ((self.size.0 * self.scale) as usize, (self.size.1 * self.scale) as usize);
        let background = self.ctx.global_style().visuals.panel_fill;
        self.painter.paint(size, &primitives, output.textures_delta, scale, background);
        self.times.push(started.elapsed());
    }

    /// Varios fotogramas, para que terminen animaciones y medidas.
    pub fn settle(&mut self) {
        for _ in 0..12 {
            self.time += 0.05;
            self.frame();
        }
    }

    pub fn event(&mut self, event: Event) {
        self.events.push(event);
    }

    pub fn move_to(&mut self, p: Pos2) {
        self.pointer = p;
        self.event(Event::PointerMoved(p));
        self.frame();
    }

    pub fn button(&mut self, button: PointerButton, pressed: bool) {
        let (pos, modifiers) = (self.pointer, self.modifiers);
        self.event(Event::PointerButton { pos, button, pressed, modifiers });
        self.frame();
    }

    pub fn click(&mut self, p: Pos2) {
        self.move_to(p);
        self.button(PointerButton::Primary, true);
        self.button(PointerButton::Primary, false);
        // Lejos del siguiente clic, para que no cuente como doble.
        self.time += 0.6;
        self.frame();
    }

    pub fn double_click(&mut self, p: Pos2) {
        self.move_to(p);
        for _ in 0..2 {
            self.button(PointerButton::Primary, true);
            self.button(PointerButton::Primary, false);
        }
        self.time += 0.6;
        self.frame();
    }

    pub fn drag(&mut self, path: &[Pos2]) {
        self.move_to(path[0]);
        self.button(PointerButton::Primary, true);
        for pair in path.windows(2) {
            for i in 1..=8 {
                self.move_to(pair[0] + (pair[1] - pair[0]) * (i as f32 / 8.0));
            }
        }
        self.button(PointerButton::Primary, false);
        self.time += 0.6;
        self.frame();
    }

    /// Pulsa y suelta un atajo como «Ctrl+Shift+Z».
    pub fn key(&mut self, keys: &str) {
        let Some(shortcut) = crate::commands::parse_keys(keys) else { panic!("atajo desconocido: {keys}") };
        let mut modifiers = shortcut.modifiers;
        modifiers.ctrl |= modifiers.command;
        self.modifiers = modifiers;
        for pressed in [true, false] {
            let key = shortcut.logical_key;
            self.event(Event::Key { key, physical_key: Some(key), pressed, repeat: false, modifiers });
            let name = key.name();
            if pressed && !modifiers.ctrl && !modifiers.alt && name.len() == 1 {
                let text = if modifiers.shift { name.to_owned() } else { name.to_lowercase() };
                self.event(Event::Text(text));
            }
            self.frame();
        }
        self.modifiers = Modifiers::NONE;
        self.frame();
    }

    pub fn text(&mut self, text: &str) {
        for c in text.chars() {
            self.event(Event::Text(c.to_string()));
            self.frame();
        }
    }

    /// Punto de la ventana en el que está un punto del documento.
    pub fn at(&self, x: f64, y: f64) -> Pos2 {
        let tab = self.app.tab().expect("hay un documento");
        let q = tab.editor.view.to_screen(chemuson_document::Point::new(x, y));
        let origin = tab.canvas.rect.expect("el lienzo se ha dibujado").min;
        pos2(origin.x + q.x as f32, origin.y + q.y as f32)
    }

    /// Pulsa el botón con ese texto, buscándolo como un lector de pantalla.
    pub fn press_button(&mut self, name: &str) -> bool {
        self.ctx.enable_accesskit();
        self.frame();
        let Some(update) = self.accessible.take() else { return false };
        let found = update.nodes.iter().find(|(_, node)| node.label() == Some(name));
        let Some(area) = found.and_then(|(_, node)| node.bounds()) else { return false };
        let center = pos2((area.x0 + area.x1) as f32 / 2.0, (area.y0 + area.y1) as f32 / 2.0);
        self.click(center / self.scale);
        true
    }

    /// Todo lo que un lector de pantalla leería ahora mismo.
    pub fn labels(&mut self) -> Vec<String> {
        self.ctx.enable_accesskit();
        self.frame();
        let Some(update) = self.accessible.take() else { return Vec::new() };
        update.nodes.iter().filter_map(|(_, node)| Some(node.label().or(node.value())?.to_owned())).collect()
    }

    pub fn png(&self) -> Vec<u8> {
        self.painter.png().unwrap_or_default()
    }
}
