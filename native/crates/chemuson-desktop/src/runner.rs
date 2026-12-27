//! Ventana, bucle de sucesos y presentación.

use std::num::NonZeroU32;
use std::rc::Rc;
use std::sync::Arc;
use std::time::{Duration, Instant};

use winit::application::ApplicationHandler;
use winit::event::{StartCause, WindowEvent};
use winit::event_loop::{ActiveEventLoop, ControlFlow, EventLoop, EventLoopProxy};
use winit::window::{Window, WindowId};

use crate::app::App;
use crate::raster::{Area, Painter};

/// Intervalo mínimo entre fotogramas que nadie ha provocado con el ratón.
const FRAME: Duration = Duration::from_millis(8);

#[derive(Debug)]
pub enum Wake {
    /// Un trabajo en segundo plano ha terminado o egui pide repintar.
    Repaint(Duration),
    Access(egui_winit::accesskit_winit::Event),
}

impl From<egui_winit::accesskit_winit::Event> for Wake {
    fn from(event: egui_winit::accesskit_winit::Event) -> Self {
        Wake::Access(event)
    }
}

struct Screen {
    window: Rc<Window>,
    surface: softbuffer::Surface<Rc<Window>, Rc<Window>>,
    input: egui_winit::State,
    painter: Painter,
    /// Zonas de los últimos fotogramas, para búferes que el sistema recicla.
    history: Vec<Vec<Area>>,
    drawn: Instant,
}

pub struct Runner {
    app: App,
    ctx: egui::Context,
    proxy: EventLoopProxy<Wake>,
    screen: Option<Screen>,
    next: Option<Instant>,
    trace: Trace,
}

pub fn run(app: App) -> Result<(), String> {
    let event_loop = EventLoop::<Wake>::with_user_event().build().map_err(|e| e.to_string())?;
    let proxy = event_loop.create_proxy();
    let ctx = egui::Context::default();
    let wake = std::sync::Mutex::new(proxy.clone());
    ctx.set_request_repaint_callback(move |info| {
        if let Ok(proxy) = wake.lock() {
            let _ = proxy.send_event(Wake::Repaint(info.delay));
        }
    });
    let mut runner = Runner { app, ctx, proxy, screen: None, next: None, trace: Trace::from_environment() };
    runner.app.board.system = true;
    runner.app.start(&runner.ctx);
    event_loop.run_app(&mut runner).map_err(|e| e.to_string())
}

impl Runner {
    fn open(&mut self, event_loop: &ActiveEventLoop) -> Result<Screen, String> {
        let (size, maximized) = self.app.window_size();
        let icon = crate::icons::application_icon();
        #[cfg_attr(not(target_os = "linux"), allow(unused_mut))]
        let mut attributes = Window::default_attributes()
            .with_title("ChemUSON")
            .with_inner_size(winit::dpi::LogicalSize::new(size.0, size.1))
            .with_min_inner_size(winit::dpi::LogicalSize::new(760.0, 520.0))
            .with_maximized(maximized)
            .with_window_icon(icon)
            .with_visible(false);
        #[cfg(target_os = "linux")]
        {
            use winit::platform::wayland::WindowAttributesExtWayland;
            use winit::platform::x11::WindowAttributesExtX11;
            attributes = WindowAttributesExtWayland::with_name(attributes, crate::APP_ID, "chemuson");
            attributes = WindowAttributesExtX11::with_name(attributes, crate::APP_ID, "chemuson");
        }
        let window = Rc::new(event_loop.create_window(attributes).map_err(|e| e.to_string())?);
        let context = softbuffer::Context::new(window.clone()).map_err(|e| e.to_string())?;
        let surface = softbuffer::Surface::new(&context, window.clone()).map_err(|e| e.to_string())?;
        let factor = window.scale_factor() as f32;
        let mut input = egui_winit::State::new(
            self.ctx.clone(),
            egui::ViewportId::ROOT,
            &window,
            Some(factor),
            window.theme(),
            Some(8192),
        );
        input.set_clipboard_shortcuts(false);
        input.init_accesskit(event_loop, &window, self.proxy.clone());
        window.set_visible(true);
        Ok(Screen {
            window,
            surface,
            input,
            painter: Painter::default(),
            history: Vec::new(),
            drawn: Instant::now(),
        })
    }

    fn redraw(&mut self, event_loop: &ActiveEventLoop) {
        let Some(screen) = &mut self.screen else { return };
        let size = screen.window.inner_size();
        let (Some(w), Some(h)) = (NonZeroU32::new(size.width), NonZeroU32::new(size.height)) else {
            return;
        };
        let started = Instant::now();
        screen.drawn = started;
        let input = screen.input.take_egui_input(&screen.window);
        let app = &mut self.app;
        app.system_dark = screen.window.theme().map(|t| t == winit::window::Theme::Dark);
        let output = self.ctx.run_ui(input, |ui| app.frame(ui));
        screen.input.handle_platform_output_with_event_loop(
            &screen.window,
            event_loop,
            output.platform_output,
        );
        let scale = output.pixels_per_point;
        let primitives = self.ctx.tessellate(output.shapes, scale);
        let background = self.ctx.global_style().visuals.panel_fill;
        let area = (w.get() as usize, h.get() as usize);
        let damage = screen.painter.paint(area, &primitives, output.textures_delta, scale, background);
        self.app.frame_time(started.elapsed());
        self.trace.write(&self.app, &screen.painter, started.elapsed());
        if damage.is_empty() {
            return;
        }
        if let Err(error) = screen.present(w, h, damage) {
            eprintln!("No se pudo presentar la ventana: {error}");
        }
    }

    fn sync_window(&mut self, event_loop: &ActiveEventLoop) {
        let Some(screen) = &self.screen else { return };
        if let Some(title) = self.app.take_title() {
            screen.window.set_title(&title);
        }
        if let Some(full) = self.app.take_fullscreen() {
            screen.window.set_fullscreen(full.then_some(winit::window::Fullscreen::Borderless(None)));
        }
        if self.app.is_finished() {
            let size = screen.window.inner_size().to_logical::<f64>(screen.window.scale_factor());
            self.app.close((size.width, size.height), screen.window.is_maximized());
            event_loop.exit();
        }
    }
}

impl Screen {
    fn present(&mut self, w: NonZeroU32, h: NonZeroU32, damage: Vec<Area>) -> Result<(), String> {
        self.surface.resize(w, h).map_err(|e| e.to_string())?;
        let mut buffer = self.surface.buffer_mut().map_err(|e| e.to_string())?;
        let width = self.painter.width;
        let whole = Area::new(0, 0, width as i32, self.painter.height as i32);
        let age = usize::from(buffer.age());
        self.history.insert(0, damage.clone());
        self.history.truncate(4);
        // Un búfer de hace N fotogramas necesita lo cambiado en todos ellos.
        let stale: Vec<Area> = if age == 0 || age > self.history.len() {
            vec![whole]
        } else {
            self.history[..age].iter().flatten().copied().collect()
        };
        for area in stale.iter().map(|a| a.intersect(whole)).filter(|a| !a.is_empty()) {
            for y in area.y0 as usize..area.y1 as usize {
                let row = y * width + area.x0 as usize..y * width + area.x1 as usize;
                buffer[row.clone()].copy_from_slice(&self.painter.pixels[row]);
            }
        }
        let rects: Vec<softbuffer::Rect> = damage
            .iter()
            .filter_map(|a| {
                Some(softbuffer::Rect {
                    x: a.x0 as u32,
                    y: a.y0 as u32,
                    width: NonZeroU32::new((a.x1 - a.x0) as u32)?,
                    height: NonZeroU32::new((a.y1 - a.y0) as u32)?,
                })
            })
            .collect();
        buffer.present_with_damage(&rects).map_err(|e| e.to_string())
    }
}

impl ApplicationHandler<Wake> for Runner {
    fn resumed(&mut self, event_loop: &ActiveEventLoop) {
        if self.screen.is_some() {
            return;
        }
        match self.open(event_loop) {
            Ok(screen) => {
                screen.window.request_redraw();
                self.screen = Some(screen);
            }
            Err(error) => {
                eprintln!("No se pudo abrir la ventana: {error}");
                event_loop.exit();
            }
        }
    }

    fn window_event(&mut self, event_loop: &ActiveEventLoop, _: WindowId, event: WindowEvent) {
        match &event {
            WindowEvent::RedrawRequested => {
                self.redraw(event_loop);
                self.sync_window(event_loop);
                return;
            }
            WindowEvent::CloseRequested => {
                self.app.ask_quit();
                self.ctx.request_repaint();
                return;
            }
            _ => {}
        }
        let Some(screen) = &mut self.screen else { return };
        let response = screen.input.on_window_event(&screen.window, &event);
        if response.repaint {
            screen.window.request_redraw();
        }
    }

    fn user_event(&mut self, _: &ActiveEventLoop, event: Wake) {
        let Some(screen) = &mut self.screen else { return };
        match event {
            Wake::Repaint(delay) => {
                // No se espera a que el compositor confirme cada fotograma:
                // algunos no lo hacen con ventanas tapadas y la aplicación
                // se quedaría parada. El ritmo lo marca este reloj.
                let delay = delay.max(FRAME.saturating_sub(screen.drawn.elapsed()));
                if delay.is_zero() {
                    screen.window.request_redraw();
                } else if let Some(at) = Instant::now().checked_add(delay) {
                    self.next = Some(self.next.map_or(at, |next| next.min(at)));
                }
            }
            Wake::Access(event) => {
                use egui_winit::accesskit_winit::WindowEvent as Access;
                match event.window_event {
                    Access::InitialTreeRequested => self.ctx.enable_accesskit(),
                    Access::ActionRequested(request) => screen.input.on_accesskit_action_request(request),
                    Access::AccessibilityDeactivated => self.ctx.disable_accesskit(),
                }
                screen.window.request_redraw();
            }
        }
    }

    fn new_events(&mut self, _: &ActiveEventLoop, cause: StartCause) {
        if matches!(cause, StartCause::ResumeTimeReached { .. }) {
            self.next = None;
            if let Some(screen) = &self.screen {
                screen.window.request_redraw();
            }
        }
    }

    fn about_to_wait(&mut self, event_loop: &ActiveEventLoop) {
        event_loop.set_control_flow(self.next.map_or(ControlFlow::Wait, ControlFlow::WaitUntil));
    }
}

/// Despierta la interfaz desde otro hilo.
pub type Waker = Arc<dyn Fn() + Send + Sync>;

/// Diario para las pruebas de interacción: con `CHEMUSON_DIARIO=carpeta`
/// escribe una línea por cambio y, si existe `foto`, una captura.
struct Trace {
    folder: Option<std::path::PathBuf>,
    last: String,
    begun: Instant,
}

impl Trace {
    fn from_environment() -> Trace {
        let folder = std::env::var_os("CHEMUSON_DIARIO").map(std::path::PathBuf::from);
        Trace { folder, last: String::new(), begun: Instant::now() }
    }

    fn write(&mut self, app: &App, painter: &Painter, frame: Duration) {
        let Some(folder) = &self.folder else { return };
        let state = app.describe();
        if state != self.last {
            use std::io::Write;
            let file = std::fs::OpenOptions::new().create(true).append(true).open(folder.join("diario.txt"));
            if let Ok(mut file) = file {
                let now = self.begun.elapsed().as_secs_f64();
                let _ = writeln!(file, "{now:.3} {:.2}ms {state}", frame.as_secs_f64() * 1000.0);
            }
            self.last = state;
        }
        let request = folder.join("foto");
        if let Ok(name) = std::fs::read_to_string(&request) {
            let _ = std::fs::remove_file(request);
            if let Some(png) = painter.png() {
                let _ = std::fs::write(folder.join(name.trim()), png);
            }
        }
    }
}
