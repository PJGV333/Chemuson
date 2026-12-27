//! Trabajos en segundo plano. La ventana nunca espera a la química: cada
//! trabajo deja su resultado en una cola que se atiende al dibujar.

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::mpsc::{Receiver, Sender};
use std::time::{Duration, Instant};

use chemuson_chemistry::{Cancel, Service};

use crate::app::App;

type Done = Box<dyn FnOnce(&mut App) + Send>;

pub struct Running {
    id: u64,
    /// Texto para la barra de estado; vacío si no hace falta contarlo.
    pub name: &'static str,
    pub cancel: Cancel,
    since: Instant,
}

impl Running {
    /// Sólo se anuncia lo que tarda lo bastante como para notarse.
    pub fn is_visible(&self) -> bool {
        !self.name.is_empty() && self.since.elapsed() > Duration::from_millis(400)
    }
}

pub struct Jobs {
    pub service: Service,
    channel: (Sender<Done>, Receiver<Done>),
    pub running: Vec<Running>,
    next: u64,
}

impl Default for Jobs {
    fn default() -> Self {
        // En Linux el ejecutable pudo sustituirse por otra versión mientras
        // estaba abierto; así se usa siempre el mismo que está en marcha.
        let own = std::path::PathBuf::from("/proc/self/exe");
        let program = if own.exists() { own } else { std::env::current_exe().unwrap_or_default() };
        Jobs {
            service: Service::new(program, vec![chemuson_chemistry::worker::ARGUMENT.to_owned()]),
            channel: std::sync::mpsc::channel(),
            running: Vec::new(),
            next: 0,
        }
    }
}

impl App {
    /// Hace `run` en otro hilo y entrega el resultado a `done` en la interfaz.
    pub fn work<T: Send + 'static>(
        &mut self,
        name: &'static str,
        run: impl FnOnce(&Service, &Cancel) -> T + Send + 'static,
        done: impl FnOnce(&mut App, T) + Send + 'static,
    ) -> Cancel {
        let cancel = Cancel::new();
        self.jobs.next += 1;
        let id = self.jobs.next;
        self.jobs.running.push(Running { id, name, cancel: cancel.clone(), since: Instant::now() });
        let (service, sender, ctx) = (self.jobs.service.clone(), self.jobs.channel.0.clone(), self.context());
        let flag = cancel.clone();
        std::thread::spawn(move || {
            let result = catch_unwind(AssertUnwindSafe(|| run(&service, &flag)));
            let _ = sender.send(Box::new(move |app: &mut App| {
                app.jobs.running.retain(|job| job.id != id);
                match result {
                    Ok(value) => done(app, value),
                    Err(_) => app.fail("El cálculo falló de forma inesperada.".into()),
                }
            }));
            ctx.request_repaint();
        });
        if !name.is_empty() {
            self.context().request_repaint_after(Duration::from_millis(420));
        }
        cancel
    }

    pub(crate) fn receive_jobs(&mut self) {
        while let Ok(done) = self.jobs.channel.1.try_recv() {
            done(self);
        }
    }

    /// Espera a que termine lo pendiente; lo usan las pruebas y las capturas.
    pub fn wait_for_jobs(&mut self) {
        while !self.jobs.running.is_empty() {
            match self.jobs.channel.1.recv_timeout(Duration::from_secs(60)) {
                Ok(done) => done(self),
                Err(_) => panic!("un trabajo no terminó"),
            }
        }
    }
}
