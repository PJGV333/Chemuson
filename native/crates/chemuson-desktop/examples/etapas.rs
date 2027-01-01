//! `etapas < estructuras.smi` — cuánto se va en cada etapa de un nombre, y cuánto tarda en parar.
//!
//! Percibir es leer el dibujo; elegir, buscar los grupos y los esqueletos que llevan el principal. El
//! resto —numerar, nombrar lo que cuelga, escribir, comprobar y leer la configuración— va junto en
//! «nombrar», porque el motor lo hace entrelazado. Cada medida es la mejor de tres.

use std::io::BufRead;
use std::time::{Duration, Instant};

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{formats, naming, worker, Service};
use chemuson_document::perception::{engine::characteristic, structural};

fn best<T>(mut what: impl FnMut() -> T) -> f64 {
    let once = |_| {
        let start = Instant::now();
        std::hint::black_box(what());
        start.elapsed().as_secs_f64() * 1e3
    };
    (0..3).map(once).fold(f64::INFINITY, f64::min)
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let service = Service::of_this_program().expect("el servicio");
    println!("atomos\tpercibir\telegir\tnombrar\testado\tparar");
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let Ok(graph) = formats::from_smiles(&service, line.trim()) else { continue };
        let perceive = best(|| structural(&graph).rings().rings.len());
        let choose = best(|| {
            let m = structural(&graph);
            characteristic::principal(&characteristic::find(&m)).len()
                + characteristic::ring_systems(&m).len()
        }) - perceive;
        let name = best(|| naming::describe(&service, &graph, &Cancel::default()));
        let status = naming::describe(&service, &graph, &Cancel::default())
            .map_or("error", |report| report.status.name());
        // Se cancela a mitad de camino, y se mira cuánto más sigue.
        let (cancel, half) = (Cancel::default(), Duration::from_secs_f64(name / 2e3));
        let stop = std::thread::scope(|scope| {
            let asked = scope.spawn(|| {
                std::thread::sleep(half);
                cancel.cancel();
                Instant::now()
            });
            _ = naming::describe(&service, &graph, &cancel);
            let ended = Instant::now();
            ended.saturating_duration_since(asked.join().expect("sin pánicos")).as_secs_f64() * 1e3
        });
        println!(
            "{}\t{perceive:.3}\t{:.3}\t{name:.3}\t{status}\t{stop:.3}",
            graph.atoms().len(),
            choose.max(0.0)
        );
    }
}
