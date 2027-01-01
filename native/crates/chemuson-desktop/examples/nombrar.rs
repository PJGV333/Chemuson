//! `nombrar HILOS [aducto] < estructuras.smi > nombres.jsonl`
//!
//! Nombra muchas estructuras, una por línea y en el mismo orden, con lo que tarda cada una. Es lo que
//! usa la validación independiente: después, otro programa lee los nombres y rehace las moléculas.

use std::io::{BufRead, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{formats, naming, worker, Service};
use serde_json::{json, Value};

fn one(service: &Service, line: &str, how: naming::Together) -> Value {
    let smiles = line.split_whitespace().next().unwrap_or_default();
    let graph = match formats::from_smiles(service, smiles) {
        Ok(graph) => graph,
        Err(error) => return json!({"smiles": smiles, "error": error.to_string()}),
    };
    let start = Instant::now();
    let found = naming::describe_as(service, &graph, how, &Cancel::default());
    let ms = start.elapsed().as_secs_f64() * 1e3;
    match found {
        Ok(report) => {
            let name = report.name.as_ref();
            json!({"smiles": smiles, "name": name.map(|name| &name.text),
                   "omits": name.map(|name| &name.omits), "status": report.status.name(),
                   "why": report.why, "partial": report.partial.map(|name| name.text),
                   "preference": report.preference.name(), "ms": ms,
                   "reading": report.reading.map(|one| format!("{one:?}"))})
        }
        Err(error) => json!({"smiles": smiles, "error": error.to_string(), "ms": ms}),
    }
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let threads = std::env::args().nth(1).and_then(|text| text.parse().ok()).unwrap_or(4);
    let adduct = std::env::args().nth(2).is_some_and(|word| word == "aducto");
    let how = if adduct { naming::Together::Adduct } else { naming::Together::AsDrawn };
    let lines: Vec<String> = std::io::stdin().lock().lines().map_while(Result::ok).collect();
    let (next, done) = (AtomicUsize::new(0), Mutex::new(vec![Value::Null; lines.len()]));
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let service = Service::of_this_program().expect("el servicio");
                loop {
                    let at = next.fetch_add(1, Ordering::Relaxed);
                    let Some(line) = lines.get(at) else { break };
                    let answer = one(&service, line, how);
                    done.lock().expect("sin pánicos")[at] = answer;
                }
            });
        }
    });
    let mut out = std::io::stdout().lock();
    for answer in done.into_inner().expect("sin pánicos") {
        writeln!(out, "{answer}").expect("se pudo escribir");
    }
}
