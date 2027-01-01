//! `sesion <vueltas> SMILES…` — una sesión larga: edita la estructura sin esperar a los cálculos, con el
//! nombre y los números a la vista, y mide la memoria, lo que tarda cada fotograma y lo que tarda en
//! estar al día al parar.
use std::time::Instant;

use chemuson_chemistry::{worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_document::{Atom, Bond};

fn memory() -> f64 {
    let text = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let line = text.lines().find_map(|line| line.strip_prefix("VmRSS:"));
    line.and_then(|v| v.split_whitespace().next()?.parse::<f64>().ok()).map_or(0.0, |k| k / 1024.0)
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let turns: usize = args[0].parse().expect("vueltas");
    for smiles in &args[1..] {
        let folder = std::env::temp_dir().join(format!("chemuson-sesion-{}", std::process::id()));
        let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
        app.jobs.service = Service::of_this_program().expect("servicio");
        let mut h = Harness::new(app, 1366.0, 768.0, 1.0);
        h.app.insert_structure(smiles.clone().into_bytes(), |_, error| panic!("{error}"));
        for _ in 0..8 {
            h.frame();
            h.app.wait_for_jobs();
        }
        if std::env::var("QUE").as_deref() == Ok("panel") {
            h.app.show_panel(chemuson_desktop::prefs::Panel::Analysis);
        } else if std::env::var("QUE").as_deref() != Ok("singuia") {
            h.app.run(chemuson_desktop::commands::find("guide.levels"));
        }
        for _ in 0..8 {
            h.frame();
            h.app.wait_for_jobs();
        }
        let (mut frames, mut marks) = (Vec::new(), vec![memory()]);
        for turn in 0..turns {
            let what = std::env::var("QUE").unwrap_or_default();
            if what == "espera" {
                h.app.wait_for_jobs();
            }
            if what == "nada" {
            } else if turn % 2 == 0 {
                h.app.change(|document, _| {
                    let host = {
                        let atoms: Vec<&Atom> = document.graph().atoms().collect();
                        atoms[turn % atoms.len()].clone()
                    };
                    let mut new = host.clone();
                    (new.element, new.x, new.y) = ("C".into(), host.x + 20.0, host.y + 30.0);
                    document.begin("Añadir un carbono");
                    let id = document.add_atom(new);
                    let _ = document.add_bond(Bond::new(host.id, id));
                    document.commit();
                });
            } else {
                h.app.run(chemuson_desktop::commands::find("edit.undo"));
            }
            let start = Instant::now();
            h.frame();
            frames.push(start.elapsed().as_secs_f64() * 1e3);
            if (turn + 1) % (turns / 5) == 0 {
                marks.push(memory());
            }
        }
        let left = h.app.tab().map_or(0, |tab| tab.editor.document.graph().atoms().len());
        let start = Instant::now();
        for _ in 0..6 {
            h.frame();
            h.app.wait_for_jobs();
        }
        let settle = start.elapsed().as_secs_f64() * 1e3;
        let name = h.app.guide.read().next().and_then(|report| report.name.as_ref().map(|n| n.text.clone()));
        frames.sort_by(f64::total_cmp);
        let at = |part: f64| frames[((frames.len() - 1) as f64 * part) as usize];
        let marks: Vec<String> = marks.iter().map(|one| format!("{one:.0}")).collect();
        println!(
            "{turns} cambios · {left} átomos · fotograma mediana {:.1} p95 {:.1} p99 {:.1} máx {:.1} ms · al día en {settle:.0} ms · MiB {} · {}",
            at(0.5), at(0.95), at(0.99), at(1.0), marks.join(" "),
            name.unwrap_or_default().chars().take(90).collect::<String>()
        );
        let _ = std::fs::remove_dir_all(&folder);
    }
}
