//! Identidad química de cada plantilla incluida: fórmula, InChIKey y avisos.
fn main() {
    if std::env::args_os().nth(1).is_some_and(|f| f == chemuson_chemistry::worker::ARGUMENT) {
        return chemuson_chemistry::worker::serve();
    }
    let service = chemuson_chemistry::Service::of_this_program().expect("servicio");
    for template in chemuson_desktop::templates::included() {
        let document = template.fragment.document();
        let graph = document.graph();
        let inchi = chemuson_chemistry::formats::to_inchi(&service, graph);
        let issues = graph.valence_issues().len();
        let (formula, key) = match &inchi {
            Ok((full, key)) => (full.split('/').nth(1).unwrap_or("?").to_owned(), key.clone()),
            Err(e) => (format!("ERROR {e}"), String::new()),
        };
        let span = {
            let xs: Vec<f64> = graph.atoms().map(|a| a.x).collect();
            let ys: Vec<f64> = graph.atoms().map(|a| a.y).collect();
            let w = xs.iter().cloned().fold(f64::MIN, f64::max) - xs.iter().cloned().fold(f64::MAX, f64::min);
            let h = ys.iter().cloned().fold(f64::MIN, f64::max) - ys.iter().cloned().fold(f64::MAX, f64::min);
            w.max(h)
        };
        let mean = {
            let mut total = 0.0;
            let mut count = 0.0;
            for bond in graph.bonds() {
                if let (Some(a), Some(b)) = (graph.atom(bond.a1_id), graph.atom(bond.a2_id)) {
                    total += (a.x - b.x).hypot(a.y - b.y);
                    count += 1.0;
                }
            }
            if count > 0.0 {
                total / count
            } else {
                0.0
            }
        };
        println!(
            "{:<34} {:<16} {:<28} avisos={issues} lado={mean:.1} tamaño={span:.0}",
            template.name, formula, key
        );
    }
}
