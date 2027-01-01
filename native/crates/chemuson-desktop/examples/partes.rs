//! `partes < estructuras.smi`: qué trozos del nombre no se encuentran en sus letras.
use std::io::BufRead;

use chemuson_chemistry::naming::{self, Part};
use chemuson_chemistry::{formats, worker, Cancel, Service};

fn all(part: &Part, path: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
    out.push(path.clone());
    for (at, one) in part.parts.iter().enumerate() {
        path.push(at);
        all(one, path, out);
        path.pop();
    }
}

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let service = Service::of_this_program().expect("servicio");
    let (mut names, mut pieces, mut lost, mut uncovered) = (0, 0, 0, 0);
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let smiles = line.split_whitespace().next().unwrap_or_default();
        let Ok(graph) = formats::from_smiles(&service, smiles) else { continue };
        let Ok(report) = naming::describe(&service, &graph, &Cancel::default()) else { continue };
        let (Some(name), Some(root)) = (&report.name, &report.parts) else { continue };
        names += 1;
        let spans = root.spans(&name.text);
        let mut paths = Vec::new();
        all(root, &mut Vec::new(), &mut paths);
        pieces += paths.len();
        let missing = paths.iter().find(|path| {
            let above = path.split_last().map(|(_, above)| above.to_vec());
            let known = |path: &Vec<usize>| spans.iter().any(|one| one.path == *path);
            !known(path) && above.is_some_and(|above| known(&above))
        });
        if let Some(path) = missing {
            lost += 1;
            println!("{}\t{}\t{}", root.at_path(path).expect("está").text, name.text, smiles);
        }
        let heavy =
            graph.atoms().filter(|atom| atom.element != "H").all(|atom| root.covers.contains(&atom.id));
        uncovered += usize::from(!heavy);
    }
    eprintln!("nombres {names}, trozos {pieces}, nombres con algún trozo sin letras {lost}, con átomos de nadie {uncovered}");
}
