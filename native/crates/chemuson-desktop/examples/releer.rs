//! `releer < pares.tsv`: cada línea, un SMILES, un tabulador y un nombre. Dice qué lee la segunda
//! comprobación en ese nombre para esa estructura. Sirve para medirla y para buscar por qué se queja.

use std::io::BufRead;

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{formats, naming, worker, Service};

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let service = Service::of_this_program().expect("el servicio");
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let Some((smiles, name)) = line.split_once('\t') else { continue };
        let Ok(graph) = formats::from_smiles(&service, smiles) else {
            println!("sin estructura\t{line}");
            continue;
        };
        match naming::reread(&service, &graph, name, &Cancel::default()) {
            Ok(Some((reading, misplaced))) => println!("{reading:?}\t{misplaced:?}\t{line}"),
            Ok(None) => println!("sin nombre\t{line}"),
            Err(error) => println!("{error}\t{line}"),
        }
    }
}
