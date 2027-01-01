//! `idayvuelta < estructuras.smi`: SMILES → documento → SMILES, para ver si la molécula sobrevive al
//! dibujo. Otro programa compara las dos.

use chemuson_chemistry::{formats, worker, Service};

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let service = Service::of_this_program().expect("el servicio");
    for line in std::io::stdin().lines().map_while(Result::ok) {
        match formats::from_smiles(&service, &line).and_then(|graph| formats::to_smiles(&service, &graph)) {
            Ok(back) => println!("{line}\t{back}"),
            Err(error) => println!("{line}\t!{error}"),
        }
    }
}
