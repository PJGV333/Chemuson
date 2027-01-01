//! `idayvuelta < estructuras.smi`: SMILES → documento → SMILES, para ver si la molécula sobrevive al
//! dibujo. Otro programa compara las dos. En la tercera columna, lo que el lector avisa que no conserva.

use chemuson_chemistry::{formats, worker, Service};

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let service = Service::of_this_program().expect("el servicio");
    for line in std::io::stdin().lines().map_while(Result::ok) {
        let read = formats::from_smiles_telling(&service, &line);
        match read.and_then(|(graph, told)| Ok((formats::to_smiles(&service, &graph)?, told))) {
            Ok((back, told)) => println!("{line}\t{back}\t{}", told.unwrap_or_default()),
            Err(error) => println!("{line}\t!{error}"),
        }
    }
}
