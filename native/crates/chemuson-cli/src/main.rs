//! `chemuson-cli` — ChemUSON sin ventana.
//!
//! Lo que hace el editor con la química, hecho desde una orden: dibujar una
//! estructura, analizarla, comprobarla, nombrarla, limpiarla y exportarla.
//! El resultado sale siempre como JSON por la salida estándar, con la misma
//! envoltura y un código de salida documentado, para que un guion o un
//! agente puedan usarlo sin leer frases.
//!
//! No usa Python, no pide nada a internet, no levanta ningún servidor y no
//! pregunta a ningún modelo de lenguaje. El motor químico es el mismo que el
//! del editor, en un proceso aparte que este programa arranca solo.

mod args;
mod orders;
mod salida;

use salida::{Code, API};

fn main() {
    // El motor químico es este mismo programa con otro argumento, igual que
    // en el editor: así no hay que encontrar un segundo ejecutable.
    if std::env::args_os().nth(1).is_some_and(|a| a == chemuson_chemistry::worker::ARGUMENT) {
        chemuson_chemistry::worker::serve();
        return;
    }
    let raw: Vec<String> = std::env::args().skip(1).collect();
    if raw.is_empty() || raw[0] == "--help" || raw[0] == "-h" || raw[0] == "help" {
        print_help();
        std::process::exit(if raw.is_empty() { Code::Usage as i32 } else { Code::Fine as i32 });
    }
    if raw[0] == "--version" {
        println!("chemuson-cli {} (contrato {API})", env!("CARGO_PKG_VERSION"));
        return;
    }
    let order = raw[0].clone();
    let parsed = match args::Args::read(raw.into_iter()) {
        Ok(parsed) => parsed,
        Err(trouble) => {
            eprintln!("{}", trouble.message());
            print_help();
            std::process::exit(Code::Usage as i32);
        }
    };
    let (pretty, quiet) = (parsed.has("--pretty"), parsed.has("--quiet"));
    let answer = orders::run(&parsed);
    let code = salida::finish(&order, answer, pretty, quiet);
    std::process::exit(code as i32);
}

fn print_help() {
    eprintln!(
        "chemuson-cli — ChemUSON sin ventana\n\
         \n\
         Órdenes:\n\
         \x20 capabilities                     lo que sabe hacer, legible por una máquina\n\
         \x20 draw       --smiles S [--out f]  construye la estructura y la dibuja\n\
         \x20 analyze    --in f | --smiles S   fórmula, masa, SMILES, InChI y anillos\n\
         \x20 validate   --in f | --smiles S   comprueba valencias y aromáticos\n\
         \x20 name       --in f | --smiles S   nombre IUPAC\n\
         \x20 clean2d    --in f --out g        vuelve a dibujar las coordenadas\n\
         \x20 export     --in f --out g        .svg .png .mol .smi .inchi .cml .cmsn\n\
         \x20 elemental  --formula F [--found] análisis elemental\n\
         \x20 perceive   --in f | --smiles S   anillos, electrones, simetría y grupos\n\
         \n\
         «--in» lee .cmsn, .mol (V2000 y V3000), .sdf y .cml; de un .sdf con varias, «--record N».\n\
         \n\
         Opciones generales:\n\
         \x20 --force    sustituye el destino si ya existe\n\
         \x20 --strict   en «export», no escribe si se perdería química\n\
         \x20 --pretty   JSON con sangrado\n\
         \x20 --quiet    sin explicaciones por el error estándar\n\
         \n\
         El resultado va por la salida estándar y siempre es JSON.\n\
         Códigos: 0 bien · 1 uso · 2 lectura · 3 inválido · 4 química · 5 existe · 6 escritura\n\
         Un 4 en «clean2d» puede ser un éxito parcial: el resultado dice cuál."
    );
}
