//! La suite de validación CIP de Hanson, Mayfield, Vainio, Yerin, Musacchio y Redkin
//! (J. Chem. Inf. Model. 2018, 58), si está a mano. No lleva licencia, así que no se copia
//! en el repositorio: se lee de donde diga `CHEMUSON_CIP_SUITE`. Sin ella, no hace nada.
mod common;

use chemuson_cpe::stereo::{assign, Status};

/// `CHEMUSON_CIP_PARTE`: `impares`, `pares` o nada.
#[test]
fn the_validation_suite() {
    let Ok(path) = std::env::var("CHEMUSON_CIP_SUITE") else { return };
    let part = std::env::var("CHEMUSON_CIP_PARTE").unwrap_or_default();
    let (mut right, mut wrong, mut silent, mut extra, mut out) = (0, 0, 0, 0, 0);
    for line in std::fs::read_to_string(path).expect("la suite").lines() {
        let cells: Vec<&str> = line.split('\t').collect();
        let number: usize = cells[1].trim_start_matches("VS").parse().unwrap();
        if (part == "impares" && number % 2 == 0) || (part == "pares" && number % 2 == 1) {
            continue;
        }
        let (m, layout) = common::isomeric(cells[0]);
        let mut wanted: Vec<(usize, String)> = cells[2]
            .split_whitespace()
            .map(|label| label.split_at(label.len() - 1))
            .map(|(atom, letter)| (atom.parse::<usize>().unwrap() - 1, letter.to_owned()))
            .collect();
        for site in assign(&m, &layout, 0) {
            let ends = match site.site.bond {
                None => vec![site.site.atom],
                Some(bond) => vec![m.ends(bond).0, m.ends(bond).1],
            };
            for end in ends {
                // Un extremo puede llevar dos marcas en un cumuleno; aquí no las hay.
                let place = wanted.iter().position(|(atom, _)| *atom == end);
                let want = place.map(|place| wanted.swap_remove(place).1);
                let got = site.letter().map(|letter| match letter {
                    "seqCis" => "z",
                    "seqTrans" => "e",
                    letter => letter,
                });
                match (got, want.as_deref()) {
                    (Some(got), Some(want)) if got == want => right += 1,
                    (Some(got), Some(want)) => {
                        wrong += 1;
                        println!("MAL {} átomo {}: {got} y es {want}  {}", cells[1], end + 1, cells[0]);
                    }
                    (None, Some(want)) => {
                        silent += 1;
                        println!(
                            "CALLA {} átomo {}: era {want}: {:?} {:?}",
                            cells[1],
                            end + 1,
                            site.status,
                            site.why
                        );
                    }
                    (Some(got), None) => {
                        extra += 1;
                        println!("DE MÁS {} átomo {}: {got}  {}", cells[1], end + 1, cells[0]);
                    }
                    (None, None) => {}
                }
                let _ = Status::Determined;
            }
        }
        for (atom, label) in wanted {
            if "MPmp".contains(&label) {
                out += 1;
            } else {
                silent += 1;
                println!("NO VE {} átomo {}: {label}  {}", cells[1], atom + 1, cells[0]);
            }
        }
    }
    println!("iguales {right}, distintos {wrong}, callados {silent}, de más {extra}, de eje o hélice {out}");
}
