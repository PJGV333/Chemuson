//! Pruebas manuales del portapapeles en una sesión aislada.
//!
//! `portapapeles copiar MB` ofrece texto y una imagen de prueba de ese tamaño;
//! `portapapeles leer MIME` muestra el tamaño y una suma de lo leído.

use std::time::{Duration, Instant};

use chemuson_clipboard::{copy, read_now, system, Format, Offer};

fn main() {
    let arguments: Vec<String> = std::env::args().collect();
    match arguments[1].as_str() {
        "copiar" => {
            let size: usize = arguments[2].parse::<usize>().expect("MB") * 1_000_000;
            let text = Format::new("text/plain;charset=utf-8", || Some("CCO ñ".into()));
            let image = Format::new("image/png", move || Some((0..size).map(|i| (i % 251) as u8).collect()));
            let started = Instant::now();
            copy(Offer { formats: vec![text, image] }, move |result| {
                println!("copiado {result:?} en {:?} con {:?}", started.elapsed(), system());
            });
            std::thread::sleep(Duration::from_secs(arguments.get(3).map_or(8, |s| s.parse().expect("s"))));
        }
        "leer" => {
            let started = Instant::now();
            let wanted = [arguments[2].as_str()];
            match read_now(&wanted, Duration::from_secs(3)) {
                Ok(Some(content)) => {
                    let sum: u64 = content.data.iter().map(|b| u64::from(*b)).sum();
                    let time = started.elapsed();
                    println!("{} {} bytes, suma {sum}, {time:?}", content.mime, content.data.len());
                }
                other => println!("{other:?} en {:?}", started.elapsed()),
            }
        }
        other => panic!("orden desconocida: {other}"),
    }
}
