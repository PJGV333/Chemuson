//! Armar la escena de un dibujo grande cuesta lo que debe: el doble de
//! átomos, el doble de trabajo.
//!
//! Hubo un momento en que no era así. Cada enlace preguntaba a cada rótulo
//! si lo tapaba, y la pregunta recorría el contorno de las letras: con
//! novecientos átomos eso eran cientos de miles de recorridos y la escena
//! tardaba veintidós milisegundos en armarse, que se pagaban en cada
//! deshacer, cada pegar y cada giro. Esta prueba no mide milisegundos
//! —dependerían de la máquina—: mide cómo crece el coste, que es lo que
//! distingue un bucle lineal de uno cuadrático.

use std::time::{Duration, Instant};

use chemuson_document::{Atom, Bond, Document};

/// Una cadena en zigzag con un heteroátomo cada tres, para que haya rótulos.
fn chain(atoms: usize) -> Document {
    let mut document = Document::new();
    let mut previous = None;
    for index in 0..atoms {
        let symbol = match index % 3 {
            0 => "N",
            1 => "O",
            _ => "C",
        };
        let x = 40.0 * (index % 64) as f64;
        let y = 40.0 * (index / 64) as f64 + if index % 2 == 0 { 0.0 } else { 20.0 };
        let id = document.add_atom(Atom::new(symbol, x, y));
        if let Some(before) = previous {
            document.add_bond(Bond::new(before, id)).expect("el enlace");
        }
        previous = Some(id);
    }
    document
}

/// Lo que tarda en armarse la escena, quedándose con la vuelta más rápida
/// para que una interrupción del sistema no decida el resultado.
fn cost(document: &Document) -> Duration {
    let mut best = Duration::MAX;
    for _ in 0..5 {
        let start = Instant::now();
        let scene = chemuson_render::build(document);
        best = best.min(start.elapsed());
        assert!(!scene.nodes.is_empty());
    }
    best
}

#[test]
fn the_scene_costs_what_the_drawing_is_worth() {
    let small = chain(200);
    let large = chain(800);
    let (a, b) = (cost(&small), cost(&large));
    // Cuatro veces los átomos: lineal serían cuatro veces el coste. Se deja
    // hasta ocho por el ruido de la máquina y por lo que no crece recto;
    // cuadrático serían dieciséis.
    let grew = b.as_secs_f64() / a.as_secs_f64().max(1e-9);
    assert!(grew < 8.0, "con cuatro veces los átomos cuesta {grew:.1} veces más ({a:?} → {b:?})");
}

#[test]
fn a_big_drawing_is_built_in_one_go() {
    // Y el total, para que conste: con ochocientos átomos y casi trescientos
    // rótulos la escena se arma en una fracción de lo que dura un fotograma.
    let document = chain(800);
    let built = cost(&document);
    assert!(built < Duration::from_millis(80), "armar la escena tardó {built:?}");
}
