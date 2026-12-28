//! Los iconos: que estén todos los que se nombran, que se dibujen de verdad
//! y que se vean a los tamaños a los que se usan.

use std::collections::BTreeSet;

/// Cuánta tinta deja un icono: la parte de píxeles que no están vacíos.
fn ink(name: &str, size: u32) -> f32 {
    let image = chemuson_desktop::icons::draw_icon(name, size).expect("el icono se dibuja");
    let painted = image.iter().filter(|alpha| **alpha > 8).count();
    painted as f32 / (size * size) as f32
}

#[test]
fn every_icon_a_command_asks_for_exists() {
    for command in chemuson_desktop::commands::COMMANDS {
        if command.icon.is_empty() {
            continue;
        }
        assert!(chemuson_desktop::icons::exists(command.icon), "{}: {}", command.id, command.icon);
    }
}

#[test]
fn every_icon_draws_something_at_every_size() {
    // Los tamaños a los que se usan: la barra a 100 %, 125 %, 150 % y 200 %.
    for name in chemuson_desktop::icons::names() {
        for size in [18, 22, 28, 33, 44] {
            let ink = ink(name, size);
            assert!(ink > 0.01, "{name} a {size} px apenas deja tinta: {ink}");
            assert!(ink < 0.9, "{name} a {size} px es casi un cuadrado lleno: {ink}");
        }
    }
}

#[test]
fn no_two_icons_are_the_same_drawing() {
    // Dos iconos iguales son un error de copia: se nota al dibujarlos.
    let mut seen: BTreeSet<Vec<u8>> = BTreeSet::new();
    let mut repeated = Vec::new();
    for name in chemuson_desktop::icons::names() {
        let image = chemuson_desktop::icons::draw_icon(name, 44).expect("se dibuja");
        if !seen.insert(image) {
            repeated.push(name);
        }
    }
    assert!(repeated.is_empty(), "iconos repetidos: {repeated:?}");
}
