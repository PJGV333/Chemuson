//! Coherencia de órdenes, menús, iconos y colores.

use std::collections::{HashMap, HashSet};

use chemuson_desktop::commands::{Entry, COMMANDS, MENUS};
use chemuson_desktop::{icons, theme};

#[test]
fn commands_are_unique_and_complete() {
    let mut ids = HashSet::new();
    let mut keys: HashMap<String, &str> = HashMap::new();
    for command in COMMANDS {
        assert!(ids.insert(command.id), "orden repetida: {}", command.id);
        assert!(!command.name.is_empty());
        assert!(command.icon.is_empty() || icons::exists(command.icon), "sin icono: {}", command.icon);
        for key in command.keys.split_whitespace() {
            assert!(chemuson_desktop::commands::parse_keys(key).is_some(), "atajo inválido: {key}");
            if let Some(other) = keys.insert(key.to_owned(), command.id) {
                panic!("{key} sirve para {other} y {}", command.id);
            }
        }
    }
}

fn check(entries: &[Entry]) {
    for entry in entries {
        match entry {
            Entry::Run(id) => assert!(COMMANDS.iter().any(|c| c.id == *id), "menú sin orden: {id}"),
            Entry::Sub(_, inner) => check(inner),
            _ => {}
        }
    }
}

#[test]
fn menus_only_name_existing_commands() {
    MENUS.iter().for_each(|(_, entries)| check(entries));
}

#[test]
fn text_is_readable_in_both_themes() {
    for palette in [theme::LIGHT, theme::DARK] {
        for back in [palette.panel, palette.field] {
            assert!(theme::contrast(palette.text, back) >= 7.0);
            assert!(theme::contrast(palette.soft, back) >= 4.5, "{:.2}", theme::contrast(palette.soft, back));
        }
        assert!(theme::contrast(palette.accent, palette.panel) >= 3.0);
        assert!(theme::contrast(palette.danger, palette.panel) >= 4.5);
    }
}
