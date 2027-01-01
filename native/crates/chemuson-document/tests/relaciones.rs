//! Lo que se declara de las piezas sueltas: se guarda, se copia, se deshace y se retira solo si deja de valer.

use std::collections::BTreeSet;

use chemuson_document::relation::{groups, Kind, Refused};
use chemuson_document::{persistence, Atom, AtomId, Bond, Document, Fragment, Selection};

/// Un metanol, un agua y un etano. Devuelve los átomos pesados de cada uno.
fn sheet() -> (Document, [Vec<AtomId>; 3]) {
    let mut d = Document::new();
    let mut chain = |elements: &[&str], y: f64| -> Vec<AtomId> {
        let ids: Vec<AtomId> = elements
            .iter()
            .enumerate()
            .map(|(at, element)| d.add_atom(Atom::new(*element, 40.0 * at as f64, y)))
            .collect();
        ids.windows(2).for_each(|pair| _ = d.add_bond(Bond::new(pair[0], pair[1])));
        ids
    };
    let all = [chain(&["C", "O"], 0.0), chain(&["O"], 100.0), chain(&["C", "C"], 200.0)];
    (d, all)
}

fn set(ids: &[&[AtomId]]) -> BTreeSet<AtomId> {
    ids.iter().flat_map(|one| one.iter().copied()).collect()
}

fn kinds(d: &Document) -> (Vec<(Option<Kind>, usize)>, usize) {
    let (all, stale) = groups(d.graph(), d.relations());
    (all.iter().map(|one| (one.kind, one.pieces.len())).collect(), stale)
}

#[test]
fn nothing_is_related_until_someone_says_so() {
    let (mut d, [methanol, water, ethane]) = sheet();
    assert_eq!(kinds(&d), (vec![(None, 3)], 0));
    d.relate(&set(&[&methanol[..1], &water]), Some(Kind::Hydrate)).unwrap();
    assert_eq!(kinds(&d), (vec![(Some(Kind::Hydrate), 2), (None, 1)], 0));
    // Una mezcla de ese hidrato con el etano: el hidrato sigue siendo uno.
    d.relate(&set(&[&methanol, &water, &ethane]), Some(Kind::Mixture)).unwrap();
    assert_eq!(kinds(&d), (vec![(Some(Kind::Hydrate), 2), (Some(Kind::Mixture), 1)], 0));
    d.undo();
    d.undo();
    assert_eq!(kinds(&d), (vec![(None, 3)], 0));
    d.redo();
    assert_eq!(kinds(&d).0[0].0, Some(Kind::Hydrate));
    d.relate(&set(&[&water]), None).unwrap();
    assert!(d.relations().is_empty());
}

#[test]
fn what_cannot_be_is_refused_and_changes_nothing() {
    let (mut d, [methanol, water, ethane]) = sheet();
    assert_eq!(d.relate(&set(&[&methanol]), Some(Kind::Adduct)), Err(Refused::OnePiece));
    assert_eq!(d.relate(&set(&[&methanol, &ethane]), Some(Kind::Hydrate)), Err(Refused::NoWater));
    d.edit_atom(water[0], |atom| atom.charge = -1);
    assert_eq!(d.relate(&set(&[&methanol, &water]), Some(Kind::Salt)), Err(Refused::Unbalanced(-1)));
    assert!(d.relations().is_empty());
}

#[test]
fn a_declaration_that_no_longer_fits_is_kept_but_not_used() {
    let (mut d, [methanol, water, ethane]) = sheet();
    d.relate(&set(&[&methanol, &water]), Some(Kind::Hydrate)).unwrap();
    // Crecer no le quita ser la misma pieza.
    let more = d.add_atom(Atom::new("C", -40.0, 0.0));
    d.add_bond(Bond::new(more, methanol[0]));
    assert_eq!(kinds(&d).1, 0);
    // El agua pasa a ser metanol: ya no es un hidrato.
    d.begin("Sustituir");
    let carbon = d.add_atom(Atom::new("C", 40.0, 100.0));
    d.add_bond(Bond::new(carbon, water[0]));
    d.commit();
    assert_eq!(kinds(&d), (vec![(None, 3)], 1));
    d.undo();
    assert_eq!(kinds(&d).1, 0);
    // Borrada, y otra en su sitio que puede heredar el número.
    d.remove_atom(water[0]);
    assert_eq!(kinds(&d).1, 1);
    d.add_atom(Atom::new("O", 0.0, 100.0));
    assert_eq!(kinds(&d).1, 1, "la nueva no es la que se declaró");
    d.undo();
    d.undo();
    assert_eq!(kinds(&d).1, 0);
    // Unida a otra, tampoco.
    d.add_bond(Bond::new(methanol[1], ethane[0]));
    assert_eq!(kinds(&d).1, 0, "el etano no estaba declarado");
    d.add_bond(Bond::new(water[0], ethane[1]));
    assert_eq!(kinds(&d).1, 1);
}

#[test]
fn it_travels_with_the_file_and_with_a_whole_copy() {
    let (mut d, [methanol, water, ethane]) = sheet();
    let plain = persistence::to_string(&d);
    assert!(!plain.contains("component_relations"), "sin declarar, el archivo es el de siempre");
    d.relate(&set(&[&methanol, &water]), Some(Kind::Solvate)).unwrap();
    let opened = persistence::from_slice(persistence::to_string(&d).as_bytes()).unwrap();
    assert_eq!(opened.relations(), d.relations());
    let copy = |atoms: BTreeSet<AtomId>| {
        let copied = Fragment::capture(&d, &Selection { atoms, ..Selection::default() }).unwrap();
        let mut target = Document::new();
        target.add_atom(Atom::new("N", 0.0, 0.0));
        copied.insert_into(&mut target, 10.0, 10.0);
        kinds(&target)
    };
    assert_eq!(copy(set(&[&methanol, &water])), (vec![(Some(Kind::Solvate), 2), (None, 1)], 0));
    assert_eq!(copy(set(&[&methanol, &ethane])), (vec![(None, 3)], 0), "media declaración no dice nada");
    // De una versión posterior: no se entiende, pero no se pierde.
    let strange = persistence::to_string(&d).replace("\"solvate\"", "\"clathrate\"");
    let opened = persistence::from_slice(strange.as_bytes()).unwrap();
    assert!(opened.relations().is_empty());
    assert!(persistence::to_string(&opened).contains("clathrate"));
}
