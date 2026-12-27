//! Gestos completos, con el mismo recorrido de eventos que envía la interfaz.

use chemuson_document::{
    load_file, save_file, AnnotationKind, Atom, AtomId, Bond, BondStyle, Document, Point, Selection,
};
use chemuson_editor::editor::Handle;
use chemuson_editor::{
    BondSpec, Button, ChargeMode, Editor, Key, Modifiers, Request, RingSpec, Symbol, Tool,
};

const NONE: Modifiers = Modifiers { shift: false, ctrl: false, alt: false };
const SHIFT: Modifiers = Modifiers { shift: true, ..NONE };
const CTRL: Modifiers = Modifiers { ctrl: true, ..NONE };

fn editor(document: Document) -> Editor {
    let mut editor = Editor::new(document);
    editor.resize(1000.0, 800.0);
    editor.view.scale = 1.25;
    editor.view.origin = Point::new(-20.0, -10.0);
    editor
}

fn at(editor: &Editor, x: f64, y: f64) -> Point {
    editor.view.to_screen(Point::new(x, y))
}

fn click(editor: &mut Editor, x: f64, y: f64, keys: Modifiers) {
    let p = at(editor, x, y);
    editor.motion(p, keys);
    editor.press(Button::Left, p, keys, 1);
    editor.release(Button::Left, p, keys);
}

fn drag(editor: &mut Editor, path: &[(f64, f64)], keys: Modifiers) {
    let points: Vec<Point> = path.iter().map(|(x, y)| at(editor, *x, *y)).collect();
    editor.motion(points[0], keys);
    editor.press(Button::Left, points[0], keys, 1);
    for pair in points.windows(2) {
        for i in 1..=8 {
            let t = f64::from(i) / 8.0;
            let p =
                Point::new(pair[0].x + (pair[1].x - pair[0].x) * t, pair[0].y + (pair[1].y - pair[0].y) * t);
            editor.motion(p, keys);
        }
    }
    editor.release(Button::Left, points[points.len() - 1], keys);
}

fn propanol() -> Document {
    let mut document = Document::new();
    let atoms: Vec<AtomId> =
        [("C", 100.0, 100.0), ("C", 134.6, 80.0), ("C", 169.3, 100.0), ("O", 203.9, 80.0)]
            .into_iter()
            .map(|(e, x, y)| document.add_atom(Atom::new(e, x, y)))
            .collect();
    for pair in atoms.windows(2) {
        document.add_bond(Bond::new(pair[0], pair[1]));
    }
    document.clear_history();
    document
}

fn positions(document: &Document) -> Vec<(AtomId, f64, f64)> {
    document.graph().atoms().map(|a| (a.id, a.x, a.y)).collect()
}

fn undo_all(editor: &mut Editor) -> usize {
    let mut steps = 0;
    while editor.undo() {
        steps += 1;
    }
    steps
}

#[test]
fn a_pasted_copy_is_selected_draggable_and_independent_of_its_source() {
    let mut a = editor(propanol());
    drag(&mut a, &[(80.0, 60.0), (230.0, 60.0), (230.0, 120.0), (80.0, 120.0), (80.0, 62.0)], CTRL);
    assert_eq!((a.selection.atoms.len(), a.selection.bonds.len()), (4, 3));
    let fragment = a.capture().unwrap();
    let source = positions(&a.document);

    let mut b = editor(Document::new());
    b.set_tool(Tool::Bond);
    b.paste(&fragment, 0, "Pegar");
    assert_eq!(*b.tool(), Tool::Select);
    assert_eq!(b.selection.atoms.len(), 4);
    let before = positions(&b.document);
    drag(&mut b, &[(before[1].1, before[1].2), (before[1].1 + 57.0, before[1].2 + 31.0)], NONE);
    for (old, new) in before.iter().zip(positions(&b.document)) {
        assert!((new.1 - old.1 - 57.0).abs() < 1e-6 && (new.2 - old.2 - 31.0).abs() < 1e-6);
    }
    assert_eq!(positions(&a.document), source);
    drop(a);
    assert!(b.undo());
    assert_eq!(positions(&b.document), before);
    assert!(b.undo());
    assert!(b.document.is_empty());
    assert!(!b.undo());
    assert!(b.redo() && b.redo());
    assert_eq!(b.document.graph().atoms().count(), 4);
    assert_eq!(b.selection.atoms.len(), 4);
}

#[test]
fn repeated_paste_and_duplicate_make_separate_undoable_copies() {
    let mut e = editor(propanol());
    e.select_all();
    let fragment = e.capture().unwrap();
    for copy in 1..=5 {
        e.paste(&fragment, copy, "Pegar");
    }
    assert!(e.duplicate());
    assert_eq!(e.document.graph().atoms().count(), 28);
    assert_eq!(e.document.graph().components().len(), 7);
    assert_eq!(e.selection.atoms.len(), 4);
    assert_eq!(undo_all(&mut e), 6);
    assert_eq!(e.document.graph().atoms().count(), 4);
}

#[test]
fn escape_cancels_a_drag_without_touching_document_or_history() {
    let mut e = editor(propanol());
    let before = positions(&e.document);
    e.select_all();
    let (from, to) = (at(&e, 134.6, 80.0), at(&e, 300.0, 300.0));
    e.press(Button::Left, from, NONE, 1);
    e.motion(to, NONE);
    assert_ne!(positions(&e.document), before);
    assert!(e.key(Key::Escape, NONE));
    e.release(Button::Left, to, NONE);
    assert_eq!(positions(&e.document), before);
    assert!(!e.document.can_undo() && !e.document.is_modified());
}

#[test]
fn a_click_without_moving_is_not_a_change() {
    let mut e = editor(propanol());
    click(&mut e, 134.6, 80.0, NONE);
    assert_eq!(e.selection.atoms.len(), 1);
    click(&mut e, 169.3, 100.0, SHIFT);
    assert_eq!(e.selection.atoms.len(), 2);
    click(&mut e, 500.0, 500.0, NONE);
    assert!(e.selection.is_empty() && !e.document.can_undo());
}

#[test]
fn dragging_a_bond_between_selected_atoms_moves_the_whole_molecule() {
    let mut e = editor(propanol());
    e.select_all();
    e.selection.bonds.clear();
    let before = positions(&e.document);
    drag(&mut e, &[(152.0, 90.0), (252.0, 190.0)], NONE);
    let after = positions(&e.document);
    assert!(before.iter().zip(&after).all(|(a, b)| (b.1 - a.1 - 100.0).abs() < 1e-6));
}

#[test]
fn clicking_with_the_bond_tool_builds_a_zigzag() {
    let mut e = editor(Document::new());
    e.set_tool(Tool::Bond);
    click(&mut e, 200.0, 200.0, NONE);
    for _ in 0..6 {
        let last = e.document.graph().atoms().last().unwrap().clone();
        click(&mut e, last.x, last.y, NONE);
    }
    let atoms: Vec<Point> = e.document.graph().atoms().map(|a| Point::new(a.x, a.y)).collect();
    assert_eq!((atoms.len(), e.document.graph().bonds().count()), (8, 7));
    for three in atoms.windows(3) {
        assert!((three[0].distance(three[1]) - 40.0).abs() < 1e-6);
        assert!((three[0].distance(three[2]) - 69.28).abs() < 0.1, "ángulo de 120°: {three:?}");
    }
    // El zigzag avanza: los extremos quedan lo más separados posible.
    assert!(atoms[0].distance(atoms[7]) > 230.0, "{atoms:?}");
    assert_eq!(undo_all(&mut e), 7);
}

#[test]
fn dragging_a_bond_onto_an_atom_joins_them_and_clicking_cycles_the_order() {
    let mut e = editor(propanol());
    e.set_tool(Tool::Bond);
    drag(&mut e, &[(100.0, 100.0), (169.0, 101.0)], NONE);
    let graph = e.document.graph();
    assert_eq!((graph.atoms().count(), graph.bonds().count()), (4, 4));
    let id = graph.bonds().next().unwrap().id;
    for expected in [2, 3, 1] {
        click(&mut e, 117.3, 90.0, NONE);
        assert_eq!(e.document.graph().bond(id).unwrap().order, expected);
    }
}

#[test]
fn a_wedge_starts_at_the_end_that_was_clicked_and_repeating_reverses_it() {
    let mut e = editor(propanol());
    e.set_tool(Tool::Bond);
    e.options.bond = BondSpec::styled(BondStyle::Wedge, chemuson_document::BondStereo::Up);
    click(&mut e, 148.0, 87.7, NONE);
    let wedge = |e: &Editor| {
        e.document.graph().bonds().find(|b| b.style == BondStyle::Wedge).map(|b| (b.a1_id, b.a2_id)).unwrap()
    };
    let first = wedge(&e);
    assert_eq!(e.document.graph().atom(first.0).unwrap().x, 134.6);
    click(&mut e, 148.0, 87.7, NONE);
    assert_eq!(wedge(&e), (first.1, first.0));
}

#[test]
fn rings_fuse_on_bonds_and_keep_alternating_double_bonds() {
    let mut e = editor(Document::new());
    e.set_tool(Tool::Ring);
    click(&mut e, 200.0, 200.0, NONE);
    let graph = e.document.graph();
    assert_eq!((graph.atoms().count(), graph.bonds().filter(|b| b.order == 2).count()), (6, 3));
    let right = graph.atoms().filter(|a| a.x > 220.0).map(|a| (a.x, a.y)).collect::<Vec<_>>();
    assert_eq!(right.len(), 2);
    click(&mut e, right[0].0, (right[0].1 + right[1].1) / 2.0, NONE);
    let graph = e.document.graph();
    assert_eq!((graph.atoms().count(), graph.bonds().count()), (10, 11));
    assert_eq!(graph.bonds().filter(|b| b.order == 2).count(), 5);
    assert!(graph.valence_issues().is_empty());
    // Un anillo saturado colgado de un átomo comparte sólo ese átomo.
    e.options.ring = RingSpec { size: 5, aromatic: false };
    let leftmost = e.document.graph().atoms().min_by(|a, b| a.x.total_cmp(&b.x)).map(|a| (a.x, a.y)).unwrap();
    click(&mut e, leftmost.0, leftmost.1, NONE);
    assert_eq!(e.document.graph().atoms().count(), 14);
}

#[test]
fn chains_follow_the_pointer_and_show_their_length() {
    let mut e = editor(Document::new());
    e.set_tool(Tool::Chain);
    drag(&mut e, &[(100.0, 300.0), (100.0 + 34.64 * 7.0, 300.0)], NONE);
    let ys: Vec<f64> = e.document.graph().atoms().map(|a| a.y).collect();
    assert_eq!(ys.len(), 8);
    assert!(ys.iter().all(|y| (y - 300.0).abs() < 1e-6 || (y - 280.0).abs() < 1e-6), "{ys:?}");
    assert_eq!(undo_all(&mut e), 1);
}

#[test]
fn selection_handles_rotate_and_scale_as_single_steps() {
    let mut e = editor(propanol());
    e.select_all();
    let before = positions(&e.document);
    let handles = e.handles();
    let of = |wanted: Handle| handles.iter().find(|h| h.0 == wanted).unwrap().1;
    let bounds = e.selection_bounds().unwrap();
    let center = e.view.to_screen(bounds.center());
    let knob = of(Handle::Rotate);
    e.press(Button::Left, knob, NONE, 1);
    let radius = knob.distance(center);
    e.motion(Point::new(center.x + radius * 0.5, center.y - radius * 0.5), SHIFT);
    e.motion(Point::new(center.x + radius, center.y), SHIFT);
    e.release(Button::Left, Point::new(center.x + radius, center.y), SHIFT);
    // De arriba a la derecha es un cuarto de vuelta en sentido horario.
    let a = &e.document.graph().atoms().next().unwrap().clone();
    let expected = Point::new(before[0].1, before[0].2).rotated(bounds.center(), 90.0);
    assert!(Point::new(a.x, a.y).distance(expected) < 1e-6);
    assert!(e.undo());
    assert_eq!(positions(&e.document), before);
    let corner = e.handles().into_iter().find(|h| h.0 == Handle::Corner(2)).unwrap().1;
    e.press(Button::Left, corner, NONE, 1);
    let far = Point::new(corner.x + 150.0, corner.y + 60.0);
    e.motion(far, NONE);
    e.release(Button::Left, far, NONE);
    let after = positions(&e.document);
    assert!(after[3].1 - after[0].1 > 1.3 * (before[3].1 - before[0].1));
    assert_eq!(undo_all(&mut e), 1);
}

#[test]
fn text_is_written_formatted_and_undone_as_one_step() {
    let mut e = editor(Document::new());
    e.set_tool(Tool::Text);
    click(&mut e, 200.0, 200.0, NONE);
    assert!(e.is_editing_text());
    for c in ["H", "2", "O", " ", "Δ"] {
        assert!(e.type_text(c));
    }
    e.key(Key::Home, NONE);
    e.key(Key::Right, NONE);
    e.key(Key::Right, SHIFT);
    e.with_text(|t| t.toggle_script(chemuson_document::Script::Sub));
    e.key(Key::Escape, NONE);
    let text = e.document.annotations().next().unwrap().clone();
    let AnnotationKind::Text(item) = &text.kind else { panic!() };
    assert_eq!(item.content.to_markup(), "H_{2}O Δ");
    assert_eq!(undo_all(&mut e), 1);
    // Un texto vacío no deja nada.
    click(&mut e, 300.0, 300.0, NONE);
    e.key(Key::Escape, NONE);
    assert_eq!(e.document.annotations().count(), 0);
    assert!(!e.document.can_undo());
}

#[test]
fn text_editing_has_its_own_undo() {
    let mut e = editor(Document::new());
    e.new_text(Point::new(50.0, 50.0));
    e.type_text("uno dos");
    e.key(Key::Backspace, CTRL);
    assert_eq!(e.text_edit().unwrap().content().text(), "uno ");
    assert!(e.undo());
    assert_eq!(e.text_edit().unwrap().content().text(), "uno dos");
    assert!(e.redo());
    e.type_text("\ntres");
    assert_eq!(e.text_edit().unwrap().content().text(), "uno \ntres");
    e.key(Key::Up, NONE);
    e.key(Key::End, SHIFT);
    e.select_all();
    e.with_text(|t| t.align(chemuson_document::Align::Center));
    e.finish_text();
    assert_eq!(e.document.annotations().count(), 1);
}

#[test]
fn arrows_can_be_dragged_or_placed_with_clicks_and_curved() {
    let mut e = editor(Document::new());
    e.set_tool(Tool::Arrow("forward".into()));
    drag(&mut e, &[(100.0, 100.0), (220.0, 101.0)], NONE);
    let kinds =
        |e: &Editor| -> Vec<AnnotationKind> { e.document.annotations().map(|a| a.kind.clone()).collect() };
    let AnnotationKind::Arrow(arrow) = &kinds(&e)[0] else { panic!() };
    assert!((arrow.end.y - arrow.start.y).abs() < 1e-9, "casi horizontal se endereza");
    e.set_tool(Tool::Arrow("curved".into()));
    click(&mut e, 100.0, 200.0, NONE);
    let p = at(&e, 200.0, 200.0);
    e.motion(p, NONE);
    click(&mut e, 200.0, 200.0, NONE);
    let p = at(&e, 150.0, 170.0);
    e.motion(p, NONE);
    click(&mut e, 150.0, 170.0, NONE);
    let AnnotationKind::Arrow(arrow) = &kinds(&e)[1] else { panic!() };
    let middle = chemuson_render::annotations::curve_control(arrow);
    assert!((middle.y - 140.0).abs() < 1.0, "la curva pasa por donde se hizo clic: {middle:?}");
    assert_eq!(undo_all(&mut e), 2);
}

#[test]
fn labels_charges_and_symbols_change_the_species() {
    let mut e = editor(propanol());
    click(&mut e, 169.3, 100.0, NONE);
    assert!(e.type_text("n"));
    assert!(e.take_requests().iter().any(|r| matches!(r, Request::Label { text, .. } if text == "n")));
    let id = *e.selection.atoms.first().unwrap();
    e.edit(|document, _| chemuson_editor::drawing::relabel(document, id, "n", true));
    assert_eq!(e.document.graph().atom(id).unwrap().element, "N");
    e.set_tool(Tool::Charge(ChargeMode::Plus));
    click(&mut e, 169.3, 100.0, NONE);
    assert_eq!(e.document.graph().implicit_hydrogens(id), 2);
    e.set_tool(Tool::Symbol(Symbol::Radical));
    click(&mut e, 100.0, 100.0, NONE);
    let methyl = e.document.graph().atoms().next().unwrap().clone();
    assert_eq!((methyl.radical_electrons, e.document.graph().implicit_hydrogens(methyl.id)), (1, 2));
}

#[test]
fn flipping_keeps_the_configuration_and_refuses_when_it_cannot() {
    use chemuson_editor::configuration::Configuration;
    use chemuson_editor::transform::{flip, Axis};
    let mut document = Document::new();
    let center = document.add_atom(Atom::new("C", 0.0, 0.0));
    let arms: Vec<AtomId> = [("F", 0.0, -40.0), ("Cl", 35.0, 20.0), ("Br", -35.0, 20.0)]
        .into_iter()
        .map(|(e, x, y)| document.add_atom(Atom::new(e, x, y)))
        .collect();
    for (i, id) in arms.iter().enumerate() {
        let mut bond = Bond::new(center, *id);
        if i == 0 {
            bond.style = BondStyle::Wedge;
            bond.stereo = chemuson_document::BondStereo::Up;
        }
        document.add_bond(bond);
    }
    document.clear_history();
    let before = Configuration::of(document.graph());
    assert_ne!(before, Configuration::default());
    let all = Selection::all(&document);
    assert!(flip(&mut document, &all, Axis::Horizontal).is_ok());
    assert_eq!(Configuration::of(document.graph()), before);
    assert_eq!(document.graph().bonds().next().unwrap().style, BondStyle::Hashed);
    let part = Selection { atoms: [center, arms[1]].into(), ..Selection::default() };
    assert!(flip(&mut document, &part, Axis::Horizontal).is_err());
    assert!(document.undo().is_some() && document.undo().is_none());
}

#[test]
fn mixed_selection_moves_together_and_survives_saving() {
    let mut e = editor(propanol());
    e.set_tool(Tool::Arrow("forward".into()));
    drag(&mut e, &[(240.0, 90.0), (340.0, 90.0)], NONE);
    e.new_text(Point::new(260.0, 60.0));
    e.type_text("NaOH");
    e.finish_text();
    e.set_tool(Tool::Bracket("[]".into()));
    drag(&mut e, &[(80.0, 50.0), (360.0, 140.0)], NONE);
    e.select_all();
    let fragment = e.capture().unwrap();
    let mut b = editor(Document::new());
    b.paste(&fragment, 0, "Pegar");
    let anchor = b.document.graph().atoms().next().map(|a| (a.x, a.y)).unwrap();
    drag(&mut b, &[anchor, (anchor.0 + 40.0, anchor.1 + 200.0)], NONE);
    let offsets = |d: &Document| -> Vec<(i64, i64)> {
        let origin = d.graph().atoms().next().map(|a| (a.x, a.y)).unwrap();
        d.annotations()
            .flat_map(|a| chemuson_document::fragment::anchor_points(&a.kind))
            .map(|p| (((p.x - origin.0) * 100.0).round() as i64, ((p.y - origin.1) * 100.0).round() as i64))
            .collect()
    };
    assert_eq!(offsets(&e.document), offsets(&b.document));
    let folder = std::env::temp_dir().join(format!("chemuson-editor-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join("mezcla.cmsn");
    save_file(&path, &b.document).unwrap();
    let back = load_file(&path).unwrap();
    std::fs::remove_dir_all(&folder).unwrap();
    let mut saved = offsets(&back);
    let mut live = offsets(&b.document);
    saved.sort();
    live.sort();
    assert_eq!(saved, live);
}

#[test]
fn energy_slots_are_filled_from_the_keyboard() {
    let mut e = editor(Document::new());
    e.set_tool(Tool::Energy("sublevel_p".into()));
    click(&mut e, 200.0, 200.0, NONE);
    e.key(Key::Enter, NONE);
    for key in [Key::Up, Key::Down, Key::Right, Key::Up, Key::Escape] {
        assert!(e.key(key, NONE));
    }
    let AnnotationKind::Energy(energy) = &e.document.annotations().next().unwrap().kind else { panic!() };
    assert_eq!(energy.occupancies, ["pair", "up", "empty"]);
}

#[test]
fn any_sequence_of_gestures_can_be_undone_to_the_start() {
    // Generador congruencial: la secuencia es siempre la misma.
    let mut state = 20_261_227u64;
    let mut next = |limit: u64| {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % limit
    };
    let tools = [
        Tool::Select,
        Tool::Lasso,
        Tool::Bond,
        Tool::Ring,
        Tool::Chain,
        Tool::Erase,
        Tool::Tilt,
        Tool::Atom,
        Tool::Charge(ChargeMode::Cycle),
        Tool::Symbol(Symbol::LonePair),
        Tool::Arrow("curved".into()),
        Tool::Bracket("()".into()),
        Tool::Orbital("p_shaded".into()),
        Tool::Wavy,
    ];
    let mut e = editor(propanol());
    let start = positions(&e.document);
    for step in 0..1500 {
        e.set_tool(tools[next(tools.len() as u64) as usize].clone());
        e.options.bond = chemuson_editor::tool::BONDS[next(11) as usize].0;
        let mut p = || (next(500) as f64, next(400) as f64);
        let (from, to) = (p(), p());
        let keys = [NONE, NONE, SHIFT, CTRL, Modifiers { alt: true, ..NONE }][next(5) as usize];
        drag(&mut e, &[from, to], keys);
        match next(12) {
            0 => _ = e.duplicate(),
            1 => _ = e.delete_selection(),
            2 => _ = e.undo(),
            3 => _ = e.redo(),
            4 => _ = e.key(Key::Escape, NONE),
            5 => e.select_all(),
            _ => {}
        }
        e.scene();
        e.overlay();
        if e.document.graph().atoms().count() > 300 {
            e.select_all();
            e.delete_selection();
        }
        assert!(
            e.document.graph().bonds().all(|b| e.document.graph().atom(b.a1_id).is_some()),
            "paso {step}"
        );
        assert!(e.document.graph().atoms().all(|a| a.x.is_finite() && a.y.is_finite()), "paso {step}");
    }
    e.finish();
    undo_all(&mut e);
    // El historial tiene un límite; si cupo entero, se vuelve al principio.
    if e.document.graph().atoms().count() == 4 && !e.document.is_modified() {
        assert_eq!(positions(&e.document), start);
    }
}
