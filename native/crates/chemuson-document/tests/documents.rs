//! Documentos históricos, historial transaccional y copia entre documentos.

use std::path::PathBuf;

use chemuson_document::annotation::*;
use chemuson_document::persistence::{from_slice, from_value, to_string, to_value};
use chemuson_document::richtext::{RichText, Script, TextStyle};
use chemuson_document::*;
use serde_json::{json, Value};

fn fixtures() -> Vec<PathBuf> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures");
    let mut files: Vec<PathBuf> = std::fs::read_dir(root)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "cmsn"))
        .collect();
    files.sort();
    assert!(files.len() >= 10);
    files
}

/// Todo lo que había en `old` sigue igual en `new`, salvo las excepciones.
fn assert_preserved(path: &str, old: &Value, new: &Value) {
    match (old, new) {
        (Value::Object(a), Value::Object(b)) => {
            for (key, value) in a {
                let found = b.get(key).unwrap_or(&Value::Null);
                assert_preserved(&format!("{path}/{key}"), value, found);
            }
        }
        (Value::Array(a), Value::Array(b)) => {
            assert_eq!(a.len(), b.len(), "{path}");
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                assert_preserved(&format!("{path}/{i}"), x, y);
            }
        }
        (Value::Number(a), Value::Number(b)) => assert_eq!(a.as_f64(), b.as_f64(), "{path}"),
        _ => assert_eq!(old, new, "{path}"),
    }
}

#[test]
fn historic_documents_survive_a_round_trip() {
    for path in fixtures() {
        let original: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        let document = load_file(&path).unwrap();
        assert!(!document.is_modified());
        let saved = to_value(&document);
        assert_preserved(path.file_name().unwrap().to_str().unwrap(), &original, &saved);
        let again = from_slice(to_string(&document).as_bytes()).unwrap();
        assert_eq!(to_value(&again), saved, "{path:?}");
    }
}

fn sample() -> Value {
    json!({
        "application": "Chemuson", "version": "0.1.0", "futuro": {"clave": [1, 2]},
        "model": {"atoms": [
            {"id": 1, "element": "C", "x": 0.0, "y": 0.0, "campo_nuevo": "sí"},
            {"id": 2, "element": "O", "x": 40, "y": 0, "charge": 0, "formal_charge": -1, "isotope": 18},
            {"id": 7, "element": "NH2", "x": 0, "y": 40}],
          "bonds": [{"id": 3, "a1_id": 1, "a2_id": 2, "type": "wedge", "stereo": "up"},
                    {"id": 4, "a1_id": 1, "a2_id": 7, "order": 1}],
          "_next_atom_id": 12, "_next_bond_id": 9},
        "canvas": {"settings": {"bond_length": 30.0, "ajuste_futuro": true},
          "annotations": {
            "arrows": [{"kind": "forward", "start": {"x": 1, "y": 2}, "end": {"x": 30, "y": 2}, "opacity": 0.5, "raro": 3}],
            "text_items": [{"text": "H2O", "x": 5, "y": 6, "font": "Arial,12,-1,5,700,1,0,0,0,0,0,0,0,0,0,1",
                "color": "#112233", "text_width": -1.0, "rotation": 0.0,
                "html": "<html><head><style>p{}</style></head><body style=\" font-family:'Arial'; font-size:12pt;\"><p align=\"center\"><span style=\" font-weight:700;\">H</span><span style=\" vertical-align:sub;\">2</span>O &alpha; &#945;</p>\n<p style=\"-qt-paragraph-type:empty;\"><br /></p></body></html>"}],
            "plates": [{"type": "TLCPlateItem", "pos": [10, 20], "width": 180, "height": 220, "lanes": 3}],
            "wavy_anchors": [{"anchor_id": 2, "angle": 0.5, "length": 20, "bond_id": 3}],
            "hologramas": [{"x": 1}]},
          "label_anchors": {"7": "N"}},
        "stereo_convention": "chemuson_qt_y_down_v1", "stereo_ez_convention": "chemuson_ez_declared_v1"
    })
}

#[test]
fn unknown_fields_are_kept_and_simple_labels_are_normalized() {
    let document = from_value(sample()).unwrap();
    let graph = document.graph();
    assert_eq!(graph.atom(2).unwrap().charge, -1);
    let amine = graph.atom(7).unwrap();
    assert_eq!((amine.element.as_str(), amine.group_h_cap, amine.no_implicit), ("N", Some(2), true));
    assert_eq!(graph.bond(3).unwrap().style, BondStyle::Wedge);
    let saved = to_value(&document);
    assert_eq!(saved["futuro"], json!({"clave": [1, 2]}));
    assert_eq!(saved["model"]["atoms"][0]["campo_nuevo"], "sí");
    assert_eq!(saved["canvas"]["settings"]["ajuste_futuro"], true);
    assert_eq!(saved["canvas"]["annotations"]["hologramas"], json!([{"x": 1}]));
    assert_eq!(saved["canvas"]["annotations"]["arrows"][0]["raro"], 3);
    assert_eq!(saved["model"]["_next_atom_id"], 12);
}

/// La versión anterior cuenta las líneas de la cuadrícula con `range()`, que no
/// admite decimales: el tamaño de la hoja se guarda entero.
#[test]
fn the_paper_size_is_written_without_a_decimal_point() {
    let mut document = from_value(sample()).unwrap();
    let saved = to_value(&document);
    assert!(saved["canvas"]["settings"]["paper_width"].is_i64(), "ancho con decimales");
    assert!(saved["canvas"]["settings"]["paper_height"].is_i64(), "alto con decimales");
    assert_eq!(saved["canvas"]["settings"]["paper_width"], 800);

    // Una hoja a medias conserva su medida exacta.
    document.edit_settings(|settings| settings.paper_width = 816.5);
    let saved = to_value(&document);
    assert_eq!(saved["canvas"]["settings"]["paper_width"], 816.5);
}

#[test]
fn rich_text_is_read_from_qt_html() {
    let document = from_value(sample()).unwrap();
    let text = document
        .annotations()
        .find_map(|a| match &a.kind {
            AnnotationKind::Text(t) => Some(t.clone()),
            _ => None,
        })
        .unwrap();
    assert_eq!(text.content.text(), "H2O &alpha; α\n");
    let runs = &text.content.paragraphs[0].runs;
    assert!(runs[0].style.bold);
    assert_eq!(runs[1].style.script, Script::Sub);
    let again = RichText::from_html(&text.content.to_html(), TextStyle::default());
    assert_eq!(again.text(), text.content.text());
    assert_eq!(again.paragraphs[0].runs, *runs);
    let markup = text.content.to_markup();
    assert_eq!(text.content.from_markup(&markup).paragraphs, text.content.paragraphs);
}

#[test]
fn damaged_files_are_rejected_with_a_clear_message() {
    for (bytes, expected) in [
        (&b"{\"application\": \"Chemuson\", \"model\": {"[..], "incompleto"),
        (b"\x00\x01", "dañado"),
        (b"[]", "no es un documento"),
        (b"{\"application\": \"Otra\"}", "no es un documento"),
        (
            br#"{"application":"Chemuson","model":{"atoms":[{"id":1,"element":"C","x":0,"y":0}],"bonds":[{"id":1,"a1_id":1,"a2_id":5}]}}"#,
            "no existen",
        ),
        (
            br#"{"application":"Chemuson","model":{"atoms":[{"id":1,"x":0,"y":0}]}}"#,
            "element",
        ),
    ] {
        let message = from_slice(bytes).unwrap_err().to_string();
        assert!(message.contains(expected), "{message}");
    }
    // Un campo opcional dañado no impide abrir el documento.
    let mut value = sample();
    value["model"]["atoms"][0]["isotope"] = json!("trece");
    let document = from_value(value).unwrap();
    assert_eq!(document.graph().atom(1).unwrap().isotope, None);
}

#[test]
fn saving_is_atomic() {
    let dir = std::env::temp_dir().join(format!("chemuson-ñ-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("ruta sintética ⇌.cmsn");
    let mut document = from_value(sample()).unwrap();
    save_file(&path, &document).unwrap();
    document.remove_atom(1);
    save_file(&path, &document).unwrap();
    assert_eq!(load_file(&path).unwrap().graph().atoms().len(), 2);
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
    assert!(save_file(&dir.join("no/existe.cmsn"), &document).is_err());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Contenido sin contadores ni historial.
fn content(document: &Document) -> Value {
    let mut value = to_value(document);
    let model = value["model"].as_object_mut().unwrap();
    model.remove("_next_atom_id");
    model.remove("_next_bond_id");
    value
}

#[test]
fn undo_and_redo_restore_the_exact_content() {
    let mut document = from_value(sample()).unwrap();
    let mut states = vec![content(&document)];
    let all = Selection::all(&document);
    document.rotate(&all, Point::new(3.0, 4.0), 33.0);
    states.push(content(&document));
    document.remove_atom(2);
    states.push(content(&document));
    let id = document.add_atom(Atom::new("N", 9.0, 9.0));
    states.push(content(&document));
    document.add_bond(Bond::new(1, id).with_order(2)).unwrap();
    states.push(content(&document));
    document.edit_settings(|s| s.show_carbons = true);
    states.push(content(&document));
    for state in states.iter().rev().skip(1) {
        document.undo().unwrap();
        assert_eq!(content(&document), *state);
    }
    assert!(document.undo().is_none() && !document.is_modified());
    for state in &states[1..] {
        document.redo().unwrap();
        assert_eq!(content(&document), *state);
    }
}

#[test]
fn a_gesture_is_one_step_and_cancelling_leaves_no_trace() {
    let mut document = from_value(sample()).unwrap();
    let before = content(&document);
    let all = Selection::all(&document);
    document.begin("Mover");
    for _ in 0..50 {
        document.translate(&all, 1.0, 0.5);
    }
    document.commit();
    assert_eq!(document.undo_name(), Some("Mover"));
    document.undo();
    assert_eq!(content(&document), before);
    assert!(!document.can_undo());

    document.begin("Mover");
    document.translate(&all, 10.0, 10.0);
    document.remove_atom(1);
    document.rollback();
    assert_eq!(content(&document), before);
    assert!(!document.can_undo() && !document.is_modified());

    let failed: Result<(), &str> = document.transact("Falla", |doc| {
        doc.remove_atom(1);
        Err("no")
    });
    assert!(failed.is_err());
    assert_eq!(content(&document), before);
}

#[test]
fn modified_state_follows_the_saved_step() {
    let mut document = Document::new();
    document.add_atom(Atom::new("C", 0.0, 0.0));
    document.mark_saved();
    document.add_atom(Atom::new("C", 1.0, 0.0));
    assert!(document.is_modified());
    document.undo();
    assert!(!document.is_modified());
    document.undo();
    assert!(document.is_modified());
    document.add_atom(Atom::new("C", 5.0, 0.0));
    document.undo();
    assert!(document.is_modified(), "el estado guardado ya no es alcanzable");
}

#[test]
fn a_pasted_copy_is_independent() {
    let mut source = from_value(sample()).unwrap();
    let fragment = Fragment::capture(&source, &Selection::all(&source)).unwrap();
    let fragment = Fragment::from_json(fragment.to_json().as_bytes()).unwrap();
    source.remove_atom(1);
    drop(source);

    let mut target = Document::new();
    for _ in 0..5 {
        target.add_atom(Atom::new("C", 500.0, 500.0));
    }
    let before = content(&target);
    let first = fragment.insert_into(&mut target, 100.0, 0.0);
    let second = fragment.insert_into(&mut target, 200.0, 0.0);
    assert_eq!((first.atoms.len(), first.bonds.len(), first.annotations.len()), (3, 2, 4));
    assert!(first.atoms.is_disjoint(&second.atoms) && first.bonds.is_disjoint(&second.bonds));
    let ys: Vec<f64> = first.atoms.iter().map(|id| target.graph().atom(*id).unwrap().y).collect();
    assert_eq!(ys, [0.0, 0.0, 40.0]);
    for id in &first.annotations {
        if let AnnotationKind::Wavy(wavy) = &target.annotation(*id).unwrap().kind {
            assert!(first.atoms.contains(&wavy.atom) && first.bonds.contains(&wavy.bond.unwrap()));
        }
    }
    assert!(first.atoms.iter().any(|id| target.label_anchors().contains_key(id)));
    target.translate(&first, 5.0, 5.0);
    target.undo();
    target.undo();
    target.undo();
    assert_eq!(content(&target), before);
    target.redo();
    assert_eq!(target.graph().atoms().len(), 8);
}

#[test]
fn a_copy_without_its_wedge_loses_the_descriptor() {
    let mut document = Document::new();
    let ids: Vec<AtomId> = ["C", "O", "N", "F"]
        .iter()
        .enumerate()
        .map(|(i, e)| document.add_atom(Atom::new(*e, i as f64 * 40.0, 0.0)))
        .collect();
    for (i, id) in ids[1..].iter().enumerate() {
        let mut bond = Bond::new(ids[0], *id);
        if i == 0 {
            bond.style = BondStyle::Wedge;
            bond.stereo = BondStereo::Up;
        }
        document.add_bond(bond);
    }
    document.edit_atom(ids[0], |atom| atom.stereo_cip = Some("R".into()));
    let copy = |keep: &[usize]| {
        let selection = Selection { atoms: keep.iter().map(|i| ids[*i]).collect(), ..Selection::default() };
        let fragment = Fragment::capture(&document, &selection).unwrap();
        let cip = fragment.document().graph().atoms().next().unwrap().stereo_cip.clone();
        cip
    };
    assert_eq!(copy(&[0, 1, 2, 3]).as_deref(), Some("R"));
    assert_eq!(copy(&[0, 1, 2]).as_deref(), Some("R"));
    assert_eq!(copy(&[0, 2, 3]), None);
}

#[test]
fn valence_rules_match_the_python_model() {
    let mut document = Document::new();
    let mut place = |element: &str| document.add_atom(Atom::new(element, 0.0, 0.0));
    let ring: Vec<AtomId> = ["N", "C", "C", "C", "C"].iter().map(|e| place(e)).collect();
    let (ammonium, oxide, iron, sulfur) = (place("N"), place("O"), place("Fe"), place("S"));
    for i in 0..5 {
        let mut bond = Bond::new(ring[i], ring[(i + 1) % 5]);
        bond.is_aromatic = true;
        document.add_bond(bond).unwrap();
    }
    document.edit_atom(ammonium, |a| a.charge = 1);
    document.edit_atom(oxide, |a| a.charge = -1);
    let graph = document.graph();
    let hydrogens = |id| graph.implicit_hydrogens(id);
    assert_eq!(hydrogens(ring[0]), 1, "pirrol");
    assert_eq!(hydrogens(ring[1]), 1);
    assert_eq!((hydrogens(ammonium), hydrogens(oxide), hydrogens(iron), hydrogens(sulfur)), (4, 1, 0, 2));
    let mut radical = Document::new();
    let methyl = radical.add_atom(Atom::new("C", 0.0, 0.0));
    radical.edit_atom(methyl, |a| a.radical_electrons = 1);
    assert_eq!(radical.graph().implicit_hydrogens(methyl), 3);
    assert!(radical.graph().valence_issues().is_empty());
    assert_eq!(graph.ring_bonds().len(), 5);
    assert_eq!(graph.components().len(), 5);
}

#[test]
fn legacy_wedges_keep_their_pending_decision() {
    let mut value = sample();
    value.as_object_mut().unwrap().remove("stereo_convention");
    let mut document = from_value(value).unwrap();
    assert_eq!(document.stereo().pending_reviews.len(), 1);
    assert!(!document.stereo().convention_current);
    let saved = to_value(&document);
    assert!(saved.get("stereo_convention").is_none());
    assert_eq!(saved["stereo_pending"][0]["wedge_atoms"], json!([1]));
    let copy = Fragment::capture(&document, &Selection::all(&document)).unwrap();
    let mut target = Document::new();
    copy.insert_into(&mut target, 0.0, 0.0);
    assert_eq!(target.stereo().pending_reviews.len(), 1);
    document.remove_atom(1);
    let left = stereo::reconcile_reviews(document.graph(), &document.stereo().pending_reviews);
    assert!(left.is_empty());
}

#[test]
fn fused_and_heteroaromatic_atoms_are_not_valence_errors() {
    let ring = |elements: &[&str], doubles: &[usize]| {
        let mut document = Document::new();
        let ids: Vec<_> = elements.iter().map(|e| document.add_atom(Atom::new(*e, 0.0, 0.0))).collect();
        for i in 0..ids.len() {
            let mut bond = Bond::new(ids[i], ids[(i + 1) % ids.len()]);
            bond.is_aromatic = true;
            bond.order = if doubles.contains(&i) { 2 } else { 1 };
            document.add_bond(bond);
        }
        (document, ids)
    };
    let (furan, _) = ring(&["O", "C", "C", "C", "C"], &[1, 3]);
    assert!(furan.graph().valence_issues().is_empty());
    let (mut naphthalene, ids) = ring(&["C"; 10], &[0, 2, 4, 6, 8]);
    let mut shared = Bond::new(ids[0], ids[5]);
    shared.is_aromatic = true;
    naphthalene.add_bond(shared);
    assert!(naphthalene.graph().valence_issues().is_empty());
    let extra = naphthalene.add_atom(Atom::new("C", 1.0, 1.0));
    naphthalene.add_bond(Bond::new(ids[0], extra));
    assert_eq!(naphthalene.graph().valence_issues().len(), 1);
}

/// Los números van por molécula, no cambian al copiar una parte y sólo se
/// escriben en el archivo si se usan.
#[test]
fn numbers_survive_copying_and_saving() {
    use chemuson_document::numbering::Numbering;
    let mut d = Document::new();
    let mut ids = Vec::new();
    for x in [300.0, 0.0] {
        for step in 0..3 {
            ids.push(d.add_atom(Atom::new("C", x + 30.0 * f64::from(step), 0.0)));
        }
        let n = ids.len();
        d.add_bond(Bond::new(ids[n - 3], ids[n - 2]));
        d.add_bond(Bond::new(ids[n - 2], ids[n - 1]));
    }
    let plain = chemuson_document::persistence::to_value(&d);
    assert!(!plain.to_string().contains("numbering"));
    d.edit_settings(|s| s.numbering = Numbering::Both);
    let numbers = d.numbers();
    assert_eq!(numbers.structures[&ids[0]], 2);
    assert_eq!(numbers.structures[&ids[3]], 1);
    assert_eq!((numbers.atoms[&ids[3]], numbers.atoms[&ids[5]]), (1, 3));

    let part = Selection { atoms: [ids[1], ids[2]].into(), ..Selection::default() };
    let copy = chemuson_document::Fragment::capture(&d, &part).unwrap();
    let copied = copy.document().numbers();
    assert_eq!(copied.atoms.values().copied().collect::<Vec<_>>(), [2, 3]);
    assert!(copied.structures.values().all(|n| *n == 2));
    assert!(chemuson_document::persistence::to_value(&d).to_string().contains("\"numbering\":\"both\""));
}

#[test]
fn a_benzene_drawn_with_wedges_keeps_its_hydrogens() {
    // Dibujo en perspectiva: dos de los seis enlaces son cuñas y, como tales,
    // llegaron sin la marca aromática que llevan los demás.
    let mut document = Document::new();
    let ring: Vec<AtomId> =
        (0..6).map(|i| document.add_atom(Atom::new("C", f64::from(i) * 40.0, 0.0))).collect();
    for i in 0..6 {
        let mut bond = Bond::new(ring[i], ring[(i + 1) % 6]).with_order(if i % 2 == 0 { 2 } else { 1 });
        if i == 3 || i == 5 {
            bond.style = BondStyle::Wedge;
            bond.stereo = BondStereo::Up;
        } else {
            bond.is_aromatic = true;
        }
        document.add_bond(bond).unwrap();
    }
    let graph = document.graph();
    for (i, id) in ring.iter().enumerate() {
        assert_eq!(graph.bond_order_sum(*id), 3.0, "la valencia del carbono {i} no es entera");
        assert_eq!(graph.implicit_hydrogens(*id), 1, "el carbono {i} se quedó sin hidrógeno");
    }
    let issues: Vec<String> =
        graph.valence_issues().iter().map(|issue| format!("{:?}", issue.problem)).collect();
    assert_eq!(issues, Vec::<String>::new(), "avisos de valencia en un benceno correcto");
}

#[test]
fn a_naphthalene_without_kekule_orders_keeps_its_fusion_carbons_bare() {
    // Naftaleno escrito en forma puramente aromática: los diez enlaces llevan
    // la marca y ninguno declara un orden doble. Los dos carbonos de unión
    // tienen tres vecinos aromáticos y no llevan hidrógeno.
    let mut document = Document::new();
    let atoms: Vec<AtomId> =
        (0..10).map(|i| document.add_atom(Atom::new("C", f64::from(i) * 40.0, 0.0))).collect();
    // Dos anillos que comparten el enlace 8–9.
    let edges = [(0, 1), (1, 2), (2, 3), (3, 8), (8, 9), (9, 0), (8, 4), (4, 5), (5, 6), (6, 7), (7, 9)];
    for (a, b) in edges {
        let mut bond = Bond::new(atoms[a], atoms[b]);
        bond.is_aromatic = true;
        document.add_bond(bond).unwrap();
    }
    let graph = document.graph();
    let fusion = [atoms[8], atoms[9]];
    for id in fusion {
        assert_eq!(graph.implicit_hydrogens(id), 0, "un carbono de fusión no lleva hidrógeno");
    }
    for (i, id) in atoms.iter().enumerate().filter(|(i, _)| !matches!(i, 8 | 9)) {
        assert_eq!(graph.implicit_hydrogens(*id), 1, "al carbono {i} del borde le falta su hidrógeno");
    }
    let hydrogens: i32 = atoms.iter().map(|id| graph.implicit_hydrogens(*id)).sum();
    assert_eq!(hydrogens, 8, "el naftaleno es C10H8");
}

#[test]
fn a_lone_halogen_is_asked_about_instead_of_corrected() {
    use chemuson_document::graph::ValenceProblem;

    // Un cloro dibujado solo: podría ser HCl, Cl⁻ o Cl•. ChemUSON no elige por
    // su cuenta —decisión del propietario— pero tampoco se calla.
    let mut document = Document::new();
    let lone = document.add_atom(Atom::new("Cl", 0.0, 0.0));
    let issues = document.graph().valence_issues();
    assert_eq!(issues.len(), 1, "un cloro suelto merece una pregunta");
    assert_eq!(issues[0].problem, ValenceProblem::Ambiguous);
    assert!(!issues[0].problem.is_severe(), "no es un error, es una pregunta");
    assert_eq!(document.graph().implicit_hydrogens(lone), 0, "no se convierte en HCl");

    // El haluro, el radical y el enlace covalente sí dicen cuál es su estado.
    let mut charged = Document::new();
    let mut anion = Atom::new("Cl", 0.0, 0.0);
    anion.charge = -1;
    charged.add_atom(anion);
    assert!(charged.graph().valence_issues().is_empty(), "el cloruro no tiene nada de raro");

    let mut radical = Document::new();
    let mut dot = Atom::new("Cl", 0.0, 0.0);
    dot.radical_electrons = 1;
    radical.add_atom(dot);
    assert!(radical.graph().valence_issues().is_empty(), "el radical cloro está declarado");

    let mut bound = Document::new();
    let carbon = bound.add_atom(Atom::new("C", 0.0, 0.0));
    let chlorine = bound.add_atom(Atom::new("Cl", 40.0, 0.0));
    bound.add_bond(Bond::new(carbon, chlorine)).unwrap();
    assert!(bound.graph().valence_issues().is_empty(), "un cloro unido no tiene nada que declarar");
    assert_eq!(bound.graph().implicit_hydrogens(carbon), 3, "el cloruro de metilo es CH3Cl");

    let mut hydride = Document::new();
    let mut declared = Atom::new("Cl", 0.0, 0.0);
    declared.explicit_h = Some(1);
    hydride.add_atom(declared);
    assert!(hydride.graph().valence_issues().is_empty(), "un hidrácido escrito no se discute");
}

#[test]
fn a_closed_shell_anion_is_not_missing_anything() {
    // El bromuro y el yoduro son isoelectrónicos con el criptón y el xenón: no
    // comparten nada con nadie. Antes se les reclamaba un enlace.
    for element in ["F", "Cl", "Br", "I"] {
        let mut document = Document::new();
        let mut anion = Atom::new(element, 0.0, 0.0);
        anion.charge = -1;
        document.add_atom(anion);
        let issues = document.graph().valence_issues();
        assert!(issues.is_empty(), "el {element}⁻ no necesita nada: {issues:?}");
    }
    // El xenón solo tampoco, y sus fluoruros siguen siendo posibles.
    let mut document = Document::new();
    let xenon = document.add_atom(Atom::new("Xe", 0.0, 0.0));
    assert!(document.graph().valence_issues().is_empty(), "el xenón atómico existe");
    for i in 0..2 {
        let fluorine = document.add_atom(Atom::new("F", 40.0 * f64::from(i + 1), 0.0));
        document.add_bond(Bond::new(xenon, fluorine)).unwrap();
    }
    assert!(document.graph().valence_issues().is_empty(), "el XeF2 existe");
}

#[test]
fn a_copied_fragment_survives_being_slimmed_down() {
    // Lo que va al portapapeles no lleva sangría ni campos vacíos. Tiene que
    // volver exactamente igual, con todo lo que no es por omisión intacto.
    let mut d = Document::new();
    let a = d.add_atom(Atom::new("C", 0.0, 0.0));
    let b = d.add_atom(Atom::new("N", 34.6, 20.0));
    let c = d.add_atom(Atom::new("O", 69.2, 0.0));
    d.edit_atom(b, |atom| {
        atom.charge = 1;
        atom.isotope = Some(15);
        atom.radical_electrons = 1;
        atom.explicit_h = Some(2);
        atom.stereo_cip = Some("R".into());
        atom.is_explicit = true;
        atom.no_implicit = true;
        atom.sphere_filled = false;
        atom.opacity = Some(0.5);
        atom.r_group_substituents = vec!["Me".into()];
    });
    d.add_bond(Bond::new(a, b));
    let mut double = Bond::new(b, c);
    double.order = 2;
    double.stereo_ez = Some("Z".into());
    double.style = BondStyle::Hashed;
    d.add_bond(double);
    let all = Selection {
        atoms: d.graph().atoms().map(|atom| atom.id).collect(),
        bonds: d.graph().bonds().map(|bond| bond.id).collect(),
        ..Default::default()
    };
    let fragment = Fragment::capture(&d, &all).expect("se pudo copiar");
    let json = fragment.to_json();
    assert!(!json.contains("null"), "el JSON del portapapeles lleva nulos");
    assert!(!json.contains("\\n  "), "el JSON del portapapeles va sangrado");
    let back = Fragment::from_json(json.as_bytes()).expect("se pudo leer");
    let (one, two) = (fragment.document().graph(), back.document().graph());
    assert_eq!(one.atoms().collect::<Vec<_>>(), two.atoms().collect::<Vec<_>>());
    assert_eq!(one.bonds().collect::<Vec<_>>(), two.bonds().collect::<Vec<_>>());
}

#[test]
fn every_historic_document_survives_the_clipboard() {
    // Los documentos de verdad, copiados enteros y leídos de vuelta desde lo
    // que se le ofrece a otro programa.
    for file in fixtures() {
        let document = load_file(&file).expect("se pudo abrir");
        let all = Selection::all(&document);
        let Some(fragment) = Fragment::capture(&document, &all) else { continue };
        let json = fragment.to_json();
        let back = Fragment::from_json(json.as_bytes())
            .unwrap_or_else(|error| panic!("{}: {error:?}", file.display()));
        let (one, two) = (fragment.document(), back.document());
        let name = file.file_name().unwrap_or_default().to_string_lossy();
        assert_eq!(
            one.graph().atoms().collect::<Vec<_>>(),
            two.graph().atoms().collect::<Vec<_>>(),
            "{name}: cambiaron los átomos"
        );
        assert_eq!(
            one.graph().bonds().collect::<Vec<_>>(),
            two.graph().bonds().collect::<Vec<_>>(),
            "{name}: cambiaron los enlaces"
        );
        assert_eq!(one.annotations().count(), two.annotations().count(), "{name}: cambiaron las anotaciones");
    }
}

/// El atajo de los anillos pares no puede cambiar el resultado: con muchos
/// bencenos sueltos no hay nada sin repartir, y en cuanto uno se rompe, el
/// átomo que queda colgado se señala igual que antes.
#[test]
fn the_shortcut_for_even_rings_says_the_same_as_the_solver() {
    // Doce bencenos sueltos, que es por donde entra el atajo.
    let mut document = Document::new();
    let mut rings = Vec::new();
    for ring in 0..12 {
        let ids: Vec<AtomId> =
            (0..6).map(|i| document.add_atom(Atom::new("C", ring as f64 * 3.0, i as f64))).collect();
        for i in 0..6 {
            let mut bond = Bond::new(ids[i], ids[(i + 1) % 6]);
            bond.is_aromatic = true;
            document.add_bond(bond);
        }
        rings.push(ids);
    }
    assert!(document.graph().valence_issues().is_empty(), "doce bencenos se reparten");

    // Y el camino largo sigue ahí para lo que el atajo no cubre: un anillo
    // impar de cinco carbonos neutros no se puede repartir, y se dice.
    let odd: Vec<AtomId> = (0..5).map(|i| document.add_atom(Atom::new("C", 50.0, i as f64))).collect();
    for i in 0..5 {
        let mut bond = Bond::new(odd[i], odd[(i + 1) % 5]);
        bond.is_aromatic = true;
        document.add_bond(bond);
    }
    let issues = document.graph().valence_issues();
    assert!(
        issues.iter().any(|issue| issue.problem == chemuson_document::graph::ValenceProblem::Unkekulizable),
        "un anillo impar no se queda callado: {issues:?}"
    );
    // Los doce bencenos de al lado siguen sin dar guerra.
    assert!(issues.iter().all(|issue| odd.contains(&issue.atom)), "{issues:?}");
}
