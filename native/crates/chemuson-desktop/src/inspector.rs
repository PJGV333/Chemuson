//! Panel lateral: propiedades de la selección, hoja y avisos.

use std::collections::BTreeSet;

use chemuson_document::{
    Align as TextAlign, Annotation, AnnotationKind, Atom, AtomId, Bond, BondId, BondStyle, Document, Script,
    Selection, Settings, TextStyle,
};
use chemuson_editor::tool::{ARROWS, BONDS};
use chemuson_editor::{drawing, transform, BondSpec};
use egui::{DragValue, Key, Rect, Sense, Ui, Vec2};

use crate::app::App;
use crate::prefs::Panel;
use crate::shell::plural;
use crate::theme::semibold;
use crate::toolbox::{bond_index, command_button};
use crate::widgets::{row, section, segmented, separator, swatches, IconButton};
use crate::{icons, widgets};

pub fn element_name(symbol: &str) -> &'static str {
    crate::elements::name(symbol).unwrap_or("Grupo")
}

pub fn bond_length(document: &Document, id: BondId) -> Option<f64> {
    let graph = document.graph();
    let bond = graph.bond(id)?;
    let (a, b) = (graph.atom(bond.a1_id)?, graph.atom(bond.a2_id)?);
    Some((a.x - b.x).hypot(a.y - b.y))
}

pub fn show(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let panels = [
        (Panel::Properties, "sliders", "Propiedades"),
        (Panel::Templates, "template", "Plantillas"),
        (Panel::Analysis, "flask", "Análisis"),
        (Panel::Model, "cube", "Modelo 3D"),
        (Panel::Spectra, "spectrum", "Espectros"),
        (Panel::Issues, "check", "Avisos"),
        (Panel::Sheet, "doc", "Hoja"),
    ];
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.add_space(12.0);
        ui.spacing_mut().item_spacing.x = 2.0;
        for (panel, icon, name) in panels {
            let selected = app.prefs.panel == panel;
            if (IconButton { selected, ..IconButton::new(icon, name) }).show(ui, &p).clicked() {
                app.prefs.panel = panel;
            }
        }
    });
    let line = ui.available_rect_before_wrap();
    ui.painter().hline(line.x_range(), line.min.y, egui::Stroke::new(1.0, p.line));
    egui::ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
        egui::Frame::new().inner_margin(egui::Margin { left: 14, right: 14, top: 4, bottom: 16 }).show(
            ui,
            |ui| match app.prefs.panel {
                Panel::Properties => properties(app, ui),
                Panel::Templates => crate::templates::show(app, ui),
                Panel::Analysis => crate::analysis::show(app, ui),
                Panel::Model => crate::viewer3d::show(app, ui),
                Panel::Spectra => crate::spectra::show(app, ui),
                Panel::Issues => issues(app, ui),
                Panel::Sheet => sheet(app, ui),
            },
        );
    });
}

pub(crate) fn title(ui: &mut Ui, app: &App, text: &str, detail: &str) {
    ui.add_space(6.0);
    ui.label(egui::RichText::new(text).font(semibold(15.0)).color(app.palette.text));
    if !detail.is_empty() {
        ui.label(egui::RichText::new(detail).size(12.0).color(app.palette.faint));
    }
}

/// Valor compartido por todos los objetos, o nada si difieren.
fn common<T: PartialEq>(mut values: impl Iterator<Item = T>) -> Option<T> {
    let first = values.next()?;
    values.all(|v| v == first).then_some(first)
}

fn properties(app: &mut App, ui: &mut Ui) {
    let Some(tab) = app.tab() else { return };
    let document = &tab.editor.document;
    let s = tab.editor.selection.clone();
    let graph = document.graph();
    let atoms: Vec<Atom> = s.atoms.iter().filter_map(|id| graph.atom(*id).cloned()).collect();
    let bonds: Vec<Bond> = s.bonds.iter().filter_map(|id| graph.bond(*id).cloned()).collect();
    let notes: Vec<Annotation> =
        s.annotations.iter().filter_map(|id| document.annotation(*id).cloned()).collect();
    if s.is_empty() {
        title(
            ui,
            app,
            "Nada seleccionado",
            "Selecciona átomos, enlaces u objetos para cambiar sus propiedades.",
        );
        section(ui, &app.palette, "HOJA");
        display(app, ui);
        return;
    }
    let only_bonds = atoms.is_empty() || atoms.len() > 1;
    if let [atom] = &atoms[..] {
        if s.len() == 1 {
            one_atom(app, ui, atom);
            return;
        }
    }
    let mut parts = Vec::new();
    for (n, name) in [(atoms.len(), "átomo"), (bonds.len(), "enlace"), (notes.len(), "objeto")] {
        if n > 0 {
            parts.push(format!("{n} {}", plural(n, name)));
        }
    }
    let heading = match (&atoms[..], &bonds[..], &notes[..]) {
        ([], [_], []) => "Enlace".to_owned(),
        ([], [], [note]) => note.type_name().to_owned(),
        _ => "Selección".to_owned(),
    };
    title(ui, app, &heading, &parts.join(", "));
    if let ([], [], [note]) = (&atoms[..], &bonds[..], &notes[..]) {
        one_annotation(app, ui, note);
    }
    if !bonds.is_empty() && only_bonds {
        bond_properties(app, ui, &bonds);
    }
    if atoms.len() + notes.len() + bonds.len() > 1 {
        section(ui, &app.palette, "ORGANIZAR");
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing = Vec2::splat(2.0);
            for id in [
                "arrange.left_90",
                "arrange.right_90",
                "arrange.flip_h",
                "arrange.flip_v",
                "arrange.align_left",
                "arrange.align_center",
                "arrange.align_right",
                "arrange.align_top",
                "arrange.align_middle",
                "arrange.align_bottom",
                "arrange.distribute_h",
                "arrange.distribute_v",
            ] {
                command_button(app, ui, id);
            }
        });
    }
}

fn atom_edit(app: &mut App, id: AtomId, key: &str, change: impl FnOnce(&mut Atom)) {
    app.change(|d, _| {
        d.begin("Cambiar átomo");
        d.edit_atom(id, change);
        d.commit_merging(&format!("{key}-{id}"));
    });
}

fn one_atom(app: &mut App, ui: &mut Ui, atom: &Atom) {
    let p = app.palette;
    let Some(tab) = app.tab() else { return };
    let graph = tab.editor.document.graph();
    let hydrogens = graph.total_hydrogens(atom.id);
    let issue = graph.valence_issue(atom);
    let label = chemuson_editor::labels::editable(atom);
    let id = atom.id;
    title(ui, app, element_name(&atom.element), &format!("{label} · {hydrogens} H"));
    if let Some(issue) = issue {
        warning(ui, app, &issue.message(), issue.hint());
    }
    section(ui, &p, "ÁTOMO");
    row(ui, &p, "Etiqueta", |ui| {
        let key = egui::Id::unique(("etiqueta", id));
        let mut text = ui.data(|d| d.get_temp::<String>(key)).unwrap_or_else(|| label.clone());
        let response =
            ui.add(egui::TextEdit::singleline(&mut text).id(key.with("campo")).desired_width(f32::INFINITY));
        if response.has_focus() {
            ui.data_mut(|d| d.insert_temp(key, text.clone()));
        }
        if response.lost_focus() {
            ui.data_mut(|d| d.remove::<String>(key));
            if text != label && !ui.input(|i| i.key_pressed(Key::Escape)) {
                app.change(|d, _| drawing::relabel(d, id, &text, true));
            }
        }
    });
    row(ui, &p, "Carga", |ui| {
        let mut charge = atom.charge;
        let format = |n: f64, _: std::ops::RangeInclusive<usize>| {
            if n > 0.0 {
                format!("+{n}")
            } else {
                format!("{n}").replace('-', "−")
            }
        };
        let parse = |text: &str| text.replace('−', "-").trim_start_matches('+').parse().ok();
        let field = DragValue::new(&mut charge)
            .range(-8..=8)
            .speed(0.05)
            .custom_formatter(format)
            .custom_parser(parse);
        if ui.add(field).changed() {
            app.change(|d, _| drawing::set_charge(d, id, charge));
        }
    });
    row(ui, &p, "Electrones sueltos", |ui| {
        let mut electrons = atom.radical_electrons;
        if ui.add(DragValue::new(&mut electrons).range(0..=4).speed(0.05)).changed() {
            atom_edit(app, id, "radical", |a| a.radical_electrons = electrons);
        }
    });
    row(ui, &p, "Isótopo", |ui| {
        let mut mass = atom.isotope.unwrap_or(0);
        let format = |n: f64, _: std::ops::RangeInclusive<usize>| {
            if n == 0.0 {
                "natural".into()
            } else {
                format!("{n}")
            }
        };
        if ui.add(DragValue::new(&mut mass).range(0..=300).speed(0.2).custom_formatter(format)).changed() {
            atom_edit(app, id, "isótopo", |a| a.isotope = (mass > 0).then_some(mass));
        }
    });
    row(ui, &p, "Hidrógenos", |ui| {
        let mut automatic = !atom.no_implicit && atom.explicit_h.is_none() && atom.group_h_cap.is_none();
        if ui.checkbox(&mut automatic, "Auto").on_hover_text("Completa la valencia con hidrógenos.").changed()
        {
            atom_edit(app, id, "hidrógenos", |a| {
                a.no_implicit = !automatic;
                a.group_h_cap = None;
                a.explicit_h = (!automatic).then_some(hydrogens);
            });
        }
        if !automatic {
            let mut count = hydrogens;
            if ui.add(DragValue::new(&mut count).range(0..=8).speed(0.05)).changed() {
                atom_edit(app, id, "hidrógenos", |a| {
                    a.no_implicit = true;
                    a.group_h_cap = None;
                    a.explicit_h = Some(count);
                });
            }
        }
    });
    // Número propio del átomo: el que puso la numeración por el nombre o el
    // que se escriba aquí. Admite lo que haga falta —`1'`, `3a`, `Ha`— porque
    // es texto, no una cuenta.
    let written = app.tab().and_then(|tab| tab.editor.document.atom_numbers().get(&id).cloned());
    row(ui, &p, "Número", |ui| {
        let key = egui::Id::unique(("numero", id));
        let saved = written.clone().unwrap_or_default();
        let mut text = ui.data(|d| d.get_temp::<String>(key)).unwrap_or_else(|| saved.clone());
        let field = egui::TextEdit::singleline(&mut text).id(key.with("campo")).hint_text("1', 3a, Ha");
        let response = ui.add(field.desired_width(f32::INFINITY));
        if response.has_focus() {
            ui.data_mut(|d| d.insert_temp(key, text.clone()));
        }
        if response.lost_focus() {
            ui.data_mut(|d| d.remove::<String>(key));
            if text != saved && !ui.input(|i| i.key_pressed(Key::Escape)) {
                app.set_atom_number(id, &text);
            }
        }
    });
    if atom.element == "C" {
        row(ui, &p, "Mostrar símbolo", |ui| {
            let mut shown = atom.is_explicit;
            if ui.checkbox(&mut shown, "").changed() {
                atom_edit(app, id, "símbolo", |a| a.is_explicit = shown);
            }
        });
    }
    if crate::analysis::is_r_group(&atom.element) {
        row(ui, &p, "Puede ser", |ui| {
            let key = egui::Id::unique(("sustituyentes", id));
            let saved = atom.r_group_substituents.join(", ");
            let mut text = ui.data(|d| d.get_temp::<String>(key)).unwrap_or_else(|| saved.clone());
            let field = egui::TextEdit::singleline(&mut text).id(key.with("campo")).hint_text("Me, Et, Ph");
            let response = ui.add(field.desired_width(f32::INFINITY));
            if response.has_focus() {
                ui.data_mut(|d| d.insert_temp(key, text.clone()));
            }
            if response.lost_focus() {
                ui.data_mut(|d| d.remove::<String>(key));
                if text != saved && !ui.input(|i| i.key_pressed(Key::Escape)) {
                    let mut list: Vec<String> = Vec::new();
                    for item in text.split([',', ';']) {
                        let allowed = |c: &char| c.is_alphanumeric() || "-+_".contains(*c);
                        let item: String = item.chars().filter(allowed).collect();
                        if !item.is_empty() && !list.contains(&item) {
                            list.push(item);
                        }
                    }
                    atom_edit(app, id, "sustituyentes", |a| a.r_group_substituents = list);
                }
            }
        });
    }
    row(ui, &p, "Tamaño", |ui| {
        let mut percent = atom.label_scale.unwrap_or(1.0) * 100.0;
        if ui.add(DragValue::new(&mut percent).range(20.0..=400.0).suffix(" %").max_decimals(0)).changed() {
            atom_edit(app, id, "tamaño", |a| {
                a.label_scale = Some(percent / 100.0).filter(|s| (s - 1.0).abs() > 1e-3)
            });
        }
    });
    let descriptors: Vec<(&str, &String)> = [
        ("Configuración", &atom.stereo_cip),
        ("Eje", &atom.stereo_axial),
        ("Hélice", &atom.stereo_helical),
        ("Cara", &atom.stereo_si_re),
    ]
    .into_iter()
    .filter_map(|(name, value)| Some((name, value.as_ref()?)))
    .collect();
    if !descriptors.is_empty() {
        section(ui, &p, "ESTEREOQUÍMICA");
        for (name, value) in descriptors {
            row(ui, &p, name, |ui| ui.label(egui::RichText::new(value).font(semibold(13.0))));
        }
    }
    section(ui, &p, "COORDINACIÓN");
    row(ui, &p, "Esfera", |ui| {
        let mut center = atom.is_coordination_center;
        if ui.checkbox(&mut center, "Centro metálico").changed() {
            atom_edit(app, id, "esfera", |a| {
                a.is_coordination_center = center;
                a.sphere_radius = center.then(|| a.sphere_radius.unwrap_or(16.0));
            });
        }
    });
    if atom.is_coordination_center {
        row(ui, &p, "Radio", |ui| {
            let mut radius = atom.sphere_radius.unwrap_or(16.0);
            if ui.add(DragValue::new(&mut radius).range(4.0..=120.0)).changed() {
                atom_edit(app, id, "radio", |a| a.sphere_radius = Some(radius));
            }
        });
        if let Some(color) = swatches(ui, &p, atom.sphere_color.as_deref()) {
            atom_edit(app, id, "color", |a| a.sphere_color = color);
        }
        row(ui, &p, "Relleno", |ui| {
            let (mut filled, mut clear) = (atom.sphere_filled, atom.sphere_transparent);
            let changed = ui.checkbox(&mut filled, "Sólida").changed()
                | ui.checkbox(&mut clear, "Translúcida").changed();
            if changed {
                atom_edit(app, id, "relleno", |a| (a.sphere_filled, a.sphere_transparent) = (filled, clear));
            }
        });
        if ui.button("Repartir ligandos").clicked() {
            app.change(|d, _| transform::arrange_ligands(d, id));
        }
    }
    if let Some(bond) = app.tab().and_then(|t| t.editor.document.graph().bonds_of(id).next()).map(|b| b.id) {
        ui.add_space(10.0);
        if ui.button("Seleccionar la molécula").clicked() {
            app.editor(|e| {
                e.select(Selection {
                    atoms: BTreeSet::from([id]),
                    bonds: BTreeSet::from([bond]),
                    ..Selection::default()
                });
                e.select_molecules();
            });
        }
    }
}

fn bonds_edit(app: &mut App, ids: &[BondId], key: &str, change: impl Fn(&mut Bond)) {
    app.change(|d, _| {
        d.begin("Cambiar enlace");
        for id in ids {
            d.edit_bond(*id, &change);
        }
        d.commit_merging(&format!("{key}-{}", ids[0]));
    });
}

fn bond_properties(app: &mut App, ui: &mut Ui, bonds: &[Bond]) {
    let p = app.palette;
    let ids: Vec<BondId> = bonds.iter().map(|b| b.id).collect();
    section(ui, &p, if bonds.len() == 1 { "ENLACE" } else { "ENLACES" });
    let spec = |b: &Bond| BondSpec {
        order: b.order,
        style: b.style,
        stereo: b.stereo,
        aromatic: b.is_aromatic,
        cycles: false,
    };
    let kind = common(bonds.iter().map(|b| {
        let s = spec(b);
        BONDS
            .iter()
            .position(|(o, _)| (o.order, o.style, o.aromatic) == (s.order, s.style, s.aromatic))
            .unwrap_or(0)
    }));
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = Vec2::splat(2.0);
        for (i, (wanted, name)) in BONDS.iter().enumerate() {
            let icon = crate::toolbox::bond_icon(bond_index(wanted));
            if (IconButton { selected: kind == Some(i), ..IconButton::new(icon, name) })
                .show(ui, &p)
                .clicked()
            {
                let (ids, wanted) = (ids.clone(), *wanted);
                app.change(|d, _| {
                    d.begin("Cambiar tipo de enlace");
                    for id in ids {
                        d.edit_bond(id, |b| {
                            (b.order, b.style, b.stereo, b.is_aromatic) =
                                (wanted.order, wanted.style, wanted.stereo, wanted.aromatic);
                            b.display_order = None;
                        });
                    }
                    d.commit();
                });
            }
        }
    });
    if let [bond] = bonds {
        let id = bond.id;
        if let Some(length) = app.tab().and_then(|t| bond_length(&t.editor.document, id)) {
            row(ui, &p, "Longitud", |ui| {
                let mut value = length;
                if ui.add(DragValue::new(&mut value).range(4.0..=400.0).max_decimals(1)).changed() {
                    app.change(|d, _| set_bond_length(d, id, value, "longitud"));
                }
            });
        }
        if chemuson_render::bond::drawn_order(bond) == 2 {
            row(ui, &p, "Segunda línea", |ui| {
                let sides = [
                    (None, "Auto", "El lado lo decide el dibujo"),
                    (Some(1), "Un lado", "Primer lado"),
                    (Some(-1), "Otro", "Lado contrario"),
                ];
                if let Some(side) = segmented(ui, &p, &sides, Some(bond.pi_offset_sign.filter(|s| *s != 0))) {
                    bonds_edit(app, &[id], "lado", |b| b.pi_offset_sign = side);
                }
            });
        }
        if matches!(bond.style, BondStyle::Wedge | BondStyle::Hashed)
            && ui.button("Invertir la cuña").clicked()
        {
            app.change(|d, _| {
                d.begin("Invertir cuña");
                d.edit_bond(id, |b| std::mem::swap(&mut b.a1_id, &mut b.a2_id));
                d.commit();
            });
        }
        if let Some(ez) = &bond.stereo_ez {
            row(ui, &p, "Configuración", |ui| ui.label(egui::RichText::new(ez).font(semibold(13.0))));
        }
        if bond.style == BondStyle::Coordination {
            row(ui, &p, "Sentido", |ui| {
                if ui.button("Invertir la flecha").clicked() {
                    bonds_edit(app, &[id], "dador", |b| {
                        let now = b.donor_atom_id.unwrap_or(b.a1_id);
                        b.donor_atom_id = Some(b.other(now));
                    });
                }
            });
        }
    }
    row(ui, &p, "Grosor", |ui| {
        let default = chemuson_render::style::EDITORIAL.stroke;
        let mut value = common(bonds.iter().map(|b| b.stroke_px)).flatten().unwrap_or(default);
        if ui.add(DragValue::new(&mut value).range(0.4..=24.0).speed(0.05).max_decimals(2)).changed() {
            bonds_edit(app, &ids, "grosor", |b| {
                b.stroke_px = Some(value).filter(|v| (v - default).abs() > 1e-3)
            });
        }
    });
    let color = common(bonds.iter().map(|b| b.color.clone())).flatten();
    if let Some(color) = swatches(ui, &p, color.as_deref()) {
        bonds_edit(app, &ids, "color", |b| b.color = color.clone());
    }
    if let [bond] = bonds {
        if app.can(crate::commands::Need::Bond)
            && app.tab().is_some_and(|t| transform::branch(&t.editor.document, bond.id, None).is_some())
        {
            section(ui, &p, "RAMA");
            ui.horizontal_wrapped(|ui| {
                for (id, text) in [
                    ("branch.left", "Girar ↺"),
                    ("branch.right", "Girar ↻"),
                    ("branch.invert", "Reflejar"),
                    ("branch.arrange", "Colocar"),
                ] {
                    let command = crate::commands::find(id);
                    if ui.button(text).on_hover_text(command.help).clicked() {
                        app.run(command);
                    }
                }
            });
        }
    }
}

pub fn set_bond_length(d: &mut Document, id: BondId, length: f64, key: &str) {
    let Some(now) = bond_length(d, id).filter(|l| *l > 1e-6) else { return };
    let Some(bond) = d.graph().bond(id).cloned() else { return };
    let branch = transform::branch(d, id, None);
    let (fixed, moving, atoms) = match branch {
        Some(b) => (b.fixed, b.moving, b.atoms),
        None => (bond.a1_id, bond.a2_id, BTreeSet::from([bond.a2_id])),
    };
    let at = |a: AtomId| d.graph().atom(a).map(|a| (a.x, a.y)).unwrap_or_default();
    let (from, to) = (at(fixed), at(moving));
    let grow = length / now - 1.0;
    let selection = Selection { atoms, ..Selection::default() };
    d.begin("Longitud de enlace");
    d.translate(&selection, (to.0 - from.0) * grow, (to.1 - from.1) * grow);
    d.commit_merging(&format!("{key}-{id}"));
}

pub(crate) fn note_edit(app: &mut App, id: u64, key: &str, change: impl FnOnce(&mut Annotation)) {
    app.change(|d, _| {
        d.begin("Cambiar objeto");
        d.edit_annotation(id, change);
        d.commit_merging(&format!("{key}-{id}"));
    });
}

fn one_annotation(app: &mut App, ui: &mut Ui, note: &Annotation) {
    let p = app.palette;
    let id = note.id;
    let default = chemuson_render::style::EDITORIAL.stroke;
    match &note.kind {
        AnnotationKind::Arrow(arrow) => {
            section(ui, &p, "FLECHA");
            let name = ARROWS.iter().find(|a| a.0 == arrow.kind).map_or("Flecha", |a| a.1);
            row(ui, &p, "Tipo", |ui| {
                egui::ComboBox::from_id_salt("tipo-flecha")
                    .selected_text(name)
                    .width(ui.available_width())
                    .height(400.0)
                    .show_ui(ui, |ui| {
                        for (kind, name) in ARROWS {
                            if ui.selectable_label(arrow.kind == kind, name).clicked() {
                                note_edit(app, id, "tipo", |a| {
                                    if let AnnotationKind::Arrow(arrow) = &mut a.kind {
                                        arrow.kind = kind.into();
                                    }
                                });
                            }
                        }
                    });
            });
            if !chemuson_render::annotations::is_curved(arrow) {
                row(ui, &p, "Longitud", |ui| {
                    let mut length = arrow.start.distance(arrow.end);
                    if ui.add(DragValue::new(&mut length).range(8.0..=2000.0).max_decimals(0)).changed() {
                        app.change(|d, s| transform::arrow_length(d, s, Some(length)));
                    }
                });
            }
            row(ui, &p, "Grosor", |ui| {
                let mut value = arrow.stroke_px.unwrap_or(default);
                if ui.add(DragValue::new(&mut value).range(0.4..=24.0).speed(0.05).max_decimals(2)).changed()
                {
                    note_edit(app, id, "grosor", |a| {
                        if let AnnotationKind::Arrow(arrow) = &mut a.kind {
                            arrow.stroke_px = Some(value);
                        }
                    });
                }
            });
        }
        AnnotationKind::Bracket(bracket) => {
            section(ui, &p, "CORCHETE");
            row(ui, &p, "Subíndice", |ui| {
                let mut text = bracket.repeat_label.clone().unwrap_or_default();
                if ui.add(egui::TextEdit::singleline(&mut text).hint_text("n").desired_width(80.0)).changed()
                {
                    note_edit(app, id, "subíndice", |a| {
                        if let AnnotationKind::Bracket(bracket) = &mut a.kind {
                            bracket.repeat_label = Some(text).filter(|t| !t.is_empty());
                        }
                    });
                }
            });
            row(ui, &p, "Grosor", |ui| {
                let mut value = bracket.stroke_px.unwrap_or(default);
                if ui.add(DragValue::new(&mut value).range(0.4..=24.0).speed(0.05).max_decimals(2)).changed()
                {
                    note_edit(app, id, "grosor", |a| {
                        if let AnnotationKind::Bracket(bracket) = &mut a.kind {
                            bracket.stroke_px = Some(value);
                        }
                    });
                }
            });
        }
        AnnotationKind::Text(text) => {
            section(ui, &p, "TEXTO");
            let style = text
                .content
                .paragraphs
                .iter()
                .flat_map(|p| &p.runs)
                .next()
                .map_or(&text.content.base, |r| &r.style)
                .clone();
            if let Some(change) = text_controls(ui, app, &style, true) {
                note_edit(app, id, "estilo", |a| {
                    if let AnnotationKind::Text(text) = &mut a.kind {
                        text.content.restyle(|s| change(s));
                    }
                });
            }
            if ui.button("Editar el texto").clicked() {
                app.editor(|e| e.edit_text(id, None));
            }
        }
        AnnotationKind::Orbital(orbital) => {
            section(ui, &p, "ORBITAL");
            row(ui, &p, "Tamaño", |ui| {
                let mut extent = orbital.anchor0.distance(orbital.anchor1);
                if ui.add(DragValue::new(&mut extent).range(6.0..=600.0).max_decimals(0)).changed() {
                    note_edit(app, id, "tamaño", |a| {
                        if let AnnotationKind::Orbital(o) = &mut a.kind {
                            let grow = extent / o.anchor0.distance(o.anchor1).max(1e-6);
                            o.anchor1.x = o.anchor0.x + (o.anchor1.x - o.anchor0.x) * grow;
                            o.anchor1.y = o.anchor0.y + (o.anchor1.y - o.anchor0.y) * grow;
                        }
                    });
                }
            });
            // El contorno de los lóbulos sombreados. Viene puesto donde hace
            // falta —los tres sp² y los cuatro sp³—, y aquí se puede quitar o
            // pedir en cualquier otro.
            let by_default = chemuson_render::orbital::edges_by_default(&orbital.kind);
            let mut edge = orbital.stroke_shaded_lobes.unwrap_or(by_default);
            row(ui, &p, "Contorno", |ui| {
                if ui.checkbox(&mut edge, "de cada lóbulo").changed() {
                    note_edit(app, id, "contorno del lóbulo", move |a| {
                        if let AnnotationKind::Orbital(o) = &mut a.kind {
                            o.stroke_shaded_lobes = Some(edge);
                        }
                    });
                }
            });
            for part in chemuson_render::orbital::parts(&orbital.kind) {
                let style = orbital.part_styles.get(part);
                let number = |key: &str, fallback: f64| {
                    style.and_then(|s| s.get(key)).and_then(|v| v.as_f64()).unwrap_or(fallback)
                };
                let current = style.and_then(|s| s.get("color")).and_then(|c| c.as_str());
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    ui.label(egui::RichText::new(format!("Lóbulo {part}")).size(12.0).color(p.soft));
                    if style.is_some() && ui.small_button("Restablecer").clicked() {
                        note_edit(app, id, "estilo del lóbulo", |a| {
                            if let AnnotationKind::Orbital(o) = &mut a.kind {
                                let _ = o.part_styles.as_object_mut().and_then(|m| m.remove(part));
                            }
                        });
                    }
                });
                if let Some(color) = ui.push_id(part, |ui| swatches(ui, &p, current)).inner {
                    note_edit(app, id, "color", |a| {
                        if let AnnotationKind::Orbital(o) = &mut a.kind {
                            if !o.part_styles.is_object() {
                                o.part_styles = serde_json::json!({});
                            }
                            match color {
                                Some(color) => o.part_styles[part]["color"] = color.into(),
                                None => _ = o.part_styles.as_object_mut().and_then(|m| m.remove(part)),
                            }
                        }
                    });
                }
                // Opacidad y desplazamiento de cada lóbulo: el dibujo ya sabía
                // pintarlos, pero no había por dónde pedirlos.
                let mut opacity = number("opacity", 1.0) * 100.0;
                let (mut dx, mut dy) = (number("offset_x", 0.0), number("offset_y", 0.0));
                let mut changed: Option<(&str, f64)> = None;
                ui.push_id((part, "ajustes"), |ui| {
                    row(ui, &p, "Opacidad", |ui| {
                        let slider = DragValue::new(&mut opacity).range(0.0..=100.0).suffix(" %");
                        if ui.add(slider.max_decimals(0)).changed() {
                            changed = Some(("opacity", opacity / 100.0));
                        }
                    });
                    row(ui, &p, "Mover", |ui| {
                        if ui.add(DragValue::new(&mut dx).speed(0.5).prefix("x ")).changed() {
                            changed = Some(("offset_x", dx));
                        }
                        if ui.add(DragValue::new(&mut dy).speed(0.5).prefix("y ")).changed() {
                            changed = Some(("offset_y", dy));
                        }
                    });
                });
                if let Some((key, value)) = changed {
                    note_edit(app, id, "lóbulo", move |a| {
                        if let AnnotationKind::Orbital(o) = &mut a.kind {
                            if !o.part_styles.is_object() {
                                o.part_styles = serde_json::json!({});
                            }
                            o.part_styles[part][key] = value.into();
                        }
                    });
                }
            }
        }
        AnnotationKind::Energy(energy) => {
            section(ui, &p, "DIAGRAMA");
            row(ui, &p, "Etiqueta", |ui| {
                let mut text = energy.label.clone().unwrap_or_default();
                if ui.add(egui::TextEdit::singleline(&mut text).desired_width(f32::INFINITY)).changed() {
                    note_edit(app, id, "etiqueta", |a| {
                        if let AnnotationKind::Energy(e) = &mut a.kind {
                            e.label = Some(text).filter(|t| !t.is_empty());
                        }
                    });
                }
            });
            ui.label(
                egui::RichText::new(
                    "Doble clic en el diagrama para rellenar las cajas con las flechas del teclado.",
                )
                .size(12.0)
                .color(p.faint),
            );
        }
        AnnotationKind::Diagram(value) => crate::diagrams::edit_diagram(app, ui, id, value),
        AnnotationKind::Plate(value) => crate::diagrams::edit_plate(app, ui, id, value),
        _ => {}
    }
    section(ui, &p, "ASPECTO");
    row(ui, &p, "Opacidad", |ui| {
        let mut percent = note.opacity.unwrap_or(1.0) * 100.0;
        if ui.add(egui::Slider::new(&mut percent, 5.0..=100.0).suffix(" %").max_decimals(0)).changed() {
            note_edit(app, id, "opacidad", |a| a.opacity = Some(percent / 100.0).filter(|o| *o < 0.999));
        }
    });
    row(ui, &p, "Orden", |ui| {
        let step = |app: &mut App, up: bool| {
            app.change(|d, _| {
                let levels = d.annotations().filter(|a| a.id != id).map(|a| a.z);
                let level = if up {
                    levels.fold(note.z, f64::max) + 1.0
                } else {
                    levels.fold(note.z, f64::min) - 1.0
                };
                d.begin("Cambiar orden");
                d.edit_annotation(id, |a| a.z = level);
                d.commit();
            });
        };
        if ui.button("Al frente").clicked() {
            step(app, true);
        }
        if ui.button("Al fondo").clicked() {
            step(app, false);
        }
    });
}

type Restyle = Box<dyn Fn(&mut TextStyle)>;

const FAMILIES: [&str; 6] = ["Arial", "Times New Roman", "Courier New", "Helvetica", "Georgia", "Verdana"];

fn text_controls(ui: &mut Ui, app: &App, style: &TextStyle, tall: bool) -> Option<Restyle> {
    let p = app.palette;
    let mut change: Option<Restyle> = None;
    let mut fonts = |ui: &mut Ui| {
        egui::ComboBox::from_id_salt("familia").selected_text(&style.family).width(126.0).show_ui(ui, |ui| {
            for family in FAMILIES {
                if ui.selectable_label(style.family == family, family).clicked() {
                    change = Some(Box::new(move |s| s.family = family.into()));
                }
            }
        });
        let mut size = style.size_pt;
        if ui
            .add(DragValue::new(&mut size).range(4.0..=200.0).speed(0.2).max_decimals(1).suffix(" pt"))
            .changed()
        {
            change = Some(Box::new(move |s| s.size_pt = size));
        }
    };
    if tall {
        ui.horizontal(&mut fonts);
    } else {
        fonts(ui);
        separator(ui, &p);
    }
    let mut toggles = |ui: &mut Ui| {
        type Mark = (&'static str, &'static str, &'static str, bool, fn(&mut TextStyle, bool));
        let marks: [Mark; 3] = [
            ("N", "Negrita", "Ctrl+B", style.bold, |s, v| s.bold = v),
            ("K", "Cursiva", "Ctrl+I", style.italic, |s, v| s.italic = v),
            ("S", "Subrayado", "Ctrl+U", style.underline, |s, v| s.underline = v),
        ];
        for (text, name, keys, on, set) in marks {
            if crate::toolbox::text_button(ui, app, text, &format!("{name} ({keys})"), on).clicked() {
                change = Some(Box::new(move |s| set(s, !on)));
            }
        }
        for (script, icon, name, keys) in [
            (Script::Sub, "subscript", "Subíndice", "Ctrl+="),
            (Script::Super, "superscript", "Superíndice", "Ctrl+Mayús+="),
        ] {
            let selected = style.script == script;
            if (IconButton { selected, keys, ..IconButton::new(icon, name) }).show(ui, &p).clicked() {
                change = Some(Box::new(move |s| s.script = if selected { Script::Normal } else { script }));
            }
        }
    };
    if tall {
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            toggles(ui);
        });
        if let Some(Some(color)) = swatches(ui, &p, Some(&style.color)) {
            change = Some(Box::new(move |s| s.color = color.clone()));
        }
    } else {
        toggles(ui);
    }
    change
}

/// Formato del texto que se está escribiendo, en la barra de acciones.
pub fn text_bar(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let Some(edit) = app.tab().and_then(|t| t.editor.text_edit()) else {
        ui.label(egui::RichText::new("Clic en la hoja para escribir; Esc para terminar.").color(p.faint));
        return;
    };
    let style = edit.style();
    if let Some(change) = text_controls(ui, app, &style, false) {
        app.editor(|e| e.with_text(|t| t.restyle(&change)));
    }
    separator(ui, &p);
    for (align, icon, name) in [
        (TextAlign::Left, "align-left", "Alinear a la izquierda"),
        (TextAlign::Center, "align-center", "Centrar"),
        (TextAlign::Justify, "align-justify", "Justificar"),
    ] {
        if IconButton::new(icon, name).show(ui, &p).clicked() {
            app.editor(|e| e.with_text(|t| t.align(align)));
        }
    }
    separator(ui, &p);
    let color = egui::Color32::from_hex(&style.color).unwrap_or_default();
    let button = egui::Button::new(
        egui::RichText::new("A").font(semibold(15.0)).color(if p.dark && color == egui::Color32::BLACK {
            p.text
        } else {
            color
        }),
    );
    egui::containers::menu::MenuButton::from_button(button).ui(ui, |ui| {
        ui.set_width(170.0);
        if let Some(Some(color)) = swatches(ui, &p, Some(&style.color)) {
            app.editor(|e| e.with_text(|t| t.restyle(|s| s.color = color.clone())));
            ui.close();
        }
    });
    let symbols = egui::Button::new("Ω");
    egui::containers::menu::MenuButton::from_button(symbols).ui(ui, |ui| {
        ui.set_width(250.0);
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing = Vec2::splat(2.0);
            for symbol in "αβγδεζηθικλμνξπρστυφχψωΔΓΘΛΣΦΨΩ°±×·•→←⇌↑↓≈≠≤≥∞∂∫√⁺⁻‡†Åℓ—–".chars()
            {
                let text = symbol.to_string();
                if crate::toolbox::text_button(ui, app, &text, &text, false).clicked() {
                    app.editor(|e| e.with_text(|t| t.insert(&text)));
                }
            }
        });
    });
}

pub fn text_shortcuts(app: &mut App, ui: &Ui) {
    let mut changes: Vec<fn(&mut chemuson_editor::text_edit::TextEdit)> = Vec::new();
    ui.input_mut(|i| {
        i.events.retain(|event| {
            let egui::Event::Key { key, pressed: true, modifiers, .. } = event else { return true };
            let change: fn(&mut chemuson_editor::text_edit::TextEdit) =
                match (key, modifiers.command, modifiers.alt, modifiers.shift) {
                    (Key::B, true, false, _) => |t| {
                        let on = t.style().bold;
                        t.restyle(|s| s.bold = !on);
                    },
                    (Key::I, true, false, _) => |t| {
                        let on = t.style().italic;
                        t.restyle(|s| s.italic = !on);
                    },
                    (Key::U, true, false, _) => |t| {
                        let on = t.style().underline;
                        t.restyle(|s| s.underline = !on);
                    },
                    (Key::Plus, true, false, _)
                    | (Key::Equals, true, false, true)
                    | (Key::Period, true, false, _) => |t| t.toggle_script(Script::Super),
                    (Key::Equals | Key::Comma, true, false, false) => |t| t.toggle_script(Script::Sub),
                    (Key::Minus, false, true, _) => |t| t.insert("—"),
                    _ => return true,
                };
            changes.push(change);
            false
        });
    });
    for change in changes {
        app.editor(|e| e.with_text(change));
    }
}

fn warning(ui: &mut Ui, app: &App, text: &str, hint: &str) {
    let p = app.palette;
    egui::Frame::new().fill(p.danger.gamma_multiply(0.1)).corner_radius(6).inner_margin(9).show(ui, |ui| {
        ui.set_width(ui.available_width());
        ui.horizontal_top(|ui| {
            let (rect, _) = ui.allocate_exact_size(Vec2::splat(17.0), Sense::hover());
            icons::paint(ui, "warning", rect, p.danger);
            ui.vertical(|ui| {
                ui.label(egui::RichText::new(text).size(12.0).color(p.text));
                ui.label(egui::RichText::new(hint).size(12.0).color(p.soft));
            });
        });
    });
}

fn issues(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let Some(tab) = app.tab_mut() else { return };
    let issues = tab.editor.issues();
    let selected = tab.editor.selection.atoms.clone();
    if issues.is_empty() {
        title(ui, app, "Sin avisos de valencia", "Todos los átomos tienen una valencia posible.");
    } else {
        let severe = issues.iter().filter(|issue| issue.problem.is_severe()).count();
        let count = issues.len();
        let name = match (severe, count - severe) {
            (0, _) => "Estados sin declarar".to_owned(),
            (_, 0) => format!("{severe} {}", plural(severe, "aviso")),
            (_, unsure) => format!("{severe} {} y {unsure} sin declarar", plural(severe, "aviso")),
        };
        title(ui, app, &name, "Pulsa uno para verlo en la hoja.");
    }
    ui.add_space(6.0);
    let mut reveal = None;
    for issue in issues.iter() {
        let current = selected.contains(&issue.atom);
        let text = egui::text::LayoutJob::simple(
            issue.message(),
            egui::FontId::proportional(12.5),
            p.text,
            ui.available_width() - 20.0,
        );
        let galley = ui.painter().layout_job(text);
        let (rect, response) =
            ui.allocate_exact_size(Vec2::new(ui.available_width(), galley.size().y + 14.0), Sense::click());
        response
            .widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, true, current, issue.message()));
        widgets::surface(ui, rect, &response, current, true, &p);
        let mark = Rect::from_min_size(rect.min + Vec2::new(1.0, 5.0), Vec2::new(3.0, rect.height() - 10.0));
        ui.painter().rect_filled(mark, 1, if issue.problem.is_severe() { p.danger } else { p.soft });
        ui.painter().galley(rect.min + Vec2::new(11.0, 7.0), galley, p.text);
        if response.on_hover_text(issue.hint()).clicked() {
            reveal = Some(issue.atom);
        }
    }
    if let Some(atom) = reveal {
        app.editor(|e| e.reveal(atom));
    }
    crate::review::show(app, ui);
}

fn settings_edit(app: &mut App, key: &str, change: impl FnOnce(&mut Settings)) {
    app.change(|d, _| {
        d.begin("Ajustes de la hoja");
        d.edit_settings(change);
        d.commit_merging(key);
    });
}

fn display(app: &mut App, ui: &mut Ui) {
    for id in ["view.carbons", "view.hydrogens", "view.circles", "view.colors", "view.grid", "view.rulers"] {
        let command = crate::commands::find(id);
        let mut on = command.checked.is_some_and(|c| c(app));
        if ui.checkbox(&mut on, command.name).on_hover_text(command.help).changed() {
            app.run(command);
        }
    }
}

pub const PAGES: [(&str, f64, f64); 5] = [
    ("Pantalla", 800.0, 1000.0),
    ("Carta", 816.0, 1056.0),
    ("A4", 793.7, 1122.5),
    ("A3", 1122.5, 1587.4),
    ("A5", 559.4, 793.7),
];

fn sheet(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let Some(s) = app.tab().map(|t| t.editor.document.settings().clone()) else { return };
    title(ui, app, "Hoja", "Ajustes que se guardan con el documento.");
    section(ui, &p, "PÁGINA");
    let (short, long) = (s.paper_width.min(s.paper_height), s.paper_width.max(s.paper_height));
    let landscape = s.paper_width > s.paper_height;
    let name = PAGES
        .iter()
        .find(|(_, w, h)| (w - short).abs() < 1.0 && (h - long).abs() < 1.0)
        .map_or("Personalizada", |p| p.0);
    row(ui, &p, "Tamaño", |ui| {
        egui::ComboBox::from_id_salt("página").selected_text(name).width(ui.available_width()).show_ui(
            ui,
            |ui| {
                for (page, w, h) in PAGES {
                    if ui.selectable_label(page == name, page).clicked() {
                        let (w, h) = if landscape { (h, w) } else { (w, h) };
                        settings_edit(app, "página", |s| (s.paper_width, s.paper_height) = (w, h));
                        app.editor(|e| e.fit(1.0));
                    }
                }
            },
        );
    });
    row(ui, &p, "Orientación", |ui| {
        let options = [(false, "Vertical", "Hoja vertical"), (true, "Apaisada", "Hoja apaisada")];
        if let Some(wide) = segmented(ui, &p, &options, Some(landscape)) {
            settings_edit(app, "página", |s| {
                (s.paper_width, s.paper_height) = if wide { (long, short) } else { (short, long) }
            });
            app.editor(|e| e.fit(1.0));
        }
    });
    let mm = 96.0 / 25.4;
    row(ui, &p, "Medidas", |ui| {
        let (mut w, mut h) = (s.paper_width / mm, s.paper_height / mm);
        let field = |v| DragValue::new(v).range(40.0..=2000.0).max_decimals(0).suffix(" mm");
        if ui.add(field(&mut w)).changed() | ui.add(field(&mut h)).changed() {
            settings_edit(app, "medidas", |s| (s.paper_width, s.paper_height) = (w * mm, h * mm));
        }
    });
    section(ui, &p, "DIBUJO");
    row(ui, &p, "Longitud de enlace", |ui| {
        let mut length = s.bond_length;
        if ui.add(DragValue::new(&mut length).range(10.0..=200.0).max_decimals(1)).changed() {
            settings_edit(app, "enlace", |s| s.bond_length = length);
        }
    });
    row(ui, &p, "Letra", |ui| {
        egui::ComboBox::from_id_salt("letra")
            .selected_text(&s.font_family)
            .width(ui.available_width())
            .show_ui(ui, |ui| {
                for family in FAMILIES {
                    if ui.selectable_label(s.font_family == family, family).clicked() {
                        settings_edit(app, "letra", |s| s.font_family = family.into());
                    }
                }
            });
    });
    row(ui, &p, "Tamaño de letra", |ui| {
        let mut size = s.font_size;
        let changed = ui
            .add(DragValue::new(&mut size).range(4.0..=72.0).speed(0.1).max_decimals(1).suffix(" pt"))
            .changed();
        let mut bold = s.font_bold;
        let weight = ui.checkbox(&mut bold, "Negrita").changed();
        if changed || weight {
            settings_edit(app, "tamaño", |s| (s.font_size, s.font_bold) = (size, bold));
        }
    });
    section(ui, &p, "MOSTRAR");
    display(app, ui);
    ui.add_space(10.0);
    if ui
        .button("Usar en los documentos nuevos")
        .on_hover_text("Los documentos nuevos nacerán con estos ajustes.")
        .clicked()
    {
        app.prefs.sheet = crate::prefs::SheetDefaults {
            width: s.paper_width,
            height: s.paper_height,
            bond_length: s.bond_length,
            font_family: s.font_family,
            font_size: s.font_size,
            element_colors: s.use_element_colors,
            show_carbons: s.show_carbons,
            show_hydrogens: s.show_hydrogens,
        };
        app.say("Los documentos nuevos usarán estos ajustes.");
    }
}
