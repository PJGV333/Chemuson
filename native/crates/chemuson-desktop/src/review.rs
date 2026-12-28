//! R/S y E/Z al día con el dibujo, y las decisiones que sólo puede tomar quien
//! conoce el documento.

use std::collections::{BTreeSet, HashSet};
use std::hash::{DefaultHasher, Hash, Hasher};

use chemuson_chemistry::stereo::{self, Change, Choice, Drawn, Reading, Verdict};
use chemuson_chemistry::{Cancel, Fault};
use chemuson_document::stereo::{atoms_with_own_wedge, entry_atoms, reconcile_reviews, review_atoms};
use chemuson_document::{AtomId, Bond, BondId, BondStereo, BondStyle, Document, MolGraph, StereoState};
use egui::Ui;
use serde_json::Value;

use crate::app::App;
use crate::inspector::title;
use crate::widgets::section;

/// Lo que trae el análisis de un documento recién abierto: el veredicto, los
/// enlaces dudosos y las moléculas que no tienen estereoquímica que decidir.
type Opening = Result<(Verdict, BTreeSet<BondId>, Vec<BTreeSet<AtomId>>), Fault>;

/// Comprobación estereoquímica de una pestaña.
#[derive(Default)]
pub struct Sync {
    /// Última revisión del contenido que se examinó.
    seen: Option<(u64, u64, u64)>,
    /// Moléculas cuyos descriptores ya coinciden con su dibujo.
    verified: HashSet<u64>,
    /// Centros que tenían cuña y centros que la han perdido desde entonces.
    owners: BTreeSet<AtomId>,
    released: BTreeSet<AtomId>,
    job: Option<Cancel>,
    opened: bool,
    /// Lecturas de las moléculas heredadas, para la revisión en que se hicieron.
    pub choices: Option<((u64, u64, u64), Vec<Choice>)>,
}

/// Estado estereoquímico de una molécula. No cambia al moverla entera.
fn signature(graph: &MolGraph, component: &BTreeSet<AtomId>) -> u64 {
    let mut hash = DefaultHasher::new();
    let origin = component.first().and_then(|id| graph.atom(*id)).map_or((0.0, 0.0), |a| (a.x, a.y));
    let round = |v: f64| (v * 100.0).round() as i64;
    for id in component {
        let Some(a) = graph.atom(*id) else { continue };
        (id, &a.element, a.charge, a.isotope, &a.stereo_cip).hash(&mut hash);
        (round(a.x - origin.0), round(a.y - origin.1), a.radical_electrons).hash(&mut hash);
        for b in graph.bonds_of(*id).filter(|b| b.a1_id == *id) {
            (b.a2_id, b.order, b.is_aromatic, b.style.name(), b.stereo as u8, &b.stereo_ez).hash(&mut hash);
        }
    }
    hash.finish()
}

struct Task {
    graph: MolGraph,
    targets: BTreeSet<AtomId>,
    signatures: Vec<u64>,
}

/// Qué hay que recalcular, o nada si el dibujo sigue como estaba.
fn pending(document: &Document, sync: &mut Sync) -> Option<Task> {
    // Lo que hay que volver a leer es el dibujo. Escribir un descriptor
    // deducido de él no obliga a deducirlo otra vez, y cambiar un color
    // tampoco.
    let revision = document.revisions().drawing();
    if sync.seen == Some(revision) {
        return None;
    }
    sync.seen = Some(revision);
    let graph = document.graph();
    let owners = atoms_with_own_wedge(graph);
    // Deshacer y rehacer recuperan descriptores ya comprobados.
    if document.can_redo() {
        sync.released.clear();
    } else {
        sync.released.extend(sync.owners.difference(&owners).copied());
    }
    sync.released.retain(|id| graph.atom(*id).is_some() && !owners.contains(id));
    sync.owners = owners;
    if !stereo::has_annotations(graph) {
        sync.released.clear();
        return None;
    }
    let undecided = stereo::undecided_atoms(graph, document.stereo());
    let mut task = Task { graph: MolGraph::new(), targets: BTreeSet::new(), signatures: Vec::new() };
    for molecule in stereo::molecules_of(graph, stereo::annotated_atoms(graph)) {
        let signature = signature(graph, &molecule);
        let released = !molecule.is_disjoint(&sync.released);
        if molecule.is_disjoint(&undecided) && (released || !sync.verified.contains(&signature)) {
            task.targets.extend(&molecule);
            task.signatures.push(signature);
        }
    }
    if task.targets.is_empty() {
        return None;
    }
    // Sólo se envía lo que hay que mirar.
    for atom in graph.atoms().filter(|atom| task.targets.contains(&atom.id)) {
        task.graph.put_atom(atom.clone());
    }
    for bond in graph.bonds().filter(|bond| task.targets.contains(&bond.a1_id)) {
        task.graph.put_bond(bond.clone());
    }
    Some(task)
}

fn apply_changes(document: &mut Document, changes: &[Change]) {
    for change in changes {
        match change {
            Change::Cip(id, label) => document.edit_atom(*id, |atom| atom.stereo_cip.clone_from(label)),
            Change::Ez(id, label) => document.edit_bond(*id, |bond| bond.stereo_ez.clone_from(label)),
        }
    }
}

fn finish(document: &mut Document, sync: &mut Sync, task: &Task, result: Result<Drawn, Fault>) {
    let mut state = document.stereo().clone();
    let touches = |entry: &Value| !entry_atoms(&task.graph, entry).is_disjoint(&task.targets);
    state.contradictions.retain(|entry| !(stereo::is_unverified(entry) && touches(entry)));
    match result {
        Ok(drawn) => {
            let changes = stereo::changes(document.graph(), &drawn, &task.targets, &sync.released);
            if !changes.is_empty() {
                document.amend(|document| apply_changes(document, &changes));
            }
            sync.verified.extend(&task.signatures);
            let graph = document.graph();
            for molecule in stereo::molecules_of(graph, task.targets.iter().copied()) {
                sync.verified.insert(signature(graph, &molecule));
            }
            sync.released.clear();
        }
        // Lo guardado describe el dibujo anterior: no se borra, pero tampoco
        // puede darse por comprobado.
        Err(fault) => state.contradictions.push(stereo::unverified_entry(&task.targets, &fault)),
    }
    document.set_review(state);
    sync.seen = Some(document.revisions().drawing());
}

impl App {
    /// Vigila el dibujo de la pestaña activa y recalcula lo que haga falta.
    pub(crate) fn follow_drawing(&mut self) {
        let Some(tab) = self.tab_mut() else { return };
        if tab.editor.is_busy() || tab.sync.job.is_some() {
            return;
        }
        let id = tab.id;
        if !std::mem::replace(&mut tab.sync.opened, true) {
            tab.sync.owners = atoms_with_own_wedge(tab.editor.document.graph());
            let state = tab.editor.document.stereo();
            if stereo::has_annotations(tab.editor.document.graph()) || state.needs_ez_scan {
                self.check_opened(id);
                return;
            }
        }
        let tab = self.tab_mut().expect("la pestaña sigue abierta");
        let Some(task) = pending(&tab.editor.document, &mut tab.sync) else { return };
        let revision = tab.editor.document.revisions().drawing();
        let cancel = self.work(
            "",
            move |service, cancel| {
                let result = stereo::derive(service, &task.graph, cancel);
                (task, result)
            },
            move |app, (task, result)| {
                let Some(tab) = app.tabs.iter_mut().find(|tab| tab.id == id) else { return };
                tab.sync.job = None;
                let same = tab.editor.document.revisions().drawing() == revision;
                if !same || tab.editor.is_busy() || matches!(result, Err(Fault::Cancelled)) {
                    // El dibujo cambió entretanto: se empieza de nuevo.
                    tab.sync.seen = None;
                    return;
                }
                finish(&mut tab.editor.document, &mut tab.sync, &task, result);
            },
        );
        if let Some(tab) = self.tabs.iter_mut().find(|tab| tab.id == id) {
            tab.sync.job = Some(cancel);
        }
    }

    /// Termina ahora mismo lo que quede por recalcular: antes de guardar o de
    /// exportar, los descriptores tienen que ser los del dibujo.
    pub(crate) fn settle_stereo(&mut self, index: usize) {
        let service = self.jobs.service.clone();
        let Some(tab) = self.tabs.get_mut(index) else { return };
        if let Some(job) = tab.sync.job.take() {
            job.cancel();
            tab.sync.seen = None;
        }
        if let Some(task) = pending(&tab.editor.document, &mut tab.sync) {
            let result = stereo::derive(&service, &task.graph, &Cancel::new());
            finish(&mut tab.editor.document, &mut tab.sync, &task, result);
        }
    }

    /// Contrasta un documento recién abierto con su dibujo, sin cambiarlo.
    fn check_opened(&mut self, id: u64) {
        let Some(tab) = self.tabs.iter_mut().find(|tab| tab.id == id) else { return };
        let document = &tab.editor.document;
        let (graph, state) = (document.graph().clone(), document.stereo().clone());
        let revision = document.revisions().drawing();
        let cancel = self.work(
            "Comprobando la estereoquímica",
            move |service, cancel| {
                let verdict = stereo::verify(service, &graph, &state.contradictions, cancel)?;
                let mut unsure = state.pending_ez.clone();
                let mut drawn = None;
                if state.needs_ez_scan {
                    let reading = stereo::derive(service, &graph, cancel)?;
                    let plain = stereo::undeclared_double_bonds(&graph);
                    unsure = plain.into_iter().filter(|id| reading.ez.contains_key(id)).collect();
                    drawn = Some(reading);
                }
                // Una molécula heredada sin ningún centro ni doble enlace que
                // decidir no plantea pregunta: elegir convenio no cambiaría
                // nada. Pasa con las cuñas de perspectiva de un anillo.
                let mut quiet = Vec::new();
                if !state.pending_reviews.is_empty() {
                    let reading = match drawn {
                        Some(reading) => reading,
                        None => stereo::derive(service, &graph, cancel)?,
                    };
                    quiet = state
                        .pending_reviews
                        .iter()
                        .map(review_atoms)
                        .filter(|component| stereo::nothing_to_decide(&graph, component, &reading))
                        .collect();
                }
                Ok((verdict, unsure, quiet))
            },
            move |app, result: Opening| {
                let Some(tab) = app.tabs.iter_mut().find(|tab| tab.id == id) else { return };
                tab.sync.job = None;
                let busy = tab.editor.is_busy();
                let document = &mut tab.editor.document;
                if document.revisions().drawing() != revision || busy {
                    tab.sync.opened = false;
                    return;
                }
                let mut state = document.stereo().clone();
                match result {
                    Ok((verdict, unsure, quiet)) => {
                        state.contradictions = verdict.contradictions;
                        state.pending_ez = unsure;
                        state.needs_ez_scan = false;
                        state.pending_reviews.retain(|review| !quiet.contains(&review_atoms(review)));
                        state.convention_current = state.pending_reviews.is_empty();
                        document.set_review(state);
                        if !verdict.corrections.is_empty() {
                            document.amend(|document| apply_changes(document, &verdict.corrections));
                        }
                        let graph = document.graph();
                        for molecule in stereo::molecules_of(graph, stereo::annotated_atoms(graph)) {
                            tab.sync.verified.insert(signature(graph, &molecule));
                        }
                    }
                    Err(Fault::Cancelled) => {}
                    Err(fault) => {
                        let atoms = stereo::annotated_atoms(document.graph());
                        if !atoms.is_empty() {
                            let atoms = stereo::molecules_of(document.graph(), atoms).into_iter().flatten();
                            state.contradictions.push(stereo::unverified_entry(&atoms.collect(), &fault));
                            document.set_review(state);
                        }
                    }
                }
                if tab.editor.document.stereo().needs_attention() {
                    app.say("Hay estereoquímica por revisar en este documento.");
                    app.prefs.panel = crate::prefs::Panel::Issues;
                }
            },
        );
        if let Some(tab) = self.tabs.iter_mut().find(|tab| tab.id == id) {
            tab.sync.job = Some(cancel);
        }
    }

    /// Calcula las dos lecturas de cada molécula heredada.
    fn ask_choices(&mut self) {
        let Some(tab) = self.tab_mut() else { return };
        let revision = tab.editor.document.revisions().drawing();
        if tab.sync.choices.as_ref().is_some_and(|(at, _)| *at == revision) || tab.editor.is_busy() {
            return;
        }
        let (id, graph) = (tab.id, tab.editor.document.graph().clone());
        let reviews = reconcile_reviews(&graph, &tab.editor.document.stereo().pending_reviews);
        tab.sync.choices = Some((revision, Vec::new()));
        self.work(
            "Comparando las lecturas",
            move |service, cancel| stereo::choices(service, &graph, &reviews, cancel),
            move |app, result| {
                let Some(tab) = app.tabs.iter_mut().find(|tab| tab.id == id) else { return };
                match result {
                    Ok(choices) => {
                        // Una molécula sin ningún centro ni doble enlace que
                        // decidir no plantea pregunta: las dos lecturas dicen
                        // lo mismo, y preguntar por su convenio sólo estorba.
                        // Pasa con las cuñas de perspectiva de un anillo.
                        let quiet: Vec<BTreeSet<AtomId>> = choices
                            .iter()
                            .filter(|choice| choice.says_nothing())
                            .map(|choice| choice.component.clone())
                            .collect();
                        if !quiet.is_empty() {
                            tab.editor.document.amend(|document| {
                                settle(document, |state| {
                                    state
                                        .pending_reviews
                                        .retain(|review| !quiet.contains(&review_atoms(review)));
                                });
                            });
                        }
                        tab.sync.choices = Some((revision, choices));
                    }
                    Err(fault) => app.fail(fault.to_string()),
                }
            },
        );
    }
}

// --- Decisiones ---------------------------------------------------------------

#[derive(Clone, Debug)]
enum Decision {
    /// Dar por buena una molécula heredada, reflejándola antes o no.
    Convention {
        component: BTreeSet<AtomId>,
        reflect: bool,
    },
    /// El dibujo tiene razón.
    FollowDrawing(Value),
    /// La tiene el descriptor guardado: se corrige el trazo.
    KeepLabel(Value),
    Geometry {
        declare: bool,
    },
    Show(BTreeSet<AtomId>),
}

/// Retira una decisión tomada; la convención queda al día con la última.
fn settle(document: &mut Document, change: impl FnOnce(&mut StereoState)) {
    document.edit_stereo(|state| {
        change(state);
        state.convention_current = !state.needs_attention();
    });
}

/// Intercambia las cuñas y rayados propios de un centro.
fn swap_wedges(document: &mut Document, atom: AtomId) {
    let own: Vec<BondId> = document
        .graph()
        .bonds_of(atom)
        .filter(|bond| bond.a1_id == atom && chemuson_document::stereo::is_directional(bond))
        .map(|bond| bond.id)
        .collect();
    for id in own {
        document.edit_bond(id, |bond: &mut Bond| {
            (bond.style, bond.stereo) = match bond.style {
                BondStyle::Hashed => (BondStyle::Wedge, BondStereo::Up),
                BondStyle::Wedge => (BondStyle::Hashed, BondStereo::Down),
                style if bond.stereo == BondStereo::Up => (style, BondStereo::Down),
                style => (style, BondStereo::Up),
            };
        });
    }
}

fn reflect(document: &mut Document, component: &BTreeSet<AtomId>) {
    let mirror = stereo::reflected(document.graph(), component);
    for id in component {
        if let Some(atom) = mirror.atom(*id) {
            document.move_atom(*id, atom.x, atom.y);
        }
    }
}

fn labels_of(reading: &Reading) -> Vec<Change> {
    let cip = reading.cip.iter().map(|(id, label)| Change::Cip(*id, Some(label.clone())));
    let unlabeled = reading.unlabeled.iter().map(|id| Change::Cip(*id, None));
    cip.chain(unlabeled).collect()
}

fn describe(reading: &Reading) -> String {
    let mut labels: Vec<String> = reading.cip.iter().map(|(id, label)| format!("{id}{label}")).collect();
    labels.extend(reading.ez.values().cloned());
    match labels.len() {
        0 => "sin centros definidos".into(),
        1..=8 => labels.join(", "),
        n => format!("{} y {} más", labels[..7].join(", "), n - 7),
    }
}

/// Avisa de la lectura que coincide con los R/S que guardaba el archivo.
fn agrees(graph: &MolGraph, choice: &Choice, reading: &Reading) -> &'static str {
    let saved: Vec<(AtomId, &str)> = choice
        .component
        .iter()
        .filter_map(|id| Some((*id, graph.atom(*id)?.stereo_cip.as_deref()?)))
        .collect();
    let same = |(id, label): &(AtomId, &str)| reading.cip.get(id).is_some_and(|l| l == label);
    if !saved.is_empty() && saved.iter().all(same) {
        " — coincide con lo guardado"
    } else {
        ""
    }
}

impl App {
    fn decide(&mut self, decision: Decision) {
        let mut choices = self.tab_mut().and_then(|tab| tab.sync.choices.take());
        let mut problem = None;
        self.editor(|editor| {
            if let Decision::Show(atoms) = &decision {
                if let Some(atom) = atoms.first() {
                    editor.reveal(*atom);
                }
                return;
            }
            let bond_of = |entry: &Value| entry["id"].as_i64().unwrap_or(0);
            if let Decision::KeepLabel(entry) = &decision {
                if entry["kind"] == "ez" {
                    // Reflejar una rama cambia la geometría del enlace.
                    let selection =
                        chemuson_document::Selection { bonds: [bond_of(entry)].into(), ..Default::default() };
                    editor.select(selection);
                    if !editor.flip_double_bond() {
                        problem = Some("Ese doble enlace está en un anillo. Corrige el dibujo a mano.");
                        return;
                    }
                }
            }
            editor.edit(|document, _| {
                document.begin("Decidir la estereoquímica");
                match &decision {
                    Decision::Convention { component, reflect: mirrored } => {
                        let list = choices.as_mut().map(|(_, list)| std::mem::take(list)).unwrap_or_default();
                        let choice = list.into_iter().find(|choice| choice.component == *component);
                        if *mirrored {
                            reflect(document, component);
                        }
                        let reading =
                            choice.and_then(|c| if *mirrored { c.reflected } else { Some(c.current) });
                        if let Some(reading) = reading {
                            apply_changes(document, &labels_of(&reading));
                        }
                        settle(document, |state| {
                            state.pending_reviews.retain(|review| review_atoms(review) != *component);
                            // Los R/S se acaban de escribir según lo elegido.
                            state.contradictions.retain(|entry| {
                                entry["kind"] != "cip"
                                    || !entry["id"].as_i64().is_some_and(|id| component.contains(&id))
                            });
                        });
                    }
                    Decision::FollowDrawing(entry) | Decision::KeepLabel(entry) => {
                        let id = bond_of(entry);
                        let follow = matches!(decision, Decision::FollowDrawing(_));
                        let shown = entry["drawn"].as_str().map(str::to_owned);
                        match (follow, entry["kind"] == "ez") {
                            (true, false) => apply_changes(document, &[Change::Cip(id, shown)]),
                            (true, true) => apply_changes(document, &[Change::Ez(id, shown)]),
                            (false, false) => swap_wedges(document, id),
                            (false, true) => {}
                        }
                        settle(document, |state| state.contradictions.retain(|other| other != entry));
                    }
                    Decision::Geometry { declare } => {
                        for id in document.stereo().pending_ez.clone() {
                            document.edit_bond(id, |bond| {
                                if *declare {
                                    bond.ez_from_drawing = true;
                                } else {
                                    (bond.style, bond.stereo) = (BondStyle::Wavy, BondStereo::Either);
                                }
                            });
                        }
                        document.edit_stereo(|state| state.pending_ez.clear());
                    }
                    Decision::Show(_) => {}
                }
                document.commit();
            });
        });
        if let Some(problem) = problem {
            self.say(problem);
        }
    }
}

fn card(ui: &mut Ui, app: &App, add: impl FnOnce(&mut Ui)) {
    let p = app.palette;
    egui::Frame::new()
        .fill(p.field)
        .stroke(egui::Stroke::new(1.0, p.line))
        .corner_radius(8)
        .inner_margin(10)
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            add(ui);
        });
    ui.add_space(6.0);
}

/// Decisiones estereoquímicas pendientes del documento.
pub fn show(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let Some(tab) = app.tab() else { return };
    let graph = tab.editor.document.graph().clone();
    let state = tab.editor.document.stereo().clone();
    let mut decision = None;
    let faint = |text: String| egui::RichText::new(text).size(12.0).color(p.soft);
    if state.needs_attention() {
        ui.add_space(8.0);
        title(
            ui,
            app,
            "Estereoquímica por decidir",
            "ChemUSON no elige por ti cuando el archivo es ambiguo.",
        );
        ui.add_space(6.0);
    }
    if !state.pending_reviews.is_empty() {
        app.ask_choices();
        let choices: Vec<Choice> =
            app.tab().and_then(|t| t.sync.choices.as_ref()).map(|(_, list)| list.clone()).unwrap_or_default();
        ui.label(faint(
            "Este archivo no indica si sus cuñas se guardaron del derecho o reflejadas. \
             Compara con el original y elige."
                .into(),
        ));
        ui.add_space(4.0);
        for (index, choice) in choices.iter().enumerate() {
            card(ui, app, |ui| {
                ui.horizontal(|ui| {
                    ui.label(format!("Molécula {} ({} átomos)", index + 1, choice.component.len()));
                    if ui.link("Ver").clicked() {
                        decision = Some(Decision::Show(choice.component.clone()));
                    }
                });
                ui.label(faint(format!(
                    "Como está: {}{}",
                    describe(&choice.current),
                    agrees(&graph, choice, &choice.current)
                )));
                match &choice.reflected {
                    Some(reading) => {
                        _ = ui.label(faint(format!(
                            "Reflejada: {}{}",
                            describe(reading),
                            agrees(&graph, choice, reading)
                        )))
                    }
                    None => {
                        _ = ui.label(faint("Está unida a átomos ya decididos; no se puede reflejar.".into()))
                    }
                }
                if choice.same_compound() {
                    ui.label(faint("Las dos lecturas son el mismo compuesto.".into()));
                }
                ui.horizontal(|ui| {
                    if ui.button("Dejar como está").clicked() {
                        let component = choice.component.clone();
                        decision = Some(Decision::Convention { component, reflect: false });
                    }
                    if choice.reflected.is_some() && ui.button("Reflejar").clicked() {
                        let component = choice.component.clone();
                        decision = Some(Decision::Convention { component, reflect: true });
                    }
                });
            });
        }
    }
    let undecided = stereo::undecided_atoms(&graph, &state);
    for entry in &state.contradictions {
        let atoms = entry_atoms(&graph, entry);
        // Mientras no se elija la lectura, su R/S no significa nada.
        if entry["kind"] == "cip" && !atoms.is_disjoint(&undecided) {
            continue;
        }
        let (saved, shown) = (entry["saved"].as_str().unwrap_or("?"), entry["drawn"].as_str());
        card(ui, app, |ui| {
            if entry["kind"] == "derivation_error" {
                ui.label("No se pudo comprobar la estereoquímica de una molécula.");
                ui.label(faint("Se volverá a intentar cuando cambie.".into()));
                if ui.link("Ver").clicked() {
                    decision = Some(Decision::Show(atoms.clone()));
                }
                return;
            }
            let names: Vec<String> = atoms
                .iter()
                .filter_map(|id| graph.atom(*id))
                .map(|atom| format!("{}{}", atom.element, atom.id))
                .collect();
            ui.horizontal(|ui| {
                ui.label(names.join("="));
                if ui.link("Ver").clicked() {
                    decision = Some(Decision::Show(atoms.clone()));
                }
            });
            let drawing = match shown {
                Some(label) => format!("el dibujo muestra {label}"),
                None => "el dibujo no lo define".into(),
            };
            ui.label(faint(format!("El archivo guarda {saved}, pero {drawing}.")));
            ui.horizontal(|ui| {
                let follow = match shown {
                    Some(label) => format!("Es {label}"),
                    None => "Dejar sin definir".into(),
                };
                if ui.button(follow).on_hover_text("Se cambia la etiqueta y se conserva el dibujo.").clicked()
                {
                    decision = Some(Decision::FollowDrawing(entry.clone()));
                }
                let keep = ui.button(format!("Es {saved}"));
                if keep.on_hover_text("Se corrige el dibujo y se conserva la etiqueta.").clicked() {
                    decision = Some(Decision::KeepLabel(entry.clone()));
                }
            });
        });
    }
    if !state.pending_ez.is_empty() {
        let count = state.pending_ez.len();
        section(ui, &p, "DOBLES ENLACES");
        ui.label(faint(format!(
            "{count} {} una geometría que quizá no era intencionada: el archivo es antiguo.",
            if count == 1 { "doble enlace muestra" } else { "dobles enlaces muestran" }
        )));
        ui.horizontal(|ui| {
            if ui.button("Es la correcta").on_hover_text("El E/Z dibujado queda declarado.").clicked() {
                decision = Some(Decision::Geometry { declare: true });
            }
            if ui.button("Sin especificar").on_hover_text("Se dibujan como geometría desconocida.").clicked()
            {
                decision = Some(Decision::Geometry { declare: false });
            }
        });
    }
    if let Some(decision) = decision {
        app.decide(decision);
    }
}
