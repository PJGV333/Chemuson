//! Panel de análisis: fórmula, masas, análisis elemental e identificadores.

use std::collections::BTreeMap;

use chemuson_chemistry::coordination::{spheres, Sphere};
use chemuson_chemistry::elemental::{self, Composition, Found, Pattern, Species, Substance};
use chemuson_chemistry::naming::{self, Grouped, Preference, Report, NO_NAME};
use chemuson_chemistry::{formats, stereo, Cancel};
use chemuson_document::relation::{self, Kind};
use chemuson_document::{AtomId, MolGraph, Point, Rect, Relation, RichText, Selection};
use egui::{Align, Layout, Sense, Ui, Vec2};
use serde_json::Value;

use crate::app::App;
use crate::inspector::title;
use crate::theme::semibold;
use crate::widgets::{row, section, tip};

/// Documento, dibujo, átomos y declaraciones a los que corresponde un resultado. El dibujo entero: mover un
/// átomo al otro lado de un doble enlace o de una cuña da otro SMILES y otro nombre.
type Key = (u64, (u64, u64, u64), Vec<AtomId>, Vec<Relation>);

#[derive(Default)]
pub struct Analysis {
    key: Option<Key>,
    job: Option<Cancel>,
    result: Option<Result<Value, String>>,
    /// De qué es `result`. Mientras se calcula el nuevo sigue a la vista el anterior, para que el
    /// panel no parpadee, pero dicho y sin dejar copiarlo.
    shown: Option<Key>,
    /// Si algo de lo dibujado parece una proyección de Fischer y no se está leyendo como tal.
    unread_projection: bool,
    /// Los metales dibujados: cómo se leen sus ligandos.
    spheres: Vec<Centre>,
    /// El nombre se busca aparte: tarda más que todo lo demás junto y no
    /// debe retrasar la fórmula ni las masas.
    name_key: Option<Key>,
    name_job: Option<Cancel>,
    name: Option<Result<Report, String>>,
    molecules: usize,
    /// Las partes que se pesan juntas, según lo declarado, y cuántas declaraciones ya no valen.
    substances: Vec<Substance>,
    stale: usize,
    /// El nombre de cada una, y lo que conviene saber de ella.
    groups: Vec<(Grouped, Option<&'static str>)>,
    pub(crate) found: BTreeMap<String, String>,
}

/// Un metal con sus ligandos, ya en palabras.
struct Centre {
    element: String,
    ligands: String,
    oxidation: Result<String, &'static str>,
}

fn centres(graph: &MolGraph) -> Vec<Centre> {
    let m = chemuson_document::perception::structural(graph);
    let told = |one: Sphere| {
        let mut counts: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for ligand in &one.ligands {
            *counts.entry((ligand.denticity(), ligand.hapticity().unwrap_or(1))).or_default() += 1;
        }
        let kind = |((sites, atoms), count): ((usize, usize), usize)| {
            let name = match (sites, atoms) {
                (1, 1) => "monodentado".to_owned(),
                (1, atoms) => format!("η{}", superscript(atoms)),
                (2, _) => "bidentado".to_owned(),
                (3, _) => "tridentado".to_owned(),
                (4, _) => "tetradentado".to_owned(),
                (sites, _) => format!("unido por {sites} sitios"),
            };
            let plural = if count > 1 && name.ends_with("dentado") { "s" } else { "" };
            format!("{count} {name}{plural}")
        };
        let mut all: Vec<String> = counts.into_iter().map(kind).collect();
        let bridges = one.ligands.iter().filter(|ligand| !ligand.bridges.is_empty()).count();
        if bridges > 0 {
            all.push(format!("{bridges} en puente"));
        }
        if !one.metals.is_empty() {
            all.push(format!("{} metal", one.metals.len()));
        }
        Centre {
            element: m.atom(one.metal).element.clone(),
            ligands: format!("ligandos, {}", all.join(", ")),
            oxidation: one.oxidation.map(naming::roman).map_err(|why| why.why()),
        }
    };
    spheres(&m).into_iter().map(told).collect()
}

fn superscript(value: usize) -> String {
    value.to_string().chars().filter_map(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(c.to_digit(10)? as usize)).collect()
}

fn coordination_section(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    if app.analysis.spheres.is_empty() {
        return;
    }
    section(ui, &p, "COORDINACIÓN");
    let centres = std::mem::take(&mut app.analysis.spheres);
    for one in &centres {
        ui.label(format!("{}: {}", one.element, one.ligands));
        let name = format!("{}: oxidación", one.element);
        match &one.oxidation {
            Ok(state) => value_row(app, ui, &name, state),
            Err(why) => {
                row(ui, &p, &name, |ui| _ = ui.label("Sin determinar"));
                ui.label(egui::RichText::new(format!("No se determina: {why}.")).size(11.5).color(p.faint));
            }
        }
    }
    app.analysis.spheres = centres;
    let note = "La geometría no se deduce del dibujo, y el nombre no la afirma.";
    ui.label(egui::RichText::new(note).size(11.5).color(p.faint));
}

impl Analysis {
    pub fn result(&self) -> Option<&Result<Value, String>> {
        self.result.as_ref()
    }

    /// Las partes en que lo declarado divide el dibujo, con su fórmula y su masa.
    pub fn substances(&self) -> &[Substance] {
        &self.substances
    }

    /// El nombre buscado, si ya está.
    pub fn name(&self) -> Option<&Result<Report, String>> {
        self.name.as_ref()
    }
}

/// Qué es lo que enseña un panel respecto de lo que hay dibujado ahora.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Freshness {
    /// Nada que enseñar: no hay dibujo, o aún no hay resultado.
    Empty,
    /// El resultado, o el error, es de lo que hay dibujado.
    Current,
    /// Es del dibujo anterior y se está calculando el nuevo.
    Previous,
}

impl App {
    /// De cuándo es lo que enseña el panel de análisis.
    pub fn analysis_freshness(&self) -> Freshness {
        let (Some(tab), Some(shown), Some(_)) = (self.tab(), &self.analysis.shown, &self.analysis.result)
        else {
            return Freshness::Empty;
        };
        let now = (tab.id, tab.editor.document.revisions().drawing());
        let related = shown.3 == tab.editor.document.relations();
        if (shown.0, shown.1) == now && related && self.analysis.key.as_ref() == Some(shown) {
            Freshness::Current
        } else {
            Freshness::Previous
        }
    }

    /// El análisis de lo que hay dibujado ahora, si ya está.
    pub(crate) fn current_analysis(&self) -> Option<&Value> {
        let fresh = self.analysis_freshness() == Freshness::Current;
        self.analysis.result.as_ref().filter(|_| fresh)?.as_ref().ok()
    }
}

impl App {
    pub(crate) fn update_analysis(&mut self) {
        let Some(tab) = self.tab() else {
            self.analysis.result = None;
            return;
        };
        let (document, selection) = (&tab.editor.document, &tab.editor.selection);
        if tab.editor.is_busy() {
            return;
        }
        let drawing = document.revisions().drawing();
        let atoms = selection.covered_atoms(document.graph()).into_iter().collect();
        let key = (tab.id, drawing, atoms, tab.editor.document.relations().to_vec());
        if self.analysis.key.as_ref() == Some(&key) {
            return;
        }
        let (graph, relations) = crate::chemistry::chosen_related(document, selection);
        let projection = !chemuson_document::fischer::unread(&graph, None).is_empty();
        // Lo de otro documento no se queda ni un momento.
        if self.analysis.shown.as_ref().is_some_and(|shown| shown.0 != key.0) {
            self.analysis.result = None;
        }
        self.analysis.unread_projection = projection;
        self.analysis.spheres = centres(&graph);
        self.analysis.molecules = stereo::molecules_of(&graph, graph.atoms().map(|a| a.id)).len();
        self.analysis.key = Some(key.clone());
        if let Some(job) = self.analysis.job.take() {
            job.cancel();
        }
        if graph.is_empty() {
            self.analysis.result = None;
            return;
        }
        let job = self.work(
            "Calculando",
            move |service, cancel| {
                let value = formats::summary(service, &graph, cancel)?;
                let (substances, stale) = elemental::related(&graph, &relations, &value);
                Ok::<_, String>((value, substances, stale))
            },
            move |app, result| {
                if app.analysis.key.as_ref() == Some(&key) {
                    app.analysis.job = None;
                    let result = result.map(|(value, substances, stale)| {
                        (app.analysis.substances, app.analysis.stale) = (substances, stale);
                        value
                    });
                    app.analysis.result = Some(result);
                    app.analysis.shown = Some(key);
                }
            },
        );
        self.analysis.job = Some(job);
    }

    /// Busca el nombre sistemático de lo que haya dibujado o seleccionado.
    fn update_name(&mut self) {
        let Some(tab) = self.tab() else { return };
        if tab.editor.is_busy() {
            return;
        }
        let drawing = tab.editor.document.revisions().drawing();
        let atoms = tab.editor.selection.covered_atoms(tab.editor.document.graph()).into_iter().collect();
        let key = (tab.id, drawing, atoms, tab.editor.document.relations().to_vec());
        if self.analysis.name_key.as_ref() == Some(&key) {
            return;
        }
        let (graph, relations) =
            crate::chemistry::chosen_related(&tab.editor.document, &tab.editor.selection);
        self.analysis.name_key = Some(key.clone());
        self.analysis.name = None;
        self.analysis.groups.clear();
        if let Some(job) = self.analysis.name_job.take() {
            job.cancel();
        }
        if graph.is_empty() {
            return;
        }
        let job = self.work(
            "Buscando el nombre",
            move |service, cancel| {
                let (groups, _) = naming::describe_related(service, &graph, &relations, cancel)
                    .map_err(|e| e.to_string())?;
                let report = naming::overall(&groups);
                let noted: Vec<_> = groups.into_iter().map(|one| (one.clone(), one.note(&graph))).collect();
                Ok::<_, String>((report, noted))
            },
            move |app, result| {
                if app.analysis.name_key.as_ref() == Some(&key) {
                    app.analysis.name_job = None;
                    app.analysis.name = Some(result.map(|(report, groups)| {
                        app.analysis.groups = groups;
                        report
                    }));
                }
            },
        );
        self.analysis.name_job = Some(job);
    }

    /// Escribe los resultados debajo de la estructura.
    fn write_analysis(&mut self, text: &str) {
        self.editor(|editor| {
            let (document, selection) = (&editor.document, &editor.selection);
            let graph = crate::chemistry::chosen(document, selection);
            let Some(area) = Rect::from_points(graph.atoms().map(|a| Point::new(a.x, a.y))) else { return };
            let style = chemuson_editor::insert::text_style(document);
            let (first, rest) = text.split_once('\n').unwrap_or((text, ""));
            let markup = format!("{}\n{rest}", formula_markup(first));
            let content = RichText::plain("", style).from_markup(&markup);
            let at = Point::new(area.x, area.y + area.h + 24.0);
            let item = chemuson_editor::insert::text_item(at, content);
            let id = editor.edit(|d, _| d.add_annotation(item));
            editor.set_tool(chemuson_editor::Tool::Select);
            editor.select(Selection { annotations: [id].into(), ..Selection::default() });
        });
    }
}

/// El nombre de cada fila numérica del panel. La unidad va en el nombre, no
/// en el valor, para que al pulsar la fila se copie sólo el número. Las que
/// no llevan unidad son adimensionales y están declaradas en `WITHOUT_UNIT`:
/// un recuento, un cociente o un logaritmo no la tienen; una masa sí.
pub(crate) mod rows {
    pub const CHARGE: &str = "Carga total";
    pub const MOLAR_MASS: &str = "Masa molar (g/mol)";
    pub const MONOISOTOPIC: &str = "Masa monoisotópica (Da)";
    pub const LOGP: &str = "logP";
    pub const TPSA: &str = "TPSA (Å²)";
    pub const DONORS: &str = "Donadores de H";
    pub const ACCEPTORS: &str = "Aceptores de H";
    pub const ROTATABLE: &str = "Enlaces rotables";
    pub const RINGS: &str = "Anillos";
    pub const CSP3: &str = "Fracción sp³";
    pub const LIPINSKI: &str = "Fallos de Lipinski";

    /// El censo de filas y la lista de las adimensionales: es lo que
    /// comprueba la prueba de unidades.
    #[cfg(test)]
    pub const ALL: [&str; 11] =
        [CHARGE, MOLAR_MASS, MONOISOTOPIC, LOGP, TPSA, DONORS, ACCEPTORS, ROTATABLE, RINGS, CSP3, LIPINSKI];
    #[cfg(test)]
    pub const WITHOUT_UNIT: [&str; 8] = [CHARGE, LOGP, DONORS, ACCEPTORS, ROTATABLE, RINGS, CSP3, LIPINSKI];
}

/// Lo que copia «Copiar todo» y escribe «Escribir en la hoja». Un nombre que no dice la molécula
/// entera no entra: fuera del panel perdería el aviso de que le falta algo.
fn summary_text(
    value: &Value,
    composition: &Composition,
    report: Option<&Report>,
    formula: Option<&str>,
) -> String {
    // La fórmula va la primera: `write_analysis` le da formato de fórmula a
    // esa línea y deja el resto en texto llano.
    let mut lines = vec![format!("Fórmula: {}", formula.or(value["formula"].as_str()).unwrap_or_default())];
    if let Some(report) = report {
        lines.push(match &report.name {
            Some(name) => format!("Nombre: {}", name.text),
            None => format!("{NO_NAME}."),
        });
    }
    let (molar, exact) = masses_of(value);
    if let Some(mass) = molar {
        lines.push(format!("Masa molar: {mass:.2} g/mol"));
    }
    if let Some(mass) = exact {
        lines.push(format!("Masa monoisotópica: {mass:.4} Da"));
    }
    if molar.is_none() {
        lines.push(UNDEFINED.to_owned());
        return lines.join("\n");
    }
    if let Some(pattern) = Pattern::of_summary(value) {
        let what = if pattern.mz { "m/z" } else { "Da" };
        let peaks: Vec<String> =
            pattern.peaks.iter().map(|(at, percent)| format!("{at:.4} ({percent:.1} %)")).collect();
        lines.push(format!("Patrón isotópico ({what}) de {}: {}", pattern.about(), peaks.join(", ")));
    }
    let percentages: Vec<String> =
        composition.percentages().iter().map(|(e, percent)| format!("{e}, {percent:.2}")).collect();
    lines.push(format!("Análisis elemental (% en masa): {}", percentages.join("; ")));
    lines.join("\n")
}

const UNDEFINED: &str = "Sin masa: el dibujo tiene partes sin definir.";

/// La masa molar y la monoisotópica. Con partes variables —un grupo R— no hay ninguna de las
/// dos: contarlas por cero daría un número con pinta de masa y que no lo es. Salen de la misma
/// composición que el análisis elemental, con la misma tabla; la de un ion lleva descontados los
/// electrones que le faltan, igual que su patrón isotópico.
fn masses_of(value: &Value) -> (Option<f64>, Option<f64>) {
    let Some(species) = Species::of_summary(value) else { return (None, None) };
    (Some(species.composition.weight()), species.monoisotopic())
}

/// Un valor que se copia al pulsarlo.
/// Una fórmula escrita como se escribe una fórmula: C₆H₁₂O₆, no C6H12O6.
pub(crate) fn formula_job(formula: &str, color: egui::Color32, size: f32) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob::default();
    let mut previous = ' ';
    for c in formula.chars() {
        let under = c.is_ascii_digit() && (previous.is_ascii_alphanumeric() || previous == ')');
        let format = egui::TextFormat {
            font_id: egui::FontId::proportional(if under { size * 0.72 } else { size }),
            color,
            valign: egui::Align::BOTTOM,
            ..Default::default()
        };
        job.append(&c.to_string(), 0.0, format);
        previous = c;
    }
    job
}

/// El nombre sistemático, si dice la molécula entera.
///
/// Cuando no lo hay se dice por qué, y el resto del panel sigue igual. Lo que el motor haya llegado
/// a juntar se enseña aparte, plegado y como diagnóstico: no se copia ni se escribe como un nombre.
fn name_row(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    match app.analysis.name.clone() {
        None => {
            ui.label(egui::RichText::new("Buscándolo…").size(12.0).color(p.soft));
        }
        Some(Err(error)) => {
            ui.label(egui::RichText::new(format!("No se pudo buscar: {error}")).size(12.0).color(p.soft));
        }
        Some(Ok(report)) => {
            let small = |text: String| egui::RichText::new(text).size(11.5).color(p.faint);
            if let Some(name) = &report.name {
                if !crate::guide::stands_for(app, ui, &name.text) {
                    name_text(app, ui, &name.text);
                }
                let note = match report.preference {
                    Preference::ByRules => None,
                    Preference::Pending => {
                        Some("Correcto. La IUPAC no fija todavía uno preferido para esto.")
                    }
                    Preference::General => Some("Correcto, aunque la IUPAC prefiere otro."),
                };
                if let Some(note) = note {
                    ui.label(small(note.into()));
                }
                return;
            }
            ui.label(egui::RichText::new(format!("{NO_NAME}.")).size(12.0).color(p.soft));
            egui::CollapsingHeader::new(small("Diagnóstico".into())).id_salt("diagnóstico del nombre").show(
                ui,
                |ui| {
                    if let Some(why) = &report.why {
                        ui.label(small(format!("Motivo: {why}.")));
                    }
                    if let Some(partial) = &report.partial {
                        ui.label(small(format!("Parcial, no es el nombre: «{}».", partial.text)));
                        ui.label(small(format!("No cuenta {}.", partial.omits.join(", "))));
                    }
                },
            );
        }
    }
}

fn value_row(app: &mut App, ui: &mut Ui, name: &str, shown: &str) {
    value_row_as(app, ui, name, shown, false)
}

fn value_row_as(app: &mut App, ui: &mut Ui, name: &str, shown: &str, formula: bool) {
    let p = app.palette;
    row(ui, &p, name, |ui| {
        let width = ui.available_width();
        let mut job = if formula {
            formula_job(shown, p.text, 13.0)
        } else {
            egui::text::LayoutJob::simple_singleline(
                shown.to_owned(),
                egui::FontId::proportional(13.0),
                p.text,
            )
        };
        job.wrap = egui::text::TextWrapping::truncate_at_width(width - 4.0);
        let galley = ui.painter().layout_job(job);
        let (rect, response) = ui.allocate_exact_size(Vec2::new(width, 26.0), Sense::click());
        response.widget_info(|| {
            egui::WidgetInfo::labeled(egui::Role::Button, true, format!("Copiar {name}: {shown}"))
        });
        crate::widgets::surface(ui, rect, &response, false, true, &p);
        let at = egui::Align2::LEFT_CENTER
            .align_size_within_rect(galley.size(), rect.shrink2(Vec2::new(4.0, 0.0)));
        ui.painter().galley(at.min, galley, p.text);
        copies(app, response, name, shown);
    });
}

/// Pulsar un valor lo copia, si sigue siendo el de lo que hay dibujado.
fn copies(app: &mut App, response: egui::Response, name: &str, shown: &str) {
    if tip(response, &app.palette, "Pulsa para copiar", shown, "").clicked() {
        if app.analysis_freshness() == Freshness::Current {
            app.copy_text(shown.to_owned());
            app.say(format!("{name}: copiado"));
        } else {
            app.say("Ese valor es del dibujo anterior. Espera al nuevo.");
        }
    }
}

/// El nombre, entero: si no cabe al lado de su rótulo se escribe debajo, en las líneas que haga
/// falta. Cortado con puntos suspensivos no se distingue de uno que esté mal.
fn name_text(app: &mut App, ui: &mut Ui, shown: &str) {
    let p = app.palette;
    let font = egui::FontId::proportional(13.0);
    let short = ui.painter().layout_no_wrap(shown.to_owned(), font.clone(), p.text).size().x;
    if short < ui.available_width() * 0.5 {
        return value_row(app, ui, "Nombre", shown);
    }
    let width = ui.available_width();
    let mut job = egui::text::LayoutJob::simple(shown.to_owned(), font, p.text, width - 8.0);
    job.wrap.break_anywhere = true;
    let galley = ui.painter().layout_job(job);
    let (rect, response) = ui.allocate_exact_size(Vec2::new(width, galley.size().y + 8.0), Sense::click());
    response.widget_info(|| {
        egui::WidgetInfo::labeled(egui::Role::Button, true, format!("Copiar Nombre: {shown}"))
    });
    crate::widgets::surface(ui, rect, &response, false, true, &p);
    ui.painter().galley(rect.min + Vec2::new(4.0, 4.0), galley, p.text);
    copies(app, response, "Nombre", shown);
}

pub fn show(app: &mut App, ui: &mut Ui) {
    app.update_analysis();
    app.update_name();
    let p = app.palette;
    let selected = app
        .tab()
        .is_some_and(|tab| !tab.editor.selection.atoms.is_empty() || !tab.editor.selection.bonds.is_empty());
    let what = match (app.analysis.molecules, selected) {
        (0, _) => "Dibuja una estructura para analizarla.",
        (1, true) => "De la estructura seleccionada.",
        (1, false) => "De la estructura dibujada.",
        (_, true) => "De toda la selección en conjunto.",
        (_, false) => "De toda la hoja. Selecciona una molécula para analizarla sola.",
    };
    title(ui, app, "Análisis", what);
    let value = match app.analysis.result.clone() {
        None if app.analysis.job.is_some() => {
            ui.add_space(8.0);
            ui.label("Calculando…");
            return;
        }
        None => return,
        Some(Err(error)) => {
            ui.add_space(8.0);
            ui.colored_label(p.danger, error);
            return;
        }
        Some(Ok(value)) => value,
    };
    let current = app.analysis_freshness() == Freshness::Current;
    // El renglón está siempre: que aparezca el aviso no mueve lo de debajo.
    let note = if current { "" } else { "Del dibujo anterior: recalculando…" };
    ui.label(egui::RichText::new(note).size(11.5).color(p.accent));
    let composition: Composition = value["composition"]
        .as_object()
        .into_iter()
        .flatten()
        .filter_map(|(element, count)| Some((element.clone(), count.as_f64()?)))
        .collect();
    if value["formula"].is_null() {
        let reason = value["descriptors_error"].as_str().unwrap_or("La estructura no es válida.");
        ui.add_space(8.0);
        ui.colored_label(p.danger, format!("No se puede calcular: {reason}"));
        return;
    }
    related_section(app, ui);
    if app.analysis.substances.len() > 1 && app.analysis.substances.iter().any(|one| one.kind.is_some()) {
        return separate_sections(app, ui, &value, current);
    }
    // La de una sustancia declarada conserva sus piezas: «C2H3NaO2·3H2O».
    let declared = match &app.analysis.substances[..] {
        [one] if one.kind.is_some() => one.formula(),
        _ => None,
    };
    let formula = declared.clone().or(value["formula"].as_str().map(str::to_owned)).unwrap_or_default();
    section(ui, &p, "NOMBRE");
    name_row(app, ui);
    if let [(_, Some(note))] = app.analysis.groups[..] {
        ui.label(egui::RichText::new(note).size(11.5).color(p.faint));
    }
    crate::guide::show(app, ui);
    coordination_section(app, ui);
    section(ui, &p, "FÓRMULA Y MASA");
    value_row_as(app, ui, "Fórmula", &formula, true);
    if app.analysis.molecules > 1 {
        let charge = value["charge"].as_i64().unwrap_or(0);
        let shown = if charge == 0 { "0".to_owned() } else { format!("{charge:+}") };
        value_row(app, ui, rows::CHARGE, &shown);
    }
    // La masa molar lleva unidad y la monoisotópica es otra cosa: la del
    // ion o la molécula con el isótopo más abundante de cada elemento. La
    // unidad va en el nombre para que al pulsar se copie sólo el número.
    let (molar, exact) = masses_of(&value);
    for (name, shown) in [
        (rows::MOLAR_MASS, molar.map(|mass| format!("{mass:.2}"))),
        (rows::MONOISOTOPIC, exact.map(|mass| format!("{mass:.4}"))),
    ] {
        match shown {
            Some(shown) => value_row(app, ui, name, &shown),
            None => row(ui, &p, name, |ui| _ = ui.label("Sin definir")),
        }
    }
    if molar.is_some() {
        peaks(ui, app, &value);
    }
    let named = match app.analysis.name.clone() {
        Some(Ok(report)) => Some(report),
        _ => None,
    };
    let text = summary_text(&value, &composition, named.as_ref(), declared.as_deref());
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        if !current {
            ui.disable();
        }
        if ui.button("Copiar todo").clicked() {
            app.copy_text(text.clone());
            app.say("Análisis copiado");
        }
        if ui.button("Escribir en la hoja").clicked() {
            app.write_analysis(&text);
        }
    });
    if molar.is_some() {
        elemental_section(app, ui, &formula, &composition);
    }
    variables(app, ui);
    identifiers(app, ui, &value);
    if app.analysis.unread_projection && current {
        ui.add_space(4.0);
        ui.label(
            egui::RichText::new(
                "Parece una proyección de Fischer. Tal como está no declara la configuración de esos centros.",
            )
            .size(12.0)
            .color(p.soft),
        );
        if ui.button("Leer como Fischer").clicked() {
            app.run(crate::commands::find("structure.fischer"));
        }
    }
    section(ui, &p, "PROPIEDADES CALCULADAS");
    let d = &value["descriptors"];
    if d.is_null() {
        ui.add_space(4.0);
        ui.label(
            egui::RichText::new("No se pueden calcular mientras el dibujo tenga partes sin definir.")
                .size(12.0)
                .color(p.faint),
        );
        return;
    }
    let whole = |v: &Value| v.as_f64().map(|v| format!("{v:.0}")).unwrap_or_default();
    let decimal = |v: &Value| v.as_f64().map(|v| format!("{v:.2}")).unwrap_or_default();
    for (name, text) in [
        (rows::LOGP, decimal(&d["logp"])),
        (rows::TPSA, decimal(&d["tpsa"])),
        (rows::DONORS, whole(&d["hbd"])),
        (rows::ACCEPTORS, whole(&d["hba"])),
        (rows::ROTATABLE, whole(&d["rotatable_bonds"])),
        (rows::RINGS, whole(&value["rings"])),
        (rows::CSP3, decimal(&value["fraction_csp3"])),
        (rows::LIPINSKI, whole(&d["lipinski_violations"])),
    ] {
        value_row(app, ui, name, &text);
    }
}

fn identifiers(app: &mut App, ui: &mut Ui, value: &Value) {
    let p = app.palette;
    section(ui, &p, "IDENTIFICADORES");
    for (name, key) in [("SMILES", "smiles"), ("InChI", "inchi"), ("InChIKey", "inchikey")] {
        match value[key].as_str().filter(|text| !text.is_empty()) {
            Some(text) => value_row(app, ui, name, text),
            None => row(ui, &p, name, |ui| _ = ui.label("No disponible")),
        }
    }
}

/// Cómo se dice en el panel lo que puede ser un grupo de piezas.
fn told(kind: Kind) -> &'static str {
    match kind {
        Kind::Salt => "Sal",
        Kind::Hydrate => "Hidrato",
        Kind::Solvate => "Solvato",
        Kind::Adduct => "Aducto",
        Kind::Mixture => "Mezcla",
        Kind::Independent => "Independientes",
    }
}

/// Lo declarado de todas las piezas elegidas, si es una sola cosa.
fn declared(graph: &MolGraph, relations: &[Relation]) -> Option<Kind> {
    let pieces = graph.components();
    let all = |one: &&Relation| one.live(&pieces).is_some_and(|live| live.len() == pieces.len());
    let usable = relation::groups(graph, relations).1 == 0;
    relations.iter().rfind(all).filter(|_| usable).map(|one| one.kind)
}

/// Qué son juntas las piezas sueltas: no se deduce, lo dice quien dibuja.
fn related_section(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    if app.analysis.molecules < 2 {
        return;
    }
    let Some(tab) = app.tab() else { return };
    let (document, selection) = (&tab.editor.document, &tab.editor.selection);
    let (graph, relations) = crate::chemistry::chosen_related(document, selection);
    let some = !relations.is_empty();
    let now = declared(&graph, &relations);
    section(ui, &p, "PIEZAS SUELTAS");
    let shown = match now {
        Some(kind) => told(kind),
        None if some => "Varias declaraciones",
        None => "Sin declarar",
    };
    let mut wanted = None;
    row(ui, &p, "Juntas son", |ui| {
        let width = ui.available_width();
        egui::ComboBox::from_id_salt("relación").selected_text(shown).width(width).show_ui(ui, |ui| {
            if ui.selectable_label(!some, "Sin declarar").clicked() {
                wanted = Some(None);
            }
            for kind in Kind::ALL {
                if ui.selectable_label(now == Some(kind), told(kind)).clicked() {
                    wanted = Some(Some(kind));
                }
            }
        });
    });
    if let Some(kind) = wanted {
        app.relate(kind);
    }
    if app.analysis.stale > 0 {
        ui.label(
            egui::RichText::new(
                "Una declaración ya no describe el dibujo: alguna pieza ha cambiado, falta o se ha unido a otra. \
                 No se está usando.",
            )
            .size(12.0)
            .color(p.soft),
        );
        if ui.button("Retirarla").clicked() {
            app.editor(|editor| {
                editor.edit(|document, _| document.drop_stale_relations());
            });
        }
    }
}

impl App {
    /// Declara qué son juntas las piezas seleccionadas, o todas si no hay selección.
    pub fn relate(&mut self, kind: Option<Kind>) {
        let mut refused = None;
        self.change(|document, selection| {
            let mut atoms = selection.covered_atoms(document.graph());
            if atoms.is_empty() {
                atoms = document.graph().atoms().map(|atom| atom.id).collect();
            }
            refused = document.relate(&atoms, kind).err();
        });
        if let Some(why) = refused {
            self.say(why.to_string());
        }
    }
}

/// Varias sustancias: cada una con lo suyo. De todas juntas no hay fórmula ni masa que dar.
fn separate_sections(app: &mut App, ui: &mut Ui, value: &Value, current: bool) {
    let p = app.palette;
    let small = |text: &str| egui::RichText::new(text.to_owned()).size(11.5).color(p.faint);
    let substances = app.analysis.substances.clone();
    let groups = app.analysis.groups.clone();
    let mut lines = Vec::new();
    for (at, one) in substances.iter().enumerate() {
        let kind =
            one.kind.filter(|kind| kind.is_one()).map(|kind| format!(" · {}", told(kind).to_uppercase()));
        section(ui, &p, &format!("PARTE {}{}", at + 1, kind.unwrap_or_default()));
        match groups.get(at).map(|(group, _)| &group.report) {
            Some(report) => match &report.name {
                Some(name) => {
                    name_text(app, ui, &name.text);
                    lines.push(format!("Nombre: {}", name.text));
                }
                None => _ = ui.label(small(&format!("{NO_NAME}: {}.", report.why.as_deref().unwrap_or("")))),
            },
            None => _ = ui.label(small("Buscándolo…")),
        }
        if let Some(formula) = one.formula() {
            value_row_as(app, ui, "Fórmula", &formula, true);
            lines.push(format!("Fórmula: {formula}"));
        }
        let sum = one.species.as_deref().map(Species::together);
        match sum.map(|sum| sum.composition.weight()) {
            Some(mass) => {
                value_row(app, ui, rows::MOLAR_MASS, &format!("{mass:.2}"));
                lines.push(format!("Masa molar: {mass:.2} g/mol"));
            }
            None => row(ui, &p, rows::MOLAR_MASS, |ui| _ = ui.label("Sin definir")),
        }
        if let Some((_, Some(note))) =
            groups.get(at).filter(|(group, _)| group.kind.is_some_and(Kind::is_one))
        {
            ui.label(small(note));
        }
    }
    ui.add_space(6.0);
    ui.label(small(
        "Son partes separadas: juntas no tienen una fórmula ni una masa. Selecciona una para ver su análisis entero.",
    ));
    if ui.add_enabled(current, egui::Button::new("Copiar todo")).clicked() {
        app.copy_text(lines.join("\n"));
        app.say("Análisis copiado");
    }
    identifiers(app, ui, value);
}

fn peaks(ui: &mut Ui, app: &mut App, value: &Value) {
    let p = app.palette;
    let Some(pattern) = Pattern::of_summary(value) else { return };
    // De una molécula se listan masas, en dalton; de un ion, m/z, que es un cociente y no lleva
    // unidad, y que sin decir de qué ion es no dice nada.
    section(ui, &p, if pattern.mz { "PATRÓN ISOTÓPICO (m/z)" } else { "PATRÓN ISOTÓPICO (M, Da)" });
    if pattern.mz {
        ui.label(egui::RichText::new(format!("De {}.", pattern.about())).size(11.5).color(p.faint));
    }
    for (mz, percent) in pattern.peaks.into_iter().take(12) {
        let (rect, response) = ui.allocate_exact_size(Vec2::new(ui.available_width(), 18.0), Sense::hover());
        response.widget_info(|| {
            egui::WidgetInfo::labeled(egui::Role::Label, true, format!("{mz:.4}: {percent:.1} %"))
        });
        let font = egui::FontId::proportional(12.0);
        let paint = ui.painter();
        paint.text(rect.left_center(), egui::Align2::LEFT_CENTER, format!("{mz:.4}"), font.clone(), p.text);
        paint.text(rect.right_center(), egui::Align2::RIGHT_CENTER, format!("{percent:.1} %"), font, p.soft);
        let bar = egui::Rect::from_min_max(
            egui::pos2(rect.min.x + 78.0, rect.center().y - 3.0),
            egui::pos2(rect.max.x - 56.0, rect.center().y + 3.0),
        );
        paint.rect_filled(bar, 3, p.hover);
        let mut full = bar;
        full.set_width((bar.width() * percent as f32 / 100.0).max(2.0));
        paint.rect_filled(full, 3, p.accent);
    }
}

/// Grupos R y repeticiones de polímero: lo que la fórmula no puede decir.
fn variables(app: &mut App, ui: &mut Ui) {
    let p = app.palette;
    let Some(tab) = app.tab() else { return };
    let document = &tab.editor.document;
    let mut groups: Vec<(String, String)> = Vec::new();
    for atom in document.graph().atoms() {
        if !is_r_group(&atom.element) {
            continue;
        }
        let list = atom.r_group_substituents.join(", ");
        let text = if list.is_empty() { "sin indicar".to_owned() } else { list };
        if !groups.iter().any(|(name, _)| *name == atom.element) {
            groups.push((atom.element.clone(), text));
        }
    }
    let mut repeats: Vec<String> = Vec::new();
    for note in document.annotations() {
        if let chemuson_document::AnnotationKind::Bracket(bracket) = &note.kind {
            if let Some(label) = bracket.repeat_label.as_deref().filter(|l| !l.is_empty()) {
                repeats.push(label.to_owned());
            }
        }
    }
    if groups.is_empty() && repeats.is_empty() {
        return;
    }
    section(ui, &p, "PARTES VARIABLES");
    for (name, substituents) in &groups {
        value_row(app, ui, name, substituents);
    }
    for (index, label) in repeats.iter().enumerate() {
        let name =
            if repeats.len() == 1 { "Repetición".to_owned() } else { format!("Repetición {}", index + 1) };
        value_row(app, ui, &name, label);
    }
}

/// «R», «R1», «R2»… como en la notación de Markush.
pub fn is_r_group(label: &str) -> bool {
    label == "R"
        || label
            .strip_prefix('R')
            .is_some_and(|rest| !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()))
}

fn elemental_section(app: &mut App, ui: &mut Ui, formula: &str, composition: &Composition) {
    let p = app.palette;
    section(ui, &p, "ANÁLISIS ELEMENTAL (% EN MASA)");
    let percentages = composition.percentages();
    let right = |ui: &mut Ui, width: f32, text: egui::RichText| {
        ui.allocate_ui_with_layout(Vec2::new(width, 22.0), Layout::right_to_left(Align::Center), |ui| {
            ui.set_min_width(width);
            ui.label(text);
        });
    };
    ui.horizontal(|ui| {
        ui.add_space(30.0);
        for (width, name) in [(64.0, "Calculado"), (74.0, "Encontrado"), (56.0, "Dif.")] {
            right(ui, width, egui::RichText::new(name).size(11.5).color(p.faint));
        }
    });
    let mut found = Found::new();
    for (element, calculated) in &percentages {
        ui.horizontal(|ui| {
            ui.allocate_ui_with_layout(Vec2::new(30.0, 24.0), Layout::left_to_right(Align::Center), |ui| {
                ui.set_min_width(30.0);
                ui.label(egui::RichText::new(element).font(semibold(13.0)));
            });
            right(ui, 64.0, egui::RichText::new(format!("{calculated:.2}")));
            let text = app.analysis.found.entry(element.clone()).or_default();
            let field =
                egui::TextEdit::singleline(text).desired_width(58.0).align(egui::Align2::RIGHT_CENTER);
            let field = ui.add(field.hint_text("—"));
            field.widget_info(|| {
                egui::WidgetInfo::labeled(egui::Role::TextInput, true, format!("{element} encontrado, en %"))
            });
            let value = text.trim().trim_end_matches('%').trim().replace(',', ".").parse::<f64>().ok();
            if let Some(value) = value.filter(|v| (0.0..=100.0).contains(v)) {
                found.insert(element.clone(), value);
                let delta = value - calculated;
                let good = delta.abs() <= elemental::TOLERANCE + 1e-9;
                let color = if good { p.text } else { p.danger };
                right(ui, 56.0, egui::RichText::new(format!("{delta:+.2}")).color(color));
            }
        });
    }
    ui.add_space(4.0);
    ui.horizontal(|ui| {
        if ui.button("Copiar para un artículo").clicked() {
            app.copy_text(elemental::publication_line(formula, composition, &found));
            app.say("Análisis elemental copiado");
        }
        // La búsqueda de hidratos y solvatos, la tolerancia y las fórmulas
        // escritas a mano viven en su ventana: aquí sólo cabe la comprobación
        // rápida de lo que hay dibujado.
        if ui.button("Más…").clicked() {
            app.elemental.found = app.analysis.found.clone();
            app.open_elemental();
        }
    });
}

/// Los números de una fórmula como subíndices.
fn formula_markup(formula: &str) -> String {
    let mut markup = String::new();
    let mut previous = ' ';
    for c in formula.chars() {
        if c.is_ascii_digit() && (previous.is_ascii_alphanumeric() || previous == ')') {
            markup += &format!("_{{{c}}}");
        } else {
            markup.push(c);
        }
        previous = c;
    }
    markup
}

#[cfg(test)]
mod tests {
    #[test]
    fn r_groups_are_the_markush_labels() {
        for label in ["R", "R1", "R12"] {
            assert!(super::is_r_group(label), "{label}");
        }
        for label in ["", "Ru", "R1a", "Rn", "C"] {
            assert!(!super::is_r_group(label), "{label}");
        }
    }

    #[test]
    fn a_formula_is_written_with_its_numbers_underneath() {
        let job = super::formula_job("C6H12O6", egui::Color32::BLACK, 12.0);
        let sizes: Vec<f32> = job.sections.iter().map(|part| part.format.font_id.size).collect();
        let text: String = job.text.clone();
        assert_eq!(text, "C6H12O6");
        // Letras a tamaño normal y números más pequeños, abajo; el «12» va junto.
        let small: Vec<bool> = sizes.iter().map(|size| *size < 12.0).collect();
        assert_eq!(small, vec![false, true, false, true, false, true], "{sizes:?}");
        assert!(job.sections.iter().all(|part| part.format.valign == egui::Align::BOTTOM));
    }

    #[test]
    fn every_number_says_what_it_is_measured_in() {
        // Una magnitud sin unidad no se puede leer: la masa molar está en
        // g/mol y la monoisotópica en dalton, que no es lo mismo. Lo que no
        // lleva unidad tiene que estar declarado adimensional a propósito.
        use super::rows;
        for name in rows::ALL {
            let declared = rows::WITHOUT_UNIT.contains(&name);
            let has_unit = name.contains('(') && name.ends_with(')');
            assert!(declared != has_unit, "{name}: o lleva unidad o se declara adimensional");
        }
        for name in rows::WITHOUT_UNIT {
            assert!(rows::ALL.contains(&name), "{name} no es ninguna fila del panel");
        }
        let mut seen = rows::ALL.to_vec();
        seen.sort_unstable();
        seen.dedup();
        assert_eq!(seen.len(), rows::ALL.len(), "hay dos filas con el mismo nombre");
    }

    #[test]
    fn the_two_masses_are_not_the_same_thing() {
        // Lo que se copia lleva la unidad escrita, y el patrón isotópico dice
        // si son masas o cocientes m/z.
        let neutral = serde_json::json!({
            "formula": "C6H12O6", "charge": 0, "pieces": 1, "isotopes": [],
            "composition": {"C": 6, "H": 12, "O": 6},
            "peaks": [{"mz": 180.0634, "mass": 180.0634, "percent": 100.0}],
        });
        let text = super::summary_text(&neutral, &super::Composition::default(), None, None);
        assert!(text.contains("Masa molar: 180.16 g/mol"), "{text}");
        assert!(text.contains("Masa monoisotópica: 180.0634 Da"), "{text}");
        assert!(text.contains("Patrón isotópico (Da)"), "{text}");
        let ion = serde_json::json!({
            "formula": "C6H13O6+", "charge": 1, "pieces": 1, "isotopes": [],
            "composition": {"C": 6, "H": 13, "O": 6},
            "peaks": [{"mz": 181.0707, "mass": 181.0707, "percent": 100.0}],
        });
        let text = super::summary_text(&ion, &super::Composition::default(), None, None);
        assert!(text.contains("Masa monoisotópica: 181.0707 Da"), "{text}");
        let told = "Patrón isotópico (m/z) de C6H13O6+, ion dibujado, sin aducto, z = +1: 181.0707 (100.0 %)";
        assert!(text.contains(told), "{text}");
    }

    #[test]
    fn what_is_copied_carries_the_name_too() {
        // El nombre va debajo de la fórmula: la primera línea sigue siendo la
        // fórmula, que es la que se escribe con formato en la hoja.
        let value = serde_json::json!({
            "formula": "C24H12", "charge": 0, "pieces": 1, "isotopes": [],
            "composition": {"C": 24, "H": 12}, "peaks": [],
        });
        use chemuson_chemistry::naming::{Name, Preference, Report, Status};
        let name = |omits| Name { text: "coronene".to_owned(), omits, locants: Default::default() };
        let whole = Report {
            status: Status::Complete,
            name: Some(name(vec![])),
            partial: None,
            why: None,
            preference: Preference::ByRules,
            coverage: None,
            principal: vec![],
            parts: None,
            reading: None,
        };
        let text = super::summary_text(&value, &super::Composition::default(), Some(&whole), None);
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "Fórmula: C24H12");
        assert_eq!(lines[1], "Nombre: coronene");
        // Uno que se deja algo no sale del panel, ni con su aviso.
        let partial = Some(name(vec!["la carga"]));
        let short = Report { status: Status::Partial, name: None, partial, ..whole };
        let text = super::summary_text(&value, &super::Composition::default(), Some(&short), None);
        assert!(!text.contains("coronene"), "{text}");
        assert!(text.contains(chemuson_chemistry::naming::NO_NAME), "{text}");
    }
}
