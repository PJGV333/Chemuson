//! Análisis elemental completo: de dónde sale la fórmula, qué pesa, qué se
//! encontró en el laboratorio y qué hidrato o solvato podría explicarlo.
//!
//! El panel lateral da la versión corta; esto es la ventana donde se trabaja
//! con un análisis de verdad, incluso sin nada dibujado.

use std::collections::BTreeMap;

use chemuson_chemistry::elemental::{self, Composition, Found, Solvate, Species};
use chemuson_chemistry::{formats, Cancel};
use egui::{Align, DragValue, Layout, Ui, Vec2};

use crate::app::App;
use crate::theme::semibold;
use crate::widgets::{row, section, segmented};

/// De dónde se toma la fórmula.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Source {
    #[default]
    Sheet,
    Selection,
    Typed,
}

/// Por qué columna se ordenan los candidatos.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Order {
    #[default]
    Fit,
    Weight,
    Formula,
}

pub struct Elemental {
    pub source: Source,
    /// Lo dibujado, con su carga y sus isótopos, que se pide al motor químico.
    pub drawn: Option<Result<Species, String>>,
    pub asking: Option<Cancel>,
    /// La fórmula escrita a mano, que puede llevar solvatos y agrupaciones.
    pub typed: String,
    pub found: BTreeMap<String, String>,
    pub tolerance: f64,
    /// Biblioteca de disolventes: nombre, fórmula y si está elegido.
    pub solvents: Vec<(String, String, bool)>,
    pub adding: String,
    pub equivalents: f64,
    pub step: f64,
    pub components: usize,
    pub candidates: Vec<Solvate>,
    /// La composición **sin solvatar**, que se enseña siempre: es la que
    /// está dibujada, y quien analiza tiene que poder compararla con lo que
    /// midió aunque el ajuste la deje fuera de los primeros puestos.
    pub base: Option<Solvate>,
    pub searching: Option<Cancel>,
    /// Qué búsqueda es la que vale. Una que termine después de cancelarla,
    /// de cambiar los ajustes o de cerrar la ventana trae otra revisión y su
    /// resultado se tira: si no, lo viejo pisaría lo nuevo.
    pub revision: u64,
    pub order: Order,
    pub note: Option<String>,
}

impl Default for Elemental {
    fn default() -> Self {
        Elemental {
            source: Source::default(),
            drawn: None,
            asking: None,
            typed: String::new(),
            found: BTreeMap::new(),
            tolerance: elemental::TOLERANCE,
            solvents: elemental::SOLVENTS
                .iter()
                .map(|(name, formula)| ((*name).to_owned(), (*formula).to_owned(), false))
                .collect(),
            adding: String::new(),
            equivalents: 2.0,
            step: 0.25,
            components: 1,
            candidates: Vec::new(),
            base: None,
            searching: None,
            revision: next_revision(),
            order: Order::default(),
            note: None,
        }
    }
}

/// Un número distinto cada vez, para toda la aplicación: así una ventana
/// cerrada y vuelta a abrir no recoge el resultado de la anterior.
fn next_revision() -> u64 {
    use std::sync::atomic::{AtomicU64, Ordering};
    static NEXT: AtomicU64 = AtomicU64::new(1);
    NEXT.fetch_add(1, Ordering::Relaxed)
}

impl Elemental {
    /// Los candidatos de antes dejan de valer, la base entre ellos.
    fn forget(&mut self) {
        self.candidates.clear();
        self.base = None;
    }

    /// Lo que se está enseñando deja de valer: lo que venga de antes se tira.
    fn moved_on(&mut self) {
        self.forget();
        self.note = None;
        self.revision = next_revision();
        if let Some(job) = self.searching.take() {
            job.cancel();
        }
    }

    /// Las dos puertas que usan las pruebas para simular lo que sólo pasa
    /// con el reloj en la mano: un resultado que llega tarde.
    pub fn moved_on_for_tests(&mut self) {
        self.moved_on();
    }

    /// Recibe el resultado de la búsqueda `revision`, como haría el trabajo
    /// de verdad: si no es la que está en vigor, no entra.
    pub fn accept_for_tests(&mut self, revision: u64, formulas: Vec<String>) {
        if self.revision != revision {
            return;
        }
        self.candidates = formulas
            .into_iter()
            .map(|formula| Solvate {
                formula,
                weight: 0.0,
                deltas: Vec::new(),
                deviation: 0.0,
                passes: true,
                components: 0,
                decidable: true,
                twin: None,
            })
            .collect();
    }

    /// La fórmula con la que se trabaja ahora mismo.
    fn formula(&self) -> Result<String, String> {
        match self.source {
            Source::Typed => {
                let text = self.typed.trim();
                if text.is_empty() {
                    Err("Escribe una fórmula; se admiten solvatos y paréntesis: CuSO4·5H2O.".into())
                } else {
                    Ok(text.to_owned())
                }
            }
            _ => match &self.drawn {
                Some(Ok(species)) => Ok(species.formula()),
                Some(Err(error)) => Err(error.clone()),
                None => Err("Calculando…".into()),
            },
        }
    }

    /// La composición de `formula`. Lo dibujado no se vuelve a leer de su fórmula, que no dice
    /// los isótopos y que en un ion lleva la carga.
    fn composition(&self) -> Result<Composition, String> {
        match (&self.source, &self.drawn) {
            (Source::Sheet | Source::Selection, Some(Ok(species))) => Ok(species.composition.clone()),
            _ => elemental::parse(&self.formula()?),
        }
    }

    fn chosen(&self) -> Vec<&str> {
        self.solvents.iter().filter(|(_, _, on)| *on).map(|(_, formula, _)| &**formula).collect()
    }
}

/// Lee un porcentaje escrito a mano. Un campo vacío no es un cero: es que no
/// se midió ese elemento, y entonces no hay nada que comparar.
fn percent(text: &str) -> Option<f64> {
    let text = text.trim().trim_end_matches('%').trim().replace(',', ".");
    if text.is_empty() {
        return None;
    }
    text.parse::<f64>().ok().filter(|value| (0.0..=100.0).contains(value))
}

impl App {
    pub fn open_elemental(&mut self) {
        let mut state = Elemental::default();
        if self.tab().is_some_and(|tab| !tab.editor.selection.is_empty()) {
            state.source = Source::Selection;
        }
        state.ask(self);
        self.elemental = state;
        self.dialog = Some(crate::dialogs::Dialog::Elemental);
    }

    /// Lanza la búsqueda de solvatos. Quien llama guarda el `Cancel`; el
    /// resultado se escribe en el estado de la ventana cuando llega.
    /// `mine` es la revisión de la ventana que pide la búsqueda. El estado
    /// de la ventana se saca de la aplicación mientras se dibuja, así que la
    /// revisión la pone quien llama, no esta función.
    fn search_solvates(
        &mut self,
        base: Composition,
        found: Found,
        how: elemental::Search,
        mine: u64,
    ) -> Cancel {
        self.work(
            "Buscando solvatos",
            move |_, cancel| elemental::hunt(&base, &found, &how, cancel),
            move |app, mut out| {
                // Lo que llega tarde, cuando ya se canceló, se cambiaron los
                // ajustes o se cerró la ventana, no pisa lo que haya ahora.
                if app.elemental.revision != mine {
                    return;
                }
                app.elemental.searching = None;
                app.elemental.note = out.warning();
                out.candidates.truncate(LIST);
                app.elemental.candidates = out.candidates;
                app.elemental.base = out.base;
            },
        )
    }
}

/// Cuántos candidatos se guardan de una búsqueda.
const LIST: usize = 40;

/// Un número con sus puntos de millar, como se escribe en español.
fn thousands(value: u128) -> String {
    let digits = value.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push('.');
        }
        out.push(c);
    }
    out
}

impl Elemental {
    /// Pregunta al motor químico la fórmula de lo dibujado o de la selección.
    fn ask(&mut self, app: &mut App) {
        if let Some(job) = self.asking.take() {
            job.cancel();
        }
        self.drawn = None;
        let selection = self.source == Source::Selection;
        let Some(tab) = app.tab() else {
            self.drawn = Some(Err("No hay ningún documento abierto.".into()));
            return;
        };
        let document = &tab.editor.document;
        let (graph, relations) = if selection {
            crate::chemistry::chosen_related(document, &tab.editor.selection)
        } else {
            (document.graph().clone(), document.relations().to_vec())
        };
        if graph.is_empty() {
            let problem = if selection {
                "No hay nada seleccionado."
            } else {
                "La hoja está vacía: escribe una fórmula a mano."
            };
            self.drawn = Some(Err(problem.into()));
            return;
        }
        // De una mezcla declarada no hay una composición: no se sabe cuánto hay de cada cosa.
        let parts = chemuson_document::relation::groups(&graph, &relations).0;
        if parts.len() > 1 && parts.iter().any(|one| one.kind.is_some()) {
            let problem = format!("Son {} partes separadas: selecciona una.", parts.len());
            self.drawn = Some(Err(problem));
            return;
        }
        self.asking = Some(app.work(
            "Calculando",
            move |service, cancel| formats::summary(service, &graph, cancel),
            move |app, result| {
                app.elemental.asking = None;
                app.elemental.drawn = Some(result.and_then(|value| {
                    Species::of_summary(&value).ok_or_else(|| {
                        "No se puede calcular mientras el dibujo tenga partes sin definir.".to_owned()
                    })
                }));
            },
        ));
    }
}

/// Un texto que también se lee en voz alta: los valores de esta ventana son
/// resultados, no adornos, y tienen que llegar a un lector de pantalla.
fn says(ui: &mut Ui, text: impl Into<String>, color: egui::Color32, size: f32) {
    let text = text.into();
    let width = ui.available_width();
    let mut job = egui::text::LayoutJob::simple(text.clone(), egui::FontId::proportional(size), color, width);
    job.wrap.max_width = width;
    let galley = ui.painter().layout_job(job);
    // Se reserva el sitio con `Sense::click` para que el texto entre en el
    // árbol de accesibilidad: un texto suelto de egui no llega a él, y lo que
    // esta ventana enseña son resultados, no adornos.
    let (rect, response) = ui.allocate_exact_size(galley.size(), egui::Sense::click());
    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, &text));
    ui.painter().galley(rect.min, galley, color);
}

/// Un valor con su nombre, que se lee y se copia al pulsarlo.
fn value(ui: &mut Ui, p: &crate::theme::Palette, name: &str, shown: &str, strong: bool) {
    let (name, shown) = (name.to_owned(), shown.to_owned());
    row(ui, p, &name, |ui| {
        // La fórmula se escribe con sus números debajo, como en un artículo.
        let galley = if strong {
            ui.painter().layout_job(crate::analysis::formula_job(&shown, p.text, 13.5))
        } else {
            let font = egui::FontId::proportional(12.5);
            ui.painter().layout_no_wrap(shown.clone(), font, p.text)
        };
        let (rect, response) = ui.allocate_exact_size(galley.size(), egui::Sense::click());
        response
            .widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, format!("{name}: {shown}")));
        ui.painter().galley(rect.min, galley, p.text);
    });
}

/// La ventana entera. Devuelve si sigue abierta.
pub fn dialog(app: &mut App, ui: &mut Ui, state: &mut Elemental) -> bool {
    let p = app.palette;
    crate::dialogs::heading(ui, &p, "Análisis elemental");
    let formula = state.formula();
    // Todo lo alto que dé la ventana: en una pantalla grande se ve entero y
    // no hay que ir buscando los solvatos a ciegas.
    let tall = (ui.ctx().content_rect().height() - 210.0).clamp(300.0, 1400.0);
    egui::ScrollArea::vertical().max_height(tall).show(ui, |ui| {
        where_from(app, ui, state);
        let composition = match state.composition() {
            Ok(composition) => composition,
            Err(problem) => {
                ui.add_space(8.0);
                says(ui, problem, p.danger, 12.5);
                return;
            }
        };
        makeup(app, ui, &composition);
        masses(app, ui, &composition);
        let found = measured(app, ui, state, &composition);
        hydrates(app, ui, state, &composition, &found);
        ui.add_space(8.0);
        if ui.button("Copiar para un artículo").clicked() {
            let text =
                elemental::publication_line(formula.as_deref().unwrap_or_default(), &composition, &found);
            app.copy_text(text);
            app.say("Análisis elemental copiado");
        }
    });
    let mut open = true;
    crate::dialogs::buttons(ui, |ui| {
        if crate::widgets::primary(ui, &p, "Cerrar").clicked() {
            open = false;
        }
    });
    open
}

fn where_from(app: &mut App, ui: &mut Ui, state: &mut Elemental) {
    let p = app.palette;
    section(ui, &p, "DE DÓNDE SALE LA FÓRMULA");
    let options = [
        (Source::Sheet, "Lo dibujado", "La fórmula de todo lo que hay en la hoja"),
        (Source::Selection, "La selección", "Sólo lo que esté seleccionado"),
        (Source::Typed, "Escrita", "Una fórmula escrita a mano o pegada"),
    ];
    if let Some(chosen) = segmented(ui, &p, &options, Some(state.source)) {
        state.source = chosen;
        state.forget();
        if chosen != Source::Typed {
            state.ask(app);
        }
    }
    if state.source != Source::Typed {
        return;
    }
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        let field = egui::TextEdit::singleline(&mut state.typed)
            .desired_width(ui.available_width() - 130.0)
            .hint_text("C20H18N4O2·0.5H2O");
        if ui.add(field).changed() {
            state.forget();
        }
        if ui.button("Traer lo copiado").clicked() {
            match app.clip_text() {
                Some(text) => {
                    state.typed = text.trim().to_owned();
                    state.forget();
                }
                None => app.say("No hay texto copiado en esta ventana"),
            }
        }
    });
    says(ui, "Se admiten solvatos (CuSO4·5H2O), fracciones (+0.25 CH3OH) y corchetes.", p.soft, 11.5);
}

fn makeup(app: &mut App, ui: &mut Ui, composition: &Composition) {
    let p = app.palette;
    section(ui, &p, "COMPOSICIÓN");
    value(ui, &p, "Fórmula", &composition.formula(), true);
    let parts: Vec<(String, String)> = composition
        .iter()
        .map(|(element, amount)| {
            // Cuántos átomos hay, también cuando es uno solo o una fracción
            // de solvato: aquí es un dato, no una fórmula que escribir.
            let many = if (amount - amount.round()).abs() < 1e-9 {
                format!("{}", amount.round() as i64)
            } else {
                format!("{amount:.2}")
            };
            let text = format!("{many}  ·  {:.2} %", composition.percent(element));
            (element.to_owned(), text)
        })
        .collect();
    for (element, text) in &parts {
        value(ui, &p, element, text, false);
    }
}

fn masses(app: &mut App, ui: &mut Ui, composition: &Composition) {
    let p = app.palette;
    section(ui, &p, "MASAS");
    value(ui, &p, "Masa molar", &format!("{:.2} g/mol", composition.weight()), false);
    let (exact, missing) = composition.monoisotopic_weight();
    // Un hemihidrato no es una molécula: es la composición media de un
    // sólido. Se pesa, así que tiene masa molar, pero ningún espectro ve
    // medio oxígeno, así que masa monoisotópica no tiene.
    let discrete = composition.is_discrete();
    let shown = if missing.is_empty() && discrete { format!("{exact:.4} Da") } else { "—".to_owned() };
    value(ui, &p, "Masa monoisotópica", &shown, false);
    if !missing.is_empty() {
        let text = format!("No tengo la masa del isótopo más abundante de {}.", missing.join(", "));
        says(ui, text, p.soft, 11.5);
    } else if !discrete {
        says(
            ui,
            "La fórmula tiene cantidades fraccionarias: describe la composición media de un \
             sólido, no una especie molecular. Un espectro de masas vería moléculas enteras, \
             así que aquí no hay masa monoisotópica que dar.",
            p.soft,
            11.5,
        );
    }
    says(
        ui,
        "La masa molar es la del análisis elemental; la monoisotópica, la del espectro de masas.",
        p.soft,
        11.5,
    );
}

/// Lo encontrado en el laboratorio, con su diferencia y la tolerancia.
fn measured(app: &mut App, ui: &mut Ui, state: &mut Elemental, composition: &Composition) -> Found {
    let p = app.palette;
    section(ui, &p, "LO ENCONTRADO");
    row(ui, &p, "Tolerancia (±, puntos)", |ui| {
        if ui
            .add(DragValue::new(&mut state.tolerance).range(0.05..=2.0).speed(0.01).max_decimals(2))
            .changed()
        {
            state.forget();
        }
    });
    // Cada número de esta tabla se lee: el calculado, el encontrado y la
    // diferencia. Sin eso no hay quien compruebe un análisis con el teclado.
    let right = |ui: &mut Ui, width: f32, text: &str, color: egui::Color32, size: f32| {
        ui.allocate_ui_with_layout(Vec2::new(width, 22.0), Layout::right_to_left(Align::Center), |ui| {
            ui.set_min_width(width);
            let galley =
                ui.painter().layout_no_wrap(text.to_owned(), egui::FontId::proportional(size), color);
            let (rect, response) = ui.allocate_exact_size(galley.size(), egui::Sense::click());
            let said = text.to_owned();
            response.widget_info(move || egui::WidgetInfo::labeled(egui::Role::Button, true, &said));
            ui.painter().galley(rect.min, galley, color);
        });
    };
    ui.horizontal(|ui| {
        ui.add_space(34.0);
        for (width, name) in [(70.0, "Calculado"), (80.0, "Encontrado"), (60.0, "Delta")] {
            right(ui, width, name, p.faint, 11.5);
        }
    });
    let mut found = Found::new();
    let mut worst: Option<(String, f64)> = None;
    for (element, calculated) in composition.percentages() {
        ui.horizontal(|ui| {
            ui.allocate_ui_with_layout(Vec2::new(34.0, 24.0), Layout::left_to_right(Align::Center), |ui| {
                ui.set_min_width(34.0);
                ui.label(egui::RichText::new(&element).font(semibold(13.0)));
            });
            right(ui, 70.0, &format!("{calculated:.2}"), p.text, 12.5);
            let text = state.found.entry(element.clone()).or_default();
            let field =
                egui::TextEdit::singleline(text).desired_width(64.0).align(egui::Align2::RIGHT_CENTER);
            let field = ui.add(field.hint_text("—"));
            field.widget_info(|| {
                egui::WidgetInfo::labeled(egui::Role::TextInput, true, format!("{element} encontrado, en %"))
            });
            if field.changed() {
                // Los campos se tocan por partes, así que aquí se vacían los
                // dos a mano: `forget` pediría prestado el estado entero.
                state.candidates.clear();
                state.base = None;
            }
            let Some(value) = percent(text) else { return };
            found.insert(element.clone(), value);
            // La diferencia se juzga con los números enteros, no con los dos
            // decimales que se enseñan: un 0,404 no es un 0,40.
            let delta = value - calculated;
            let good = delta.abs() <= state.tolerance;
            if !good && worst.as_ref().is_none_or(|(_, d)| delta.abs() > *d) {
                worst = Some((element.clone(), delta.abs()));
            }
            let color = if good { p.text } else { p.danger };
            right(ui, 60.0, &format!("{delta:+.2}"), color, 12.5);
        });
    }
    if found.is_empty() {
        says(ui, "Escribe los porcentajes que diga el informe; los que falten se saltan.", p.soft, 11.5);
        return found;
    }
    let verdict = match &worst {
        None => format!("Todo dentro de ±{:.2} puntos.", state.tolerance),
        Some((element, delta)) => {
            format!("{element} se sale por {:.2} puntos.", delta - state.tolerance)
        }
    };
    let color = if worst.is_none() { p.text } else { p.danger };
    says(ui, verdict, color, 12.0);
    found
}

fn hydrates(app: &mut App, ui: &mut Ui, state: &mut Elemental, composition: &Composition, found: &Found) {
    let p = app.palette;
    section(ui, &p, "HIDRATOS Y SOLVATOS");
    // La biblioteca se puede preparar sin haber medido nada: elegir los
    // disolventes del montaje o añadir el que falte es trabajo de antes del
    // análisis. Lo que necesita porcentajes es la búsqueda, no la lista.
    let mut touched = false;
    ui.horizontal_wrapped(|ui| {
        for (name, _, on) in &mut state.solvents {
            touched |= ui.checkbox(on, &*name).changed();
        }
    });
    if touched {
        state.moved_on();
    }
    ui.horizontal(|ui| {
        let field = egui::TextEdit::singleline(&mut state.adding)
            .desired_width(150.0)
            .hint_text("Otro disolvente: C3H8O");
        ui.add(field);
        if ui.button("Añadir").clicked() {
            let formula = state.adding.trim().to_owned();
            match elemental::parse(&formula) {
                Ok(_) if state.solvents.iter().any(|(_, f, _)| *f == formula) => {
                    app.say("Ese disolvente ya está en la lista");
                }
                Ok(_) => {
                    state.solvents.push((formula.clone(), formula, true));
                    state.adding.clear();
                    state.moved_on();
                }
                Err(problem) => app.fail(problem),
            }
        }
    });
    row(ui, &p, "Equivalentes hasta", |ui| {
        if ui.add(DragValue::new(&mut state.equivalents).range(0.25..=12.0).speed(0.25)).changed() {
            state.moved_on();
        }
    });
    row(ui, &p, "De cuánto en cuánto", |ui| {
        if ui.add(DragValue::new(&mut state.step).range(0.05..=1.0).speed(0.05).max_decimals(2)).changed() {
            state.moved_on();
        }
    });
    row(ui, &p, "Disolventes juntos", |ui| {
        if ui.add(DragValue::new(&mut state.components).range(1..=3)).changed() {
            state.moved_on();
        }
    });
    let how = elemental::Search {
        solvents: state.chosen().into_iter().map(str::to_owned).collect(),
        equivalents: state.equivalents,
        step: state.step,
        components: state.components,
        tolerance: state.tolerance,
    };
    // Cuántas combinaciones saldrían, dicho antes de pedirlas: así se ve
    // venir una búsqueda que no cabe en lugar de encontrarse con el equipo
    // pensando.
    let combinations = elemental::combinations(&how, how.solvents.len());
    let too_many = combinations > elemental::LIMIT_COMBINATIONS;
    ui.horizontal(|ui| {
        let busy = state.searching.is_some();
        if busy {
            if ui.button("Cancelar").clicked() {
                // Cancelar cambia de revisión: lo que llegue de la búsqueda
                // parada ya no es lo que se está enseñando.
                state.moved_on();
            }
            says(ui, "Buscando…", p.soft, 12.0);
        } else {
            let ready = !how.solvents.is_empty() && !found.is_empty() && !too_many;
            if ui.add_enabled(ready, egui::Button::new("Buscar candidatos")).clicked() {
                state.moved_on();
                let mine = state.revision;
                let job = app.search_solvates(composition.clone(), found.clone(), how.clone(), mine);
                state.searching = Some(job);
            }
        }
        if how.solvents.is_empty() {
            says(ui, "Elige los disolventes usados.", p.soft, 12.0);
        } else if found.is_empty() {
            says(ui, "Escribe algún porcentaje encontrado para buscar.", p.soft, 12.0);
        } else if !too_many {
            says(ui, format!("{} combinaciones", thousands(combinations)), p.faint, 11.5);
        }
    });
    if too_many && !how.solvents.is_empty() {
        says(
            ui,
            format!(
                "Serían {} combinaciones: demasiadas. Sube el paso, baja los equivalentes o \
                 quita disolventes.",
                thousands(combinations)
            ),
            p.danger,
            11.5,
        );
    }
    if state.candidates.is_empty() {
        return;
    }
    // La composición sin solvatar, siempre y antes de la lista, aunque el
    // ajuste la haya dejado fuera de los primeros puestos: es la que está
    // dibujada, y es con la que se compara lo medido.
    if let Some(base) = state.base.clone() {
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            says(ui, "Sin solvatar", p.faint, 11.5);
            says(ui, &base.formula, p.text, 12.5);
            says(ui, format!("{:.2} g/mol", base.weight), p.soft, 11.5);
            let fit = if base.decidable {
                format!("desviación {:.2}", base.deviation)
            } else {
                "sin grados de libertad".to_owned()
            };
            says(ui, fit, p.soft, 11.5);
        });
        let deltas: Vec<String> = base.deltas.iter().map(|(e, d)| format!("{e} {d:+.2}")).collect();
        ui.horizontal(|ui| {
            ui.add_space(20.0);
            says(ui, deltas.join("   "), p.soft, 11.5);
        });
    }
    ui.add_space(4.0);
    ui.horizontal(|ui| {
        ui.label(egui::RichText::new("Ordenar por").size(11.5).color(p.faint));
        for (order, name) in [(Order::Fit, "ajuste"), (Order::Weight, "masa"), (Order::Formula, "fórmula")] {
            if ui.selectable_label(state.order == order, name).clicked() {
                state.order = order;
            }
        }
    });
    // La base ya está arriba: en la lista de solvatos no se repite.
    let mut list: Vec<Solvate> = state.candidates.iter().filter(|one| one.components > 0).cloned().collect();
    match state.order {
        Order::Fit => {}
        Order::Weight => list.sort_by(|a, b| a.weight.total_cmp(&b.weight)),
        Order::Formula => list.sort_by(|a, b| a.formula.cmp(&b.formula)),
    }
    for candidate in list.iter().take(12) {
        ui.horizontal(|ui| {
            let mark = if !candidate.decidable {
                ("?", p.soft)
            } else if candidate.passes {
                ("✔", p.text)
            } else {
                ("✖", p.danger)
            };
            ui.label(egui::RichText::new(mark.0).color(mark.1));
            says(ui, &candidate.formula, p.text, 12.5);
            says(ui, format!("{:.2} g/mol", candidate.weight), p.soft, 11.5);
            let fit = if candidate.decidable {
                format!("desviación {:.2}", candidate.deviation)
            } else {
                "sin grados de libertad".to_owned()
            };
            says(ui, fit, p.soft, 11.5);
        });
        let deltas: Vec<String> = candidate.deltas.iter().map(|(e, d)| format!("{e} {d:+.2}")).collect();
        ui.horizontal(|ui| {
            ui.add_space(20.0);
            says(ui, deltas.join("   "), p.soft, 11.5);
        });
        if let Some(twin) = &candidate.twin {
            ui.horizontal(|ui| {
                ui.add_space(20.0);
                says(ui, format!("Da los mismos porcentajes que {twin}."), p.soft, 11.5);
            });
        }
    }
    if let Some(note) = state.note.clone() {
        says(ui, note, p.soft, 11.5);
    }
    ui.add_space(4.0);
    says(
        ui,
        "Son candidatos, no una asignación: un análisis elemental no identifica un solvato. \
         Compruébalo por RMN, TGA o difracción.",
        p.soft,
        11.5,
    );
}
