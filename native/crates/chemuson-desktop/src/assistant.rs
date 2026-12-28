//! Dos maneras de llegar a una estructura sin dibujarla: buscar su nombre y,
//! si el usuario configura un modelo, pedírsela a él. En ambos casos lo que
//! llega se lee con la química de siempre y se enseña antes de insertarlo.

use std::time::Duration;

use chemuson_assistant::model::{self, Setup, PROVIDERS};
use chemuson_assistant::names::{self, Found, Source, PUBCHEM};
use chemuson_document::{Document, MolGraph};
use egui::{ComboBox, DragValue, Key, Ui};

use crate::app::App;
use crate::dialogs::{buttons, heading, Dialog};
use crate::widgets::{primary, row, secondary, section};

/// Lo que se está resolviendo y lo que ya se sabe de ello.
#[derive(Default)]
pub struct Search {
    pub text: String,
    /// Buscar también en PubChem, no sólo en la lista interna.
    pub online: bool,
    pub asking: bool,
    pub error: Option<String>,
    pub found: Option<Ready>,
}

/// Una estructura resuelta, ya dibujable.
pub struct Ready {
    pub graph: MolGraph,
    pub smiles: String,
    /// De dónde viene, en palabras.
    pub origin: String,
    /// Qué se comprobó de ella.
    pub checked: String,
    pub key: String,
}

#[derive(Default)]
pub struct Assistant {
    pub what: String,
    /// La clave vive sólo mientras el diálogo está abierto.
    pub key: String,
    pub setup: Setup,
    pub asking: bool,
    pub error: Option<String>,
    pub found: Option<Ready>,
    /// Lo que dijo la comprobación con PubChem, si se pidió.
    pub verdict: Option<Verdict>,
    /// SMILES de la selección, cuando lo que se pide es transformarla.
    pub source: Option<String>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    Same,
    Different,
    Unchecked,
}

impl App {
    pub fn ask_name(&mut self) {
        let online = self.prefs.online_names;
        self.dialog = Some(Dialog::Name(Box::new(Search { online, ..Search::default() })));
    }

    pub fn ask_assistant(&mut self) {
        let setup = self.prefs.assistant.clone();
        self.dialog = Some(Dialog::Assistant(Box::new(Assistant { setup, ..Assistant::default() })));
    }

    /// Pide al modelo que transforme lo que hay seleccionado.
    pub fn ask_transform(&mut self) {
        let Some(tab) = self.tab() else { return };
        if tab.editor.selection.atoms.is_empty() {
            return self.fail("Selecciona antes la parte que quieras transformar.".to_owned());
        }
        let graph = crate::chemistry::chosen(&tab.editor.document, &tab.editor.selection);
        let setup = self.prefs.assistant.clone();
        self.work(
            "Leyendo la selección",
            move |service, _| {
                chemuson_chemistry::formats::to_smiles(service, &graph)
                    .map_err(|_| "La selección no se pudo leer como molécula.".to_owned())
            },
            move |app, result: Result<String, String>| match result {
                Ok(smiles) => {
                    app.dialog = Some(Dialog::Assistant(Box::new(Assistant {
                        setup,
                        source: Some(smiles),
                        ..Assistant::default()
                    })));
                }
                Err(error) => app.fail(error),
            },
        );
    }

    /// Busca el nombre y dibuja lo que encuentre.
    fn start_name(&mut self, search: &mut Search) {
        let (name, online) = (search.text.trim().to_owned(), search.online);
        if name.is_empty() {
            return;
        }
        search.asking = true;
        search.error = None;
        search.found = None;
        self.prefs.online_names = online;
        let folder = self.folders.config.clone();
        self.work(
            "Buscando el nombre",
            move |service, _| {
                let mut cache = names::Cache::at(&folder);
                let found = names::find(&name, online, &mut cache, PUBCHEM, Duration::from_secs(10))?;
                let graph = chemuson_chemistry::formats::from_smiles(service, &found.smiles)
                    .map_err(|_| "La estructura encontrada no se pudo dibujar.".to_owned())?;
                Ok::<_, String>((found, graph))
            },
            |app, result| {
                let Some(Dialog::Name(search)) = &mut app.dialog else { return };
                search.asking = false;
                match result {
                    Ok((found, graph)) => search.found = Some(from_name(&found, graph)),
                    Err(error) => search.error = Some(error),
                }
            },
        );
    }

    /// Pide la estructura al modelo configurado.
    fn start_assistant(&mut self, ask: &mut Assistant) {
        // Si no se escribió ninguna clave, se mira el entorno: así se puede
        // trabajar con una credencial temporal sin teclearla.
        let key = match ask.key.trim().is_empty() {
            true => model::key_from_environment().unwrap_or_default(),
            false => ask.key.clone(),
        };
        let (what, setup) = (ask.what.trim().to_owned(), ask.setup.clone());
        if what.is_empty() {
            ask.error = Some(match &ask.source {
                Some(_) => "Escribe qué cambio quieres en la selección.".to_owned(),
                None => "Escribe qué molécula quieres.".to_owned(),
            });
            return;
        }
        // Al transformar, lo que viaja es el SMILES de la selección y el cambio
        // pedido; el modelo devuelve la molécula completa de reemplazo.
        let name = what.clone();
        let transform = ask.source.is_some();
        let what = match &ask.source {
            Some(smiles) => model::transformation(smiles, &what),
            None => what,
        };
        if let Err(error) = model::ready(&setup, &key) {
            ask.error = Some(error);
            return;
        }
        ask.asking = true;
        ask.error = None;
        ask.found = None;
        ask.verdict = None;
        self.prefs.assistant = setup.clone();
        self.store_prefs();
        let folder = self.folders.config.clone();
        self.work(
            "Preguntando al modelo",
            move |service, _| {
                let answer = model::ask(&setup, &key, &what)?;
                let graph = chemuson_chemistry::formats::from_smiles(service, &answer.smiles)
                    .map_err(|_| "El modelo propuso algo que no es una estructura válida.".to_owned())?;
                // La comprobación sólo sale a la red si el usuario la pidió, y
                // sólo con el nombre que él mismo escribió.
                let mut verdict = Verdict::Unchecked;
                let mut note = String::new();
                if setup.check && !transform {
                    let mut cache = names::Cache::at(&folder);
                    let timeout = Duration::from_secs(10);
                    if let Ok(found) = names::find(&name, true, &mut cache, PUBCHEM, timeout) {
                        let reference = chemuson_chemistry::formats::from_smiles(service, &found.smiles);
                        let key_of = |graph: &MolGraph| {
                            chemuson_chemistry::formats::to_inchi(service, graph).map(|pair| pair.1).ok()
                        };
                        if let Ok(reference) = reference {
                            let (a, b) = (key_of(&graph), key_of(&reference));
                            verdict = match (a, b) {
                                (Some(a), Some(b)) if !a.is_empty() && a == b => Verdict::Same,
                                (Some(_), Some(_)) => Verdict::Different,
                                _ => Verdict::Unchecked,
                            };
                            note = format!(" · comparada con {}: {}", found.source.name(), found.name);
                        }
                    }
                }
                Ok::<_, String>((answer, graph, verdict, note))
            },
            |app, result| {
                let Some(Dialog::Assistant(ask)) = &mut app.dialog else { return };
                ask.asking = false;
                match result {
                    Ok((answer, graph, verdict, note)) => {
                        let checked = match verdict {
                            Verdict::Same => format!("Coincide con la referencia{note}."),
                            Verdict::Different => {
                                format!("No coincide con la referencia{note}. Revísala antes de usarla.")
                            }
                            Verdict::Unchecked if ask.setup.check && ask.source.is_none() => {
                                "No se pudo comprobar con una referencia.".to_owned()
                            }
                            Verdict::Unchecked => "Sin comprobar con ninguna referencia.".to_owned(),
                        };
                        ask.verdict = Some(verdict);
                        ask.found = Some(Ready {
                            key: format!("ia-{}", answer.smiles),
                            graph,
                            smiles: answer.smiles,
                            origin: format!("Propuesta del modelo {}", answer.model),
                            checked,
                        });
                    }
                    Err(error) => ask.error = Some(error),
                }
            },
        );
    }

    /// Sustituye la selección por lo propuesto, en un solo paso de deshacer.
    fn replace_selection(&mut self, ready: &Ready) {
        let Some(old) = self.tab().map(|tab| tab.editor.selection.clone()) else { return };
        self.place(ready);
        self.change(move |document, _| {
            document.amend(|document| {
                for id in &old.bonds {
                    document.remove_bond(*id);
                }
                for id in &old.atoms {
                    document.remove_atom(*id);
                }
            });
        });
    }

    /// Inserta lo resuelto en la hoja, como una estructura más.
    fn place(&mut self, ready: &Ready) {
        let import = crate::chemistry::Import { graphs: vec![ready.graph.clone()], ..Default::default() };
        self.insert_import(&import);
    }
}

fn from_name(found: &Found, graph: MolGraph) -> Ready {
    let checked = match found.source {
        Source::Known => "Estructura que lleva el propio programa.".to_owned(),
        Source::Cache => "Guardada de una consulta anterior a PubChem.".to_owned(),
        Source::PubChem => "Tal como la da PubChem.".to_owned(),
    };
    Ready {
        key: format!("nombre-{}", found.smiles),
        graph,
        smiles: found.smiles.clone(),
        origin: format!("{} · {}", found.source.name(), found.name),
        checked,
    }
}

/// Dibujo de lo encontrado, con su procedencia y el SMILES.
fn preview(app: &App, ui: &mut Ui, ready: &Ready) {
    let p = app.palette;
    section(ui, &p, "ESTRUCTURA");
    let graph = ready.graph.clone();
    let build = move |document: &mut Document| {
        document.begin("Vista");
        for atom in graph.atoms() {
            document.add_atom(atom.clone());
        }
        for bond in graph.bonds() {
            document.add_bond(bond.clone());
        }
        document.commit();
    };
    let size = egui::vec2(ui.available_width(), 150.0);
    let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
    ui.painter().rect_filled(rect, 8.0, egui::Color32::WHITE);
    if let Some(texture) = app.thumbnail(ui.ctx(), &ready.key, size, build) {
        let whole = egui::Rect::from_min_max(egui::Pos2::ZERO, egui::pos2(1.0, 1.0));
        ui.painter().image(texture, rect, whole, egui::Color32::WHITE);
    }
    ui.add_space(6.0);
    ui.label(egui::RichText::new(&ready.origin).size(12.0).color(p.soft));
    ui.label(egui::RichText::new(&ready.checked).size(12.0).color(p.faint));
    ui.add_space(4.0);
    ui.label(egui::RichText::new(&ready.smiles).monospace().size(12.0).color(p.soft));
}

pub fn name_dialog(app: &mut App, ui: &mut Ui, search: &mut Search) -> bool {
    let p = app.palette;
    heading(ui, &p, "Nombre a estructura");
    ui.label(egui::RichText::new("Escribe el nombre de un compuesto, en español o en inglés.").color(p.soft));
    ui.add_space(6.0);
    let field =
        egui::TextEdit::singleline(&mut search.text).desired_width(f32::INFINITY).hint_text("ácido acético");
    let field = ui.add(field);
    if ui.memory(|m| m.focused().is_none()) {
        field.request_focus();
    }
    ui.add_space(4.0);
    ui.checkbox(&mut search.online, "Buscar en PubChem lo que no esté en la lista interna")
        .on_hover_text("Sale a internet y envía sólo el nombre que escribas.");
    if let Some(error) = &search.error {
        ui.add_space(6.0);
        ui.colored_label(p.danger, error);
    }
    if search.asking {
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            ui.spinner();
            ui.label("Buscando…");
        });
    }
    if let Some(ready) = &search.found {
        preview(app, ui, ready);
    }
    let enter = ui.input(|i| i.key_pressed(Key::Enter));
    buttons(ui, |ui| {
        if let Some(ready) = &search.found {
            if primary(ui, &p, "Insertar").clicked() || enter {
                app.place(ready);
                return false;
            }
            if secondary(ui, "Buscar otro").clicked() {
                search.found = None;
            }
        } else {
            let ready = !search.text.trim().is_empty() && !search.asking;
            let go = ui.add_enabled_ui(ready, |ui| primary(ui, &p, "Buscar").clicked()).inner;
            if ready && (go || enter) {
                app.start_name(search);
            }
        }
        !secondary(ui, "Cerrar").clicked()
    })
}

pub fn assistant_dialog(app: &mut App, ui: &mut Ui, ask: &mut Assistant) -> bool {
    let p = app.palette;
    let transform = ask.source.is_some();
    heading(ui, &p, if transform { "Transformar la selección" } else { "Asistente molecular" });
    let explanation = if transform {
        "Describe el cambio y se lo pedirá al modelo que tú configures. Viajan el SMILES de la \
         selección y tu descripción, y nada más."
    } else {
        "Describe la molécula y la pedirá al modelo que tú configures. \
         Nada se envía a ningún sitio que no indiques aquí."
    };
    ui.label(egui::RichText::new(explanation).color(p.soft));
    if let Some(smiles) = &ask.source {
        ui.add_space(4.0);
        ui.label(egui::RichText::new(smiles).monospace().size(12.0).color(p.faint));
    }
    ui.add_space(6.0);
    let hint = if transform { "quítale un metilo" } else { "la cafeína con un grupo metilo menos" };
    let field =
        egui::TextEdit::multiline(&mut ask.what).desired_rows(3).desired_width(f32::INFINITY).hint_text(hint);
    ui.add(field);
    section(ui, &p, "MODELO");
    let provider = ask.setup.provider.min(PROVIDERS.len() - 1);
    row(ui, &p, "Servidor", |ui| {
        ComboBox::from_id_salt("proveedor").selected_text(PROVIDERS[provider].0).show_ui(ui, |ui| {
            for (index, (name, url, _)) in PROVIDERS.iter().enumerate() {
                if ui.selectable_value(&mut ask.setup.provider, index, *name).clicked() && !url.is_empty() {
                    ask.setup.url = (*url).to_owned();
                }
            }
        });
    });
    row(ui, &p, "Dirección", |ui| {
        let field = egui::TextEdit::singleline(&mut ask.setup.url)
            .desired_width(f32::INFINITY)
            .hint_text("https://servidor/v1");
        ui.add(field);
    });
    row(ui, &p, "Modelo", |ui| {
        let field = egui::TextEdit::singleline(&mut ask.setup.model)
            .desired_width(f32::INFINITY)
            .hint_text("nombre del modelo");
        ui.add(field);
    });
    row(ui, &p, "Clave", |ui| {
        let field = egui::TextEdit::singleline(&mut ask.key)
            .password(true)
            .desired_width(f32::INFINITY)
            .hint_text(match (model::key_from_environment().is_some(), PROVIDERS[provider].2) {
                (true, _) => "la del entorno",
                (false, true) => "necesaria",
                (false, false) => "si hace falta",
            });
        let explanation = match model::key_from_environment().is_some() {
            true => format!("Si lo dejas vacío se usa la clave de {}.", model::KEY_VARIABLE),
            false => format!(
                "No se guarda: se olvida al cerrar esta ventana. También puede venir de {} o de un archivo nombrado en {}.",
                model::KEY_VARIABLE, model::KEY_FILE_VARIABLE
            ),
        };
        ui.add(field).on_hover_text(explanation);
    });
    row(ui, &p, "Espera", |ui| {
        ui.add(DragValue::new(&mut ask.setup.seconds).range(10..=600).suffix(" s"));
    });
    // Al transformar no hay nombre que buscar: la comparación no se ofrece.
    if !transform {
        ui.checkbox(&mut ask.setup.check, "Comprobar la propuesta con PubChem")
            .on_hover_text("Busca el mismo nombre en PubChem y compara las dos estructuras.");
    }
    if let Some(error) = &ask.error {
        ui.add_space(6.0);
        ui.colored_label(p.danger, error);
    }
    if ask.asking {
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            ui.spinner();
            ui.label("Preguntando…");
        });
    }
    if let Some(ready) = &ask.found {
        preview(app, ui, ready);
        let color = if ask.verdict == Some(Verdict::Different) { p.danger } else { p.faint };
        ui.colored_label(
            color,
            egui::RichText::new("Un modelo de lenguaje puede equivocarse: revisa la estructura.").size(12.0),
        );
    }
    buttons(ui, |ui| {
        if let Some(ready) = &ask.found {
            let name = match (transform, ask.verdict == Some(Verdict::Different)) {
                (true, _) => "Sustituir la selección",
                (false, true) => "Insertar de todos modos",
                (false, false) => "Insertar",
            };
            if primary(ui, &p, name).clicked() {
                if transform {
                    app.replace_selection(ready);
                } else {
                    app.place(ready);
                }
                return false;
            }
            if secondary(ui, "Pedir otra").clicked() {
                ask.found = None;
            }
        } else {
            let ready = !ask.what.trim().is_empty() && !ask.asking;
            if ui.add_enabled_ui(ready, |ui| primary(ui, &p, "Pedir").clicked()).inner {
                app.start_assistant(ask);
            }
        }
        !secondary(ui, "Cerrar").clicked()
    })
}
