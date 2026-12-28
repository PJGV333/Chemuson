//! Plantillas incluidas y del usuario, con su panel.

use std::path::Path;
use std::sync::{Arc, OnceLock};

use chemuson_chemistry::{formats, Service};
use chemuson_document::persistence;
use chemuson_document::stereo::legacy_reviews;
use chemuson_document::{Atom, Bond, Document, Fragment};
use chemuson_editor::{projections, Placement, Tool};
use egui::{Ui, Vec2};
use serde_json::{json, Value};

use crate::app::App;
use crate::dialogs::Dialog;
use crate::inspector::title;
use crate::toolbox::thumbnail;
use crate::widgets::section;

#[derive(Clone, Debug)]
pub struct Template {
    pub id: String,
    pub name: String,
    pub category: String,
    pub fragment: Arc<Fragment>,
}

#[derive(Default)]
pub struct Library {
    pub own: Vec<Template>,
    loaded: bool,
    pub filter: String,
}

pub const OWN_CATEGORY: &str = "Mis plantillas";

fn from_parts(entry: &Value) -> Option<Document> {
    let mut document = Document::new();
    document.begin("Plantilla");
    let mut ids = Vec::new();
    for item in entry["atoms"].as_array()? {
        let mut atom = Atom::new(item[0].as_str()?, item[1].as_f64()?, item[2].as_f64()?);
        atom.charge = item[3].as_i64()? as i32;
        atom.stereo_cip = item[4].as_str().map(str::to_owned);
        atom.explicit_h = item[5].as_i64().map(|h| h as i32);
        atom.is_explicit = atom.element != "C";
        ids.push(document.add_atom(atom));
    }
    for item in entry["bonds"].as_array()? {
        let end = |i: usize| ids.get(item[i].as_u64()? as usize).copied();
        let mut bond = Bond::new(end(0)?, end(1)?);
        bond.order = item[2].as_i64()? as i32;
        bond.style = serde_json::from_value(item[3].clone()).ok()?;
        bond.stereo = serde_json::from_value(item[4].clone()).ok()?;
        bond.is_aromatic = item[5].as_bool()?;
        bond.stereo_ez = item[6].as_str().map(str::to_owned);
        bond.ez_from_drawing = true;
        document.add_bond(bond);
    }
    document.commit();
    document.clear_history();
    Some(document)
}

/// Estructuras que vienen con la aplicación.
pub fn included() -> &'static [Template] {
    static LIST: OnceLock<Vec<Template>> = OnceLock::new();
    LIST.get_or_init(|| {
        let mut list = Vec::new();
        let mut add = |category: &str, name: &str, document: Document| {
            list.push(Template {
                id: format!("incluida-{}", list.len()),
                name: name.to_owned(),
                category: category.to_owned(),
                fragment: Arc::new(Fragment::from_document(document)),
            });
        };
        let data: Vec<Value> =
            serde_json::from_str(include_str!("../assets/plantillas.json")).unwrap_or_default();
        type Draw = fn(&mut Document);
        let drawn: [(&str, &str, Draw); 11] = [
            ("Azúcares", "α-D-Glucosa, Haworth", |d| projections::glucose(d, false, 40.0)),
            ("Azúcares", "β-D-Glucosa, Haworth", |d| projections::glucose(d, true, 40.0)),
            ("Azúcares", "β-D-Ribosa, Haworth", |d| projections::ribose(d, 40.0)),
            ("Azúcares", "D-Glucosa, Fischer", |d| {
                projections::fischer(d, "CHO", &[true, false, true, true], "CH2OH", 40.0)
            }),
            ("Azúcares", "Anillo de furanosa", |d| projections::haworth(d, 5, &[], 40.0)),
            ("Esqueletos", "Ciclohexano en silla", |d| projections::chair(d, false, 40.0)),
            ("Esqueletos", "La otra silla", |d| projections::chair(d, true, 40.0)),
            ("Esqueletos", "Ciclohexano en bote", |d| projections::boat(d, 40.0)),
            ("Conformaciones", "Caballete alternado", |d| {
                projections::sawhorse(d, &["H", "H", "H"], &["H", "H", "H"], true, 40.0)
            }),
            ("Conformaciones", "Caballete eclipsado", |d| {
                projections::sawhorse(d, &["H", "H", "H"], &["H", "H", "H"], false, 40.0)
            }),
            ("Conformaciones", "Caballete del butano", |d| {
                projections::sawhorse(d, &["CH3", "H", "H"], &["CH3", "H", "H"], true, 40.0)
            }),
        ];
        for entry in &data {
            if let Some(document) = from_parts(entry) {
                let text = |key: &str| entry[key].as_str().unwrap_or_default().to_owned();
                add(&text("category"), &text("name"), document);
            }
        }
        for (category, name, draw) in drawn {
            let mut document = Document::new();
            document.begin("Plantilla");
            draw(&mut document);
            document.commit();
            document.clear_history();
            add(category, name, document);
        }
        list
    })
}

fn new_id() -> String {
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap_or_default();
    static NEXT: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let next = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    format!("tpl_{:x}{next:04x}", now.as_nanos())
}

fn to_json(templates: &[Template], molblocks: &[String]) -> String {
    let mut categories: Vec<&str> = templates.iter().map(|t| &*t.category).collect();
    categories.sort_unstable();
    categories.dedup();
    let entries: Vec<Value> = templates
        .iter()
        .enumerate()
        .map(|(i, t)| {
            let document = t.fragment.document();
            let pending = document.stereo().needs_attention();
            json!({
                "id": t.id,
                "name": t.name,
                "category": t.category,
                "molblock": molblocks.get(i).cloned().unwrap_or_default(),
                "smiles": "",
                "stereo_clean": !pending,
                "stereo_inherited": pending,
                "fragment": persistence::to_value(document),
            })
        })
        .collect();
    let all = json!({"version": 2, "stereo_review_pass": 2, "categories": categories, "templates": entries});
    serde_json::to_string_pretty(&all).unwrap_or_default()
}

/// Lee una biblioteca propia o de la versión en Python.
fn read(service: Option<&Service>, bytes: &[u8]) -> Result<Vec<Template>, String> {
    let data: Value =
        serde_json::from_slice(bytes).map_err(|error| format!("No es una biblioteca válida: {error}"))?;
    let entries = data["templates"].as_array().ok_or("El archivo no contiene plantillas.")?;
    let mut list = Vec::new();
    for entry in entries {
        let text = |key: &str| entry[key].as_str().unwrap_or_default().trim().to_owned();
        let document = match (persistence::from_value(entry["fragment"].clone()), service) {
            (Ok(document), _) => document,
            (Err(_), Some(service)) => {
                let (mol, smiles) = (text("molblock"), text("smiles"));
                let graph = if mol.is_empty() {
                    formats::from_smiles(service, &smiles)
                } else {
                    formats::from_mol(service, &mol)
                };
                let Ok(graph) = graph else { continue };
                let import = crate::chemistry::Import { graphs: vec![graph], ..Default::default() };
                let mut document = crate::chemistry::arrange(&import, 1000.0, 40.0);
                // Las guardadas antes de registrar la convención pudieron
                // quedar reflejadas: se preguntará al insertarlas.
                if !mol.is_empty() && entry["stereo_clean"] != true {
                    let mut state = document.stereo().clone();
                    state.pending_reviews = legacy_reviews(document.graph());
                    state.convention_current = state.pending_reviews.is_empty();
                    document.set_review(state);
                }
                document
            }
            (Err(_), None) => continue,
        };
        if document.is_empty() {
            continue;
        }
        let or = |value: String, other: &str| if value.is_empty() { other.to_owned() } else { value };
        list.push(Template {
            id: or(text("id"), &new_id()),
            name: or(text("name"), "Sin nombre"),
            category: or(text("category"), OWN_CATEGORY),
            fragment: Arc::new(Fragment::from_document(document)),
        });
    }
    Ok(list)
}

impl App {
    fn library_file(&self) -> std::path::PathBuf {
        self.folders.config.join("plantillas.json")
    }

    pub fn load_templates(&mut self) {
        if std::mem::replace(&mut self.library.loaded, true) {
            return;
        }
        let path = self.library_file();
        let Ok(bytes) = std::fs::read(&path) else { return };
        match read(None, &bytes) {
            Ok(list) => self.library.own = list,
            Err(error) => {
                let _ = std::fs::rename(&path, path.with_extension("json.dañado"));
                self.fail(format!("No se pudieron leer tus plantillas: {error}"));
            }
        }
    }

    fn store_templates(&mut self) {
        let path = self.library_file();
        let done = std::fs::create_dir_all(&self.folders.config)
            .and_then(|()| persistence::write_atomic(&path, to_json(&self.library.own, &[]).as_bytes()));
        if let Err(error) = done {
            self.fail(format!("No se pudieron guardar las plantillas: {error}"));
        }
    }

    pub fn use_template(&mut self, template: &Template) {
        self.set_tool(Tool::Place(Arc::new(Placement {
            name: template.name.clone(),
            fragment: (*template.fragment).clone(),
            once: true,
        })));
        self.say(format!("{}: haz clic donde quieras colocarla, o en un átomo para unirla.", template.name));
    }

    pub fn ask_save_template(&mut self) {
        self.load_templates();
        self.editor(|editor| editor.finish());
        self.settle_stereo(self.active);
        let Some(tab) = self.tab() else { return };
        let Some(fragment) = tab.editor.capture() else { return };
        self.dialog = Some(Dialog::Template {
            id: None,
            name: String::new(),
            category: OWN_CATEGORY.to_owned(),
            fragment: Some(Arc::new(fragment)),
        });
    }

    /// Guarda una plantilla nueva o los cambios de nombre de una que ya existía.
    pub fn save_template(
        &mut self,
        id: Option<&str>,
        name: &str,
        category: &str,
        fragment: Option<Arc<Fragment>>,
    ) {
        let clean = |text: &str, other: &str| {
            let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
            if text.is_empty() {
                other.to_owned()
            } else {
                text
            }
        };
        let (name, category) = (clean(name, "Sin nombre"), clean(category, OWN_CATEGORY));
        if let Some(found) = self.library.own.iter_mut().find(|t| Some(&*t.id) == id) {
            (found.name, found.category) = (name.clone(), category);
        } else if let Some(fragment) = fragment {
            self.library.own.push(Template { id: new_id(), name: name.clone(), category, fragment });
        }
        self.store_templates();
        self.show_panel(crate::prefs::Panel::Templates);
        self.say(format!("Plantilla «{name}» guardada"));
    }

    pub fn delete_template(&mut self, id: &str) {
        let Some(at) = self.library.own.iter().position(|t| t.id == id) else { return };
        let old = self.library.own.remove(at);
        self.store_templates();
        self.say(format!("Plantilla «{}» eliminada", old.name));
    }

    pub fn import_templates(&mut self, path: &Path) {
        self.load_templates();
        let path = path.to_path_buf();
        self.work(
            "Importando plantillas",
            move |service, _| {
                let bytes = std::fs::read(&path).map_err(|error| error.to_string())?;
                read(Some(service), &bytes)
            },
            |app, result| match result {
                Ok(list) => {
                    let content = |t: &Template| persistence::to_string(t.fragment.document());
                    let known: Vec<(String, String)> = included()
                        .iter()
                        .chain(&app.library.own)
                        .map(|t| (t.name.clone(), content(t)))
                        .collect();
                    let mut added = 0;
                    for mut template in list {
                        if known.contains(&(template.name.clone(), content(&template))) {
                            continue;
                        }
                        if app.library.own.iter().any(|t| t.id == template.id) {
                            template.id = new_id();
                        }
                        app.library.own.push(template);
                        added += 1;
                    }
                    app.store_templates();
                    app.say(match added {
                        0 => "No había plantillas nuevas.".to_owned(),
                        1 => "1 plantilla importada".to_owned(),
                        n => format!("{n} plantillas importadas"),
                    });
                }
                Err(error) => app.fail(format!("No se pudo importar: {error}")),
            },
        );
    }

    pub fn export_templates(&mut self, path: &Path) {
        self.load_templates();
        let (list, path) = (self.library.own.clone(), path.to_path_buf());
        self.work(
            "Exportando plantillas",
            move |service, _| {
                // El MOL permite leerlas también en la versión en Python.
                let molblocks: Vec<String> = list
                    .iter()
                    .map(|t| formats::to_mol(service, t.fragment.document().graph()).unwrap_or_default())
                    .collect();
                persistence::write_atomic(&path, to_json(&list, &molblocks).as_bytes())
                    .map(|()| list.len())
                    .map_err(|error| error.to_string())
            },
            |app, result| match result {
                Ok(count) => app.say(format!("Exportadas: {count}")),
                Err(error) => app.fail(format!("No se pudo exportar: {error}")),
            },
        );
    }
}

/// Minúsculas y sin tildes, para buscar.
fn plain(text: &str) -> String {
    text.to_lowercase()
        .chars()
        .map(|c| match c {
            'á' => 'a',
            'é' => 'e',
            'í' => 'i',
            'ó' => 'o',
            'ú' | 'ü' => 'u',
            c => c,
        })
        .collect()
}

pub fn show(app: &mut App, ui: &mut Ui) {
    app.load_templates();
    title(ui, app, "Plantillas", "Elige una y haz clic en la hoja, o en un átomo para unirla.");
    ui.add_space(6.0);
    let p = app.palette;
    let mut filter = std::mem::take(&mut app.library.filter);
    let field = egui::TextEdit::singleline(&mut filter).hint_text("Buscar").desired_width(f32::INFINITY);
    let field = ui.add(field);
    field.widget_info(|| egui::WidgetInfo::labeled(egui::Role::TextInput, true, "Buscar plantillas"));
    let wanted = plain(filter.trim());
    app.library.filter = filter;
    ui.add_space(4.0);
    ui.horizontal(|ui| {
        for id in ["template.save", "template.import", "template.export"] {
            let command = crate::commands::find(id);
            let name = command.name.trim_end_matches('…').trim_end_matches(" plantillas");
            let name = if id == "template.save" { "Guardar selección" } else { name };
            let enabled = app.can(command.need);
            if ui.add_enabled(enabled, egui::Button::new(name)).on_hover_text(command.help).clicked() {
                app.run(command);
            }
        }
    });
    let own = app.library.own.clone();
    let shown: Vec<&Template> = own
        .iter()
        .chain(included())
        .filter(|t| wanted.is_empty() || plain(&format!("{} {}", t.name, t.category)).contains(&wanted))
        .collect();
    let mut categories: Vec<&str> = Vec::new();
    for template in &shown {
        if !categories.contains(&&*template.category) {
            categories.push(&template.category);
        }
    }
    if shown.is_empty() {
        ui.add_space(8.0);
        ui.label("Ninguna plantilla se llama así.");
    }
    let mut chosen = None;
    let mut edit = None;
    let mut remove = None;
    for (index, category) in categories.iter().enumerate() {
        section(ui, &p, &category.to_uppercase());
        let columns = 4;
        let side = ((ui.available_width() - 3.0 * 6.0) / columns as f32).floor();
        egui::Grid::new(("plantillas", index)).spacing(Vec2::splat(6.0)).show(ui, |ui| {
            let list = shown.iter().filter(|t| t.category == *category);
            for (i, template) in list.enumerate() {
                if i > 0 && i % columns == 0 {
                    ui.end_row();
                }
                let selected = matches!(app.tool(), Tool::Place(item) if item.name == template.name);
                let build = |d: &mut Document| *d = template.fragment.document().clone();
                let size = Vec2::splat(side);
                let area = ui.cursor().min;
                if thumbnail(ui, app, &template.id, &template.name, size, selected, build) {
                    chosen = Some((*template).clone());
                }
                if own.iter().any(|t| t.id == template.id) {
                    let rect = egui::Rect::from_min_size(area, size);
                    let id = ui.scope_id().with(&template.id);
                    ui.interact(rect, id, egui::Sense::click()).context_menu(|ui| {
                        if ui.button("Cambiar nombre o grupo…").clicked() {
                            edit = Some((*template).clone());
                            ui.close();
                        }
                        if ui.button("Eliminar").clicked() {
                            remove = Some(template.id.clone());
                            ui.close();
                        }
                    });
                }
            }
        });
    }
    if let Some(template) = chosen {
        app.use_template(&template);
    }
    if let Some(t) = edit {
        app.dialog =
            Some(Dialog::Template { id: Some(t.id), name: t.name, category: t.category, fragment: None });
    }
    if let Some(id) = remove {
        app.delete_template(&id);
    }
}
