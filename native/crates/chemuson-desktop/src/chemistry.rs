//! Intercambio de estructuras: abrir, exportar, copiar y pegar en los formatos
//! químicos. Todo lo que necesita RDKit ocurre en otro hilo.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use chemuson_chemistry::{cml, formats, molfile, Format, Service};
use chemuson_document::stereo::legacy_reviews;
use chemuson_document::{Document, Fragment, MolGraph, Point, Rect, Relation, Selection};

use crate::app::App;
use crate::shell::plural;

/// Estructuras leídas de un archivo o de un texto.
#[derive(Debug, Default)]
pub struct Import {
    pub graphs: Vec<MolGraph>,
    /// Las posiciones del original tienen sentido entre sí.
    pub(crate) placed: bool,
    pub(crate) legacy: bool,
    pub(crate) undeclared_double_bonds: bool,
    pub warnings: Vec<String>,
}

const EXTENSIONS: &[&str] = &["mol", "sdf", "sd", "smi", "smiles", "cml", "cdx", "cdxml", "inchi"];
/// Más estructuras no caben en una hoja que se pueda manejar.
const MOST: usize = 200;

pub fn is_chemical(path: &Path) -> bool {
    let extension = path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_lowercase();
    EXTENSIONS.contains(&&*extension)
}

fn read_many<'a>(
    service: &Service,
    texts: impl Iterator<Item = &'a str>,
    read: fn(&Service, &str) -> Told,
) -> Result<Import, String> {
    let mut import = Import::default();
    let (mut failures, mut total, mut reason) = (0, 0, String::new());
    for text in texts {
        total += 1;
        if total > MOST {
            continue;
        }
        match read(service, text) {
            Ok((graph, told)) => {
                import.graphs.push(graph);
                import.warnings.extend(told.filter(|told| !import.warnings.contains(told)));
            }
            Err(error) => {
                failures += 1;
                reason = error;
            }
        }
    }
    if import.graphs.is_empty() {
        return Err(if reason.is_empty() { "No contiene ninguna estructura.".into() } else { reason });
    }
    if failures > 0 {
        import.warnings.push(format!("{failures} {} no se pudieron leer.", plural(failures, "estructura")));
    }
    if total > MOST {
        import.warnings.push(format!("Se han leído las primeras {MOST} estructuras de {total}."));
    }
    warn_about_bare_halogens(&mut import);
    Ok(import)
}

/// Un halógeno suelto significa cosas distintas según quién lo lea: para RDKit
/// un `Cl` solo es cloruro de hidrógeno, y ChemUSON no le pone ese hidrógeno
/// por su cuenta. Cuando aparece uno, se dice.
fn warn_about_bare_halogens(import: &mut Import) {
    let bare: Vec<String> = import
        .graphs
        .iter()
        .flat_map(|graph| {
            graph
                .valence_issues()
                .into_iter()
                .filter(|issue| issue.problem == chemuson_document::graph::ValenceProblem::Ambiguous)
                .map(|issue| issue.element)
        })
        .collect();
    if bare.is_empty() {
        return;
    }
    let count = bare.len();
    let mut names: Vec<String> = bare;
    names.sort();
    names.dedup();
    let what = if count == 1 { "un halógeno suelto" } else { "varios halógenos sueltos" };
    import.warnings.push(format!(
        "Hay {what} sin estado declarado ({}). Otros programas pueden leerlos como el hidrácido; \
         ChemUSON no les añade el hidrógeno por su cuenta.",
        names.join(", ")
    ));
}

fn read_cml(service: &Service, text: &str) -> Result<Import, String> {
    let reading = cml::read(service, text)?;
    let mut warnings = Vec::new();
    if reading.unread_stereo > 0 {
        let n = reading.unread_stereo;
        warnings.push(format!("{n} {} de estereoquímica no se entendieron.", plural(n, "indicación")));
    }
    Ok(Import {
        graphs: vec![reading.graph],
        placed: false,
        legacy: reading.legacy,
        undeclared_double_bonds: reading.undeclared_double_bonds,
        warnings,
    })
}

/// La primera palabra de cada línea; el resto es el nombre.
fn lines(text: &str) -> impl Iterator<Item = &str> {
    text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')).map(|line| {
        if line.starts_with("InChI=") {
            line
        } else {
            line.split_whitespace().next().unwrap_or_default()
        }
    })
}

/// Una estructura y lo que su texto decía y no se ha podido leer.
type Told = Result<(MolGraph, Option<String>), String>;

fn read_line(service: &Service, line: &str) -> Told {
    if line.starts_with("InChI=") {
        formats::from_inchi_telling(service, line)
    } else {
        formats::from_smiles_telling(service, line)
    }
}

fn read_mol(service: &Service, block: &str) -> Told {
    formats::from_mol(service, block).map(|graph| (graph, molfile::unread(block)))
}

/// Lee cualquier formato químico, reconociéndolo por su contenido.
pub fn read(service: &Service, data: &[u8]) -> Result<Import, String> {
    let text = String::from_utf8_lossy(data);
    let start = text.trim_start_matches('\u{feff}').trim_start();
    if data.starts_with(b"VjCD0100") || (start.starts_with('<') && text.contains("<CDXML")) {
        let graphs = formats::from_chemdraw(service, data)?;
        let warnings = vec!["De ChemDraw se han leído las estructuras; flechas y textos, no.".into()];
        return Ok(Import { graphs, placed: true, warnings, ..Import::default() });
    }
    if start.starts_with('<') {
        return read_cml(service, &text);
    }
    if text.contains("$$$$") {
        let blocks = molfile::split_sdf(&text);
        return read_many(service, blocks.iter().map(String::as_str), read_mol);
    }
    if looks_like_mol(&text) {
        return read_many(service, std::iter::once(&*text), read_mol);
    }
    read_many(service, lines(&text), read_line)
}

fn looks_like_mol(text: &str) -> bool {
    text.contains("M  END")
        || text.lines().take(8).any(|line| line.contains("V2000") || line.contains("V3000"))
}

/// Texto que casi seguro es una estructura. Una palabra corta como «CO» o
/// «NOTA» se trata como texto.
fn is_structure(text: &str) -> bool {
    let text = text.trim();
    if looks_like_mol(text) || text.starts_with("InChI=") || text.contains("<cml") || text.contains("<CDXML")
    {
        return true;
    }
    let allowed = |c: char| c.is_ascii_alphanumeric() || "=#()[]@+-/\\.:%*$~".contains(c);
    text.len() < 5000
        && !text.contains("://")
        && !text.contains(char::is_whitespace)
        && text.chars().all(allowed)
        && text.contains(|c| "CcNnOoSsPp".contains(c))
        && (text.len() >= 5 || text.contains(|c: char| "=#()[]".contains(c)))
        // «3-metil» o «2.5» empiezan como ningún SMILES.
        && text.starts_with(|c: char| c.is_ascii_alphabetic() || c == '[')
}

/// Reúne lo leído en un documento: en sus sitios si los tiene, o en filas.
pub(crate) fn arrange(import: &Import, width: f64, bond_length: f64) -> Document {
    let factor = bond_length / formats::BOND_LENGTH;
    let mut document = Document::new();
    document.begin("Importar");
    document.edit_settings(|s| s.bond_length = bond_length);
    let (mut x, mut y, mut tall) = (0.0, 0.0, 0.0f64);
    for graph in &import.graphs {
        let points = graph.atoms().map(|a| Point::new(a.x * factor, a.y * factor));
        let Some(area) = Rect::from_points(points) else { continue };
        let (dx, dy) = if import.placed {
            (0.0, 0.0)
        } else {
            if x > 0.0 && x + area.w > width {
                (x, y, tall) = (0.0, y + tall + bond_length * 1.5, 0.0);
            }
            let place = (x - area.x, y - area.y);
            x += area.w + bond_length * 1.5;
            tall = tall.max(area.h);
            place
        };
        let mut names = std::collections::HashMap::new();
        for atom in graph.atoms() {
            let mut copy = atom.clone();
            (copy.x, copy.y) = (atom.x * factor + dx, atom.y * factor + dy);
            names.insert(atom.id, document.add_atom(copy));
        }
        for bond in graph.bonds() {
            let mut copy = bond.clone();
            (copy.a1_id, copy.a2_id) = (names[&bond.a1_id], names[&bond.a2_id]);
            document.add_bond(copy);
        }
    }
    document.commit();
    document.clear_history();
    let mut state = document.stereo().clone();
    if import.legacy {
        state.pending_reviews = legacy_reviews(document.graph());
        state.convention_current = state.pending_reviews.is_empty();
    }
    if import.undeclared_double_bonds {
        state.pending_ez = chemuson_chemistry::stereo::undeclared_double_bonds(document.graph());
    }
    document.set_review(state);
    document
}

/// Lo que se exporta o se analiza: la selección o todo lo dibujado.
pub fn chosen(document: &Document, selection: &Selection) -> MolGraph {
    chosen_related(document, selection).0
}

/// Lo mismo, con lo que se ha declarado de sus piezas sueltas.
pub fn chosen_related(document: &Document, selection: &Selection) -> (MolGraph, Vec<Relation>) {
    let structure = Selection { annotations: Default::default(), ..selection.clone() };
    let part = if structure.is_empty() { None } else { Fragment::capture(document, &structure) };
    let of = |document: &Document| (document.graph().clone(), document.relations().to_vec());
    part.map_or_else(|| of(document), |part| of(part.document()))
}

fn export_text(
    service: &Service,
    graph: &MolGraph,
    format: &str,
) -> Result<(String, Option<String>), String> {
    let kind = match format {
        "mol" => Format::Mol,
        "cml" => Format::Cml,
        "smi" => Format::Smiles,
        "inchi" => Format::Inchi,
        "inchikey" => Format::InchiKey,
        _ => {
            // SDF: un registro por molécula.
            let mut text = String::new();
            let mut warning = None;
            let everyone = graph.atoms().map(|atom| atom.id);
            for molecule in chemuson_chemistry::stereo::molecules_of(graph, everyone) {
                let mut one = MolGraph::new();
                graph.atoms().filter(|a| molecule.contains(&a.id)).for_each(|a| _ = one.put_atom(a.clone()));
                graph
                    .bonds()
                    .filter(|b| molecule.contains(&b.a1_id))
                    .for_each(|b| _ = one.put_bond(b.clone()));
                let done = formats::export(service, &one, Format::Mol)?;
                warning = warning.or_else(|| done.losses.warning(Format::Mol.name()));
                text += done.text.trim_end();
                text += "\n$$$$\n";
            }
            return Ok((text, warning));
        }
    };
    let done = formats::export(service, graph, kind)?;
    let mut text = done.text;
    if !text.ends_with('\n') && format != "inchikey" {
        text.push('\n');
    }
    Ok((text, done.losses.warning(kind.name())))
}

pub fn format_name(format: &str) -> &'static str {
    match format {
        "mol" => "Molfile",
        "sdf" => "SDF",
        "cml" => "CML",
        "smi" => "SMILES",
        "inchi" => "InChI",
        _ => "InChIKey",
    }
}

impl App {
    /// Grafo del que hablan las órdenes químicas, con su R/S al día.
    pub(crate) fn structure(&mut self) -> Option<MolGraph> {
        self.editor(|editor| editor.finish());
        self.settle_stereo(self.active);
        let tab = self.tab()?;
        let graph = chosen(&tab.editor.document, &tab.editor.selection);
        (!graph.is_empty()).then_some(graph)
    }

    pub(crate) fn open_chemical(&mut self, path: PathBuf) {
        self.work(
            "Abriendo",
            {
                let path = path.clone();
                move |service, _| {
                    let data = std::fs::read(&path).map_err(|error| error.to_string())?;
                    read(service, &data)
                }
            },
            move |app, result: Result<Import, String>| {
                let name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
                match result {
                    Ok(import) => {
                        app.open_import(
                            &import,
                            Path::new(&name)
                                .file_stem()
                                .map_or(name.clone(), |stem| stem.to_string_lossy().into_owned()),
                        );
                        app.prefs.remember(path);
                        let n = import.graphs.len();
                        let mut text = format!("{n} {} de «{name}».", plural(n, "estructura"));
                        import.warnings.iter().for_each(|warning| text += &format!(" {warning}"));
                        app.say(text);
                    }
                    Err(error) => app.fail(format!("No se pudo abrir «{name}»: {error}")),
                }
            },
        );
    }

    fn open_import(&mut self, import: &Import, name: String) {
        let mut document = self.blank_document();
        let s = document.settings().clone();
        const MARGIN: f64 = 50.0;
        let content = arrange(import, s.paper_width - 2.0 * MARGIN, s.bond_length);
        let area =
            Rect::from_points(content.graph().atoms().map(|a| Point::new(a.x, a.y))).unwrap_or_default();
        let (w, h) = (s.paper_width.max(area.w + 2.0 * MARGIN), s.paper_height.max(area.h + 2.0 * MARGIN));
        document.edit_settings(|s| (s.paper_width, s.paper_height) = (w, h));
        let to = Point::new((w - area.w) / 2.0, ((h - area.h) / 2.0).min(h * 0.2).max(MARGIN));
        Fragment::from_document(content).insert_into(&mut document, to.x - area.x, to.y - area.y);
        document.clear_history();
        document.mark_unsaved();
        self.replace_blank();
        self.add_tab(document, None, name);
    }

    /// Coloca lo leído en la hoja actual, a la vista y seleccionado.
    pub(crate) fn insert_import(&mut self, import: &Import) {
        self.editor(|editor| {
            let s = editor.document.settings();
            let content = arrange(import, s.paper_width * 0.8, s.bond_length);
            let fragment = Fragment::from_document(content);
            let (from, to) = (fragment.center(), editor.insertion_point());
            let mut placed = Document::new();
            placed.begin("Colocar");
            fragment.insert_into(&mut placed, to.x - from.x, to.y - from.y);
            placed.commit();
            editor.paste(&Fragment::from_document(placed), 0, "Insertar estructura");
        });
    }

    /// Interpreta un texto como estructura. Si no lo es, `otherwise` decide.
    pub fn insert_structure(
        &mut self,
        data: Vec<u8>,
        otherwise: impl FnOnce(&mut App, String) + Send + 'static,
    ) {
        let Some(id) = self.tab().map(|tab| tab.id) else { return };
        self.work(
            "Leyendo la estructura",
            move |service, _| read(service, &data),
            move |app, result| {
                // Si se cambió de documento mientras tanto, no se inserta en otro.
                if app.tab().is_none_or(|tab| tab.id != id) {
                    return app.say("Se descartó la estructura: el documento ya no está a la vista.");
                }
                match result {
                    Ok(import) => {
                        app.insert_import(&import);
                        if !import.warnings.is_empty() {
                            app.say(import.warnings.join(" "));
                        }
                    }
                    Err(error) => otherwise(app, error),
                }
            },
        );
    }

    /// Pega un texto: como estructura si lo es, y si no como texto.
    pub(crate) fn paste_unknown_text(&mut self, text: &str) {
        if self.editing_text() || !is_structure(text) {
            return self.paste_text(text);
        }
        let text = text.to_owned();
        self.insert_structure(text.clone().into_bytes(), move |app, _| app.paste_text(&text));
    }

    pub fn copy_as(&mut self, format: &'static str) {
        let Some(graph) = self.structure() else { return };
        self.work(
            "Preparando la copia",
            move |service, _| export_text(service, &graph, format),
            move |app, result| match result {
                Ok((text, warning)) => {
                    let text =
                        if matches!(format, "mol" | "cml") { text } else { text.trim_end().to_owned() };
                    app.copy_text(text);
                    app.say(warning.unwrap_or_else(|| format!("{} copiado", format_name(format))));
                }
                Err(error) => app.fail(format!("No se pudo copiar como {}: {error}", format_name(format))),
            },
        );
    }

    pub(crate) fn export_chemical(&mut self, index: usize, format: &'static str, path: PathBuf) {
        self.settle_stereo(index);
        let Some(tab) = self.tabs.get(index) else { return };
        let graph = chosen(&tab.editor.document, &tab.editor.selection);
        self.work(
            "Exportando",
            move |service, _| {
                let (text, warning) = export_text(service, &graph, format)?;
                chemuson_document::persistence::write_atomic(&path, text.as_bytes())
                    .map_err(|error| error.to_string())?;
                Ok((path, warning))
            },
            |app, result: Result<(PathBuf, Option<String>), String>| match result {
                Ok((path, None)) => app.say(format!("Exportado a {}", path.display())),
                Ok((_, Some(warning))) => app.say(format!("Exportado. {warning}")),
                Err(error) => app.fail(format!("No se pudo exportar: {error}")),
            },
        );
    }
}

/// MOL de un fragmento copiado, para otros programas de química.
pub fn mol_of(service: &Service, fragment: &Arc<Fragment>) -> Option<Vec<u8>> {
    formats::to_mol(service, fragment.document().graph()).ok().map(String::into_bytes)
}

#[cfg(test)]
mod tests {
    use super::is_structure;

    #[test]
    fn words_are_not_taken_for_structures() {
        for text in ["C1=CC=CC=C1", "CC(=O)O", "C#N", "[Na+].[Cl-]", "CCCCO", "InChI=1S/CH4/h1H4"] {
            assert!(is_structure(text), "{text}");
        }
        for text in ["CO", "NOTA", "dos palabras", "2.5", "3-metil", "78 %", "https://a.es", ""] {
            assert!(!is_structure(text), "{text}");
        }
    }
}
