//! Numeración química: los números que cada átomo tiene *en su nombre*.
//!
//! Hay tres numeraciones distintas y no se mezclan:
//!
//! - La **gráfica**, que es la de siempre: de izquierda a derecha y de abajo
//!   arriba. Sirve para señalar átomos en una figura y **no es** la
//!   numeración de la IUPAC.
//! - La **química**, que la da el motor de nombres: el nitrógeno de la
//!   piridina es el uno porque el nombre dice que lo es. Sale de la misma
//!   decisión que el nombre —el progenitor que lleva el grupo principal—, y
//!   sólo si ese nombre dice la molécula entera. Se escribe en el documento,
//!   así que se guarda, se copia y se deshace.
//! - La **personalizada**, la que escribe quien dibuja: `1'`, `3a`, `Ha`. Se
//!   guarda igual, en el mismo sitio.

use std::collections::{BTreeMap, BTreeSet};

use chemuson_chemistry::naming;
use chemuson_document::numbering::Numbering;
use chemuson_document::{AtomId, MolGraph, Selection};

use crate::app::App;

/// Cada molécula de la hoja, por separado y con sus identificadores.
pub(crate) fn molecules(graph: &MolGraph, selection: &Selection) -> Vec<MolGraph> {
    let chosen = selection.covered_atoms(graph);
    let wanted = |id: AtomId| chosen.is_empty() || chosen.contains(&id);
    let everyone = graph.atoms().map(|atom| atom.id);
    let mut out = Vec::new();
    for molecule in chemuson_chemistry::stereo::molecules_of(graph, everyone) {
        if !molecule.iter().copied().any(wanted) {
            continue;
        }
        let mut one = MolGraph::new();
        graph.atoms().filter(|a| molecule.contains(&a.id)).for_each(|a| _ = one.put_atom(a.clone()));
        graph.bonds().filter(|b| molecule.contains(&b.a1_id)).for_each(|b| _ = one.put_bond(b.clone()));
        out.push(one);
    }
    out
}

/// Lo que devuelve el trabajo: números por átomo y las moléculas que se han
/// quedado sin numerar.
pub struct Chemical {
    pub numbers: BTreeMap<AtomId, String>,
    /// Los átomos de las moléculas que se han mirado: lo que llevaran escrito queda anticuado.
    pub looked: BTreeSet<AtomId>,
    /// Cuántas moléculas no tienen nombre, y por tanto tampoco numeración.
    pub unnamed: usize,
    /// Cuántas lo tienen pero sin numerar nada: un nombre retenido, como el
    /// coroneno o la urea, no numera átomos.
    pub without_locants: usize,
}

impl App {
    /// Numera los átomos con los localizadores del nombre.
    pub fn number_chemically(&mut self) {
        let Some(tab) = self.tab() else { return };
        let parts = molecules(tab.editor.document.graph(), &tab.editor.selection);
        if parts.is_empty() {
            self.say("No hay ninguna estructura que numerar");
            return;
        }
        let asked = (tab.id, tab.editor.document.revisions().drawing());
        self.work(
            "Numerando por el nombre",
            move |service, cancel| {
                let mut done = Chemical {
                    numbers: BTreeMap::new(),
                    looked: parts.iter().flat_map(|part| part.atoms().map(|atom| atom.id)).collect(),
                    unnamed: 0,
                    without_locants: 0,
                };
                for part in parts {
                    match naming::name(service, &part, cancel) {
                        Ok(Some(name)) if !name.locants.is_empty() => {
                            done.numbers.extend(name.locants.iter().map(|(id, at)| (*id, at.clone())))
                        }
                        Ok(Some(_)) => done.without_locants += 1,
                        Ok(None) => done.unnamed += 1,
                        // Un fallo del servicio no es una molécula sin nombre:
                        // se cuenta aparte para no decir lo que no es.
                        Err(_) => done.unnamed += 1,
                    }
                }
                done
            },
            move |app, done| {
                // Si se ha seguido dibujando, esos números ya no son de lo que hay.
                let now = app.tab().map(|tab| (tab.id, tab.editor.document.revisions().drawing()));
                if now == Some(asked) {
                    app.apply_chemical_numbers(done);
                } else {
                    app.say("El dibujo ha cambiado mientras se numeraba: vuelve a pedirlo");
                }
            },
        );
    }

    fn apply_chemical_numbers(&mut self, done: Chemical) {
        let count = done.numbers.len();
        let old = self.tab().map(|tab| tab.editor.document.atom_numbers().clone()).unwrap_or_default();
        // Lo que se había escrito en otras moléculas de la hoja no se toca.
        let mut numbers = old.clone();
        numbers.retain(|atom, _| !done.looked.contains(atom));
        let stale = numbers.len() < old.len();
        // Son los del progenitor: el nivel cero. Así dejan de verse si la molécula deja de ser ésa.
        let levels: BTreeMap<AtomId, u8> = done.numbers.keys().map(|atom| (*atom, 0)).collect();
        numbers.extend(done.numbers);
        if count == 0 {
            // Sin nombre no hay localizadores, y los de antes serían de otra estructura.
            if stale {
                self.change(move |document, _| document.set_atom_numbers(numbers.clone()));
            }
            let also = if stale { ", y se han quitado los números que tenían" } else { "" };
            self.say(format!("Ninguna de estas estructuras tiene un nombre que numere sus átomos{also}"));
            return;
        }
        // Los números y el encenderlos van en el mismo paso: deshacer una
        // numeración es una sola orden, no dos. Y si no se veían, se
        // encienden, que numerar sin enseñarlo sería trabajar para nada.
        let with_structures = self.setting(|s| s.numbering.structures());
        let mode = if with_structures { Numbering::Both } else { Numbering::Atoms };
        self.change(move |document, _| {
            document.begin("Numerar por el nombre");
            document.set_name_numbers(numbers.clone(), &levels);
            document.edit_settings(|settings| settings.numbering = mode);
            document.commit();
        });
        let which =
            if count == 1 { "Numerado 1 átomo".into() } else { format!("Numerados {count} átomos") };
        let mut said = format!("{which} con los localizadores del nombre");
        if done.unnamed > 0 {
            said += &format!("; {} sin nombre, que se quedan sin número", done.unnamed);
        }
        if done.without_locants > 0 {
            said += &format!("; {} con nombre retenido, que no numera átomos", done.without_locants);
        }
        self.say(said);
    }

    /// Vuelve a la numeración gráfica: quita los números escritos.
    pub fn clear_written_numbers(&mut self) {
        if self.tab().is_some_and(|tab| tab.editor.document.atom_numbers().is_empty()) {
            self.say("No hay números escritos");
            return;
        }
        self.change(|document, _| document.set_atom_numbers(BTreeMap::new()));
        self.say("Números escritos quitados; vuelve la numeración por posición");
    }

    /// Pone el número de un átomo a mano: `1'`, `3a`, `Ha`.
    pub fn set_atom_number(&mut self, atom: AtomId, text: &str) {
        let text = text.trim().to_owned();
        self.change(|document, _| {
            document.set_atom_number(atom, Some(text.clone()).filter(|t| !t.is_empty()))
        });
    }
}
