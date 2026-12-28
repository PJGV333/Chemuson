//! Nombres sistemáticos de moléculas sencillas (`chemname` en Python).
//!
//! El motor es el mismo, con sus grupos y prioridades. En modo antiguo
//! (`legacy`) da exactamente los nombres de la versión en Python; el modo normal
//! corrige los que no correspondían a la molécula y avisa cuando un nombre es
//! incompleto.

mod coordination;
mod cyclic;
mod linear;
mod pyrene;
mod render;
mod special;
mod substituents;
mod urea;
mod view;

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::time::Duration;

use chemuson_document::{AtomId, MolGraph};
use serde_json::json;

use crate::client::{Cancel, Fault, Service};
use crate::prepare::payload;
use crate::{abbreviations, stereo};
use view::{Named, Rings, Set, View};

/// Más allá, los nombres dejan de ser útiles y la búsqueda es cara.
pub const LIMIT: usize = 120;
const LIMIT_TIME: Duration = Duration::from_secs(8);

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Name {
    pub text: String,
    /// Lo que el nombre no cuenta de la molécula.
    pub omits: Vec<&'static str>,
    /// Qué número tiene cada átomo *en el nombre*: los localizadores del
    /// progenitor. Vacío cuando el nombre no viene de numerar nada, como los
    /// retenidos o los azúcares reconocidos por plantilla.
    pub locants: BTreeMap<AtomId, usize>,
}

pub(crate) struct Engine<'a> {
    view: &'a View<'a>,
    /// Descriptores estereoquímicos de una cadena, numerados sobre ella.
    ask: &'a dyn Fn(&[AtomId]) -> Vec<String>,
}

impl Engine<'_> {
    /// Un intento de nombre. Olvida antes la numeración apuntada, para que
    /// la que quede sea la del camino que ha dado el nombre.
    fn try_name<T>(&self, attempt: impl FnOnce() -> Named<T>) -> Named<T> {
        self.view.forget_numbering();
        let result = attempt();
        if result.is_err() {
            self.view.forget_numbering();
        }
        result
    }

    fn name(&self) -> Named<String> {
        let view = self.view;
        if view.legacy {
            if let Some((base, mapping)) = special::detect(view) {
                view.forget_numbering();
                return special::name(view, base, &mapping);
            }
        }
        if let Some(name) = coordination::name(view) {
            view.forget_numbering();
            return Ok(name);
        }
        let rings = Rings::new(view);
        // Las ureas y las tioureas tienen nombre propio con sus
        // sustituyentes en los nitrógenos. En modo antiguo no: ese modo
        // reproduce lo que daba la versión en Python, aciertos y errores.
        if !view.legacy {
            if let Some(name) = urea::name(view, &rings) {
                view.forget_numbering();
                return Ok(name);
            }
        }
        if rings.all.is_empty() {
            return self.try_name(|| self.linear(None, None));
        }
        let in_ring: Set = rings.all.iter().flatten().copied().collect();
        let chain = linear::longest_chain(view, |atom| !in_ring.contains(&atom));
        if let ([ring], false) = (rings.all.as_slice(), view.legacy) {
            if chain.len() <= 1 || linear::functional_group(view, &chain).is_none() {
                if let Ok(Some(name)) = self.try_name(|| self.ring_with_suffix(ring, &rings)) {
                    return Ok(name);
                }
                view.vague.set(false);
            }
        }
        let by_chain = || self.try_name(|| self.linear(Some(&chain), Some(&rings)));
        if !chain.is_empty() && linear::functional_group(view, &chain).is_some() {
            return by_chain();
        }
        if let [ring] = rings.all.as_slice() {
            if rings.kind(ring).is_some() && chain.len() > ring.len() {
                return by_chain();
            }
        }
        if let Ok(name) = self.try_name(|| self.cyclic(&rings.all, &rings)) {
            return Ok(name);
        }
        view.vague.set(false);
        let of_kind = |kind: &str| -> Vec<Set> {
            rings.all.iter().filter(|ring| rings.kind(ring) == Some(kind)).cloned().collect()
        };
        let (benzenes, cyclohexanes) = (of_kind("benzene"), of_kind("cyclohexane"));
        if !benzenes.is_empty() && chain.len() <= 6 {
            return self.try_name(|| self.cyclic(&benzenes, &rings));
        }
        if !cyclohexanes.is_empty() {
            return if chain.len() > 6 {
                by_chain()
            } else {
                self.try_name(|| self.cyclic(&cyclohexanes, &rings))
            };
        }
        if chain.is_empty() {
            self.try_name(|| self.cyclic(&rings.all, &rings))
        } else {
            by_chain()
        }
    }
}

/// Nombre de una molécula, o `None` si el motor no sabe darle uno.
pub fn name(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Option<Name>, Fault> {
    let graph = abbreviations::expand(graph);
    let heavy = graph.atoms().filter(|atom| atom.element != "H").count();
    if heavy == 0 || heavy > LIMIT || graph.components().len() != 1 {
        return Ok(None);
    }
    if (10..=12).contains(&heavy) && graph.atoms().filter(|atom| atom.element == "O").count() >= 5 {
        let answer = service.request_with(&payload(&graph, "graph_to_inchi"), LIMIT_TIME, cancel, |_| {})?;
        if let Some(name) = answer["inchikey"].as_str().and_then(special::sugar) {
            return Ok(Some(Name { text: name.into(), omits: Vec::new(), locants: BTreeMap::new() }));
        }
    }
    let view = View::new(&graph, false);
    let fault = RefCell::new(None);
    let ask = |chain: &[AtomId]| {
        descriptors(service, &graph, chain, cancel).unwrap_or_else(|error| {
            fault.replace(Some(error));
            Vec::new()
        })
    };
    let Ok(text) = (Engine { view: &view, ask: &ask }).name() else {
        // El motor no ha sabido: puede ser uno de los nombres que la IUPAC
        // conserva y que no se deducen de ninguna regla.
        let retained = retained_name(service, &graph, cancel)?;
        return Ok(retained.map(|text| Name { text, omits: Vec::new(), locants: BTreeMap::new() }));
    };
    if let Some(error) = fault.take() {
        return Err(error);
    }
    let drawn = stereo::derive(service, &graph, cancel)?;
    let omits = omitted(&view, &text, &drawn);
    Ok(Some(Name { text, omits, locants: view.numbering() }))
}

/// Un nombre retenido, buscado por la identidad de la molécula.
fn retained_name(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Option<String>, Fault> {
    let answer = service.request_with(&payload(graph, "graph_to_inchi"), LIMIT_TIME, cancel, |_| {})?;
    let key = answer["inchikey"].as_str().unwrap_or_default();
    Ok(special::retained(key).map(str::to_owned))
}

/// Lo que hay en la molécula y el nombre no dice.
fn omitted(view: &View, text: &str, drawn: &stereo::Drawn) -> Vec<&'static str> {
    let mut omits = Vec::new();
    if view.vague.get() {
        omits.push("la naturaleza exacta de algún sustituyente");
    }
    let tokens = text
        .strip_prefix('(')
        .and_then(|rest| rest.split_once(")-"))
        .map_or(0, |(all, _)| all.split(',').filter(|token| token.ends_with(['R', 'S', 'E', 'Z'])).count());
    if tokens < drawn.cip.len() + drawn.ez.len() {
        omits.push("toda la configuración R/S o E/Z");
    }
    let charged = view.atoms().filter(|atom| {
        let charge = view.charge(*atom);
        charge != 0 && !view.neighbors(*atom).iter().any(|n| view.charge(*n) * charge < 0)
    });
    if charged.count() > usize::from(text.ends_with("ate")) && !text.ends_with(')') {
        omits.push("la carga");
    }
    if view.atoms().filter(|atom| view.isotope(*atom).is_some()).count()
        > text.matches(['(', 'd', 't']).count()
    {
        omits.push("los isótopos");
    } else if view
        .atoms()
        .any(|a| view.isotope(a).is_some_and(|mass| !text.contains(&mass.to_string()) && mass > 3))
    {
        omits.push("los isótopos");
    }
    if view.atoms().any(|atom| view.has_radical(atom)) && !text.ends_with("yl") && !text.contains("oxyl") {
        omits.push("los electrones desapareados");
    }
    omits
}

/// El nombre que daría la versión en Python, o `None` donde decía `N/D`.
pub fn legacy_name(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Option<String> {
    let view = View::new(graph, true);
    let ask = |chain: &[AtomId]| descriptors(service, graph, chain, cancel).unwrap_or_default();
    Engine { view: &view, ask: &ask }.name().ok()
}

fn descriptors(
    service: &Service,
    graph: &MolGraph,
    chain: &[AtomId],
    cancel: &Cancel,
) -> Result<Vec<String>, Fault> {
    let mut request = payload(graph, "advanced_graph");
    request["chain"] = json!(chain);
    let answer = service.request_with(&request, LIMIT_TIME, cancel, |_| {})?;
    let list = answer["descriptors"].as_array().cloned().unwrap_or_default();
    Ok(list.iter().filter_map(|text| text.as_str().map(str::to_owned)).collect())
}
