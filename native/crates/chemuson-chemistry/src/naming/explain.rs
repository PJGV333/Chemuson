//! Por qué un nombre es el que es: qué se consideró, qué se descartó y con qué regla.
//!
//! No decide nada. Vuelve a pasar por **las mismas** funciones que nombran, con el encargo de guardar lo
//! que descartan, y si el nombre que sale no es el que se dio, no se cuenta nada.

use std::collections::BTreeMap;

use chemuson_cpe::characteristic::{find, principal, Function, Stage};
use chemuson_cpe::Molecule;
use chemuson_document::{AtomId, MolGraph};

use super::{composition, configurations, coordination, layout, saccharide, spelled, systematic};
use crate::abbreviations;
use crate::client::{Cancel, Fault, Service};

/// Un grupo característico y por qué es o no el que manda.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Group {
    pub function: String,
    /// El número de su clase en P-41: cuanto más bajo, antes va.
    pub class: u8,
    pub within: u8,
    pub center: AtomId,
    pub principal: bool,
}

/// Una criba de candidatos a progenitor.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sieve {
    pub reference: &'static str,
    pub reason: &'static str,
    pub considered: usize,
    pub kept: usize,
    /// Algunos de los descartados: los átomos de cada uno.
    pub discarded: Vec<Vec<AtomId>>,
}

/// Un nombre que no ganó.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Loser {
    pub name: String,
    pub parent: Vec<AtomId>,
    pub reference: &'static str,
    /// Lo que tiene el ganador y éste no.
    pub reason: &'static str,
}

/// Las decisiones sobre **una** especie del dibujo.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Explanation {
    pub name: Option<String>,
    /// Con qué se nombró y la sección que lo permite.
    pub method: (&'static str, &'static str),
    pub groups: Vec<Group>,
    pub parents: Vec<Sieve>,
    pub parent: Vec<AtomId>,
    pub rivals: Vec<Loser>,
    /// Cuando no hay nada que contar, por qué.
    pub note: Option<String>,
}

/// La explicación de cada especie del dibujo, en el orden en que están en él.
pub fn explain(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Vec<Explanation>, Fault> {
    let graph = abbreviations::expand(graph);
    graph.components().into_iter().map(|atoms| one(service, &graph.only(&atoms), cancel)).collect()
}

fn one(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Explanation, Fault> {
    let given = super::describe(service, graph, cancel)?;
    let name = given.name.or(given.partial).map(|name| name.text);
    let silent = |note: &str| Explanation { note: Some(note.to_owned()), ..Explanation::default() };
    let Some(m) = spelled(graph) else {
        return Ok(silent("los dobles de un anillo aromático no se dejan repartir"));
    };
    let by =
        |method| Explanation { name: name.clone(), method, groups: groups(&m), ..Explanation::default() };
    if composition::species(&m).is_some() {
        return Ok(by(("retained or compositional", "P-12.2, IR-5")));
    }
    if coordination::report(service, graph, &m, cancel)?.is_some() {
        return Ok(by(("additive", "IR-7, IR-9")));
    }
    let Ok((letters, _)) = configurations(service, graph, &m, cancel)? else {
        return Ok(Explanation { note: given.why, ..by(("", "")) });
    };
    if saccharide::name(&m, &layout(graph, &m), &letters).is_some() {
        return Ok(by(("carbohydrate", "P-102")));
    }
    let Ok(built) = systematic::explained(&m, letters, &|| cancel.is_cancelled()) else {
        return Ok(Explanation { note: given.why, ..by(("", "")) });
    };
    if name.as_ref() != Some(&built.text) {
        return Ok(Explanation { note: given.why, ..by(("", "")) });
    }
    let ids = |atoms: &[usize]| atoms.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>();
    let sieve = |one: &Stage| Sieve {
        reference: one.reference,
        reason: one.told,
        considered: one.before,
        kept: one.after,
        discarded: one.out.iter().map(|atoms| ids(atoms)).collect(),
    };
    let loser = |one: &systematic::Rival| Loser {
        name: one.text.clone(),
        parent: ids(&one.parent),
        reference: one.reference,
        reason: one.told,
    };
    Ok(Explanation {
        parents: built.decision.stages.iter().map(sieve).collect(),
        parent: ids(&built.decision.parent),
        rivals: built.decision.rivals.iter().map(loser).collect(),
        ..by(built.decision.method.told())
    })
}

/// Los grupos del dibujo, por el orden de su clase (P-41).
fn groups(m: &Molecule) -> Vec<Group> {
    let found = find(m);
    let senior: BTreeMap<usize, Function> =
        principal(&found).iter().map(|one| (one.center, one.function)).collect();
    let mut all: Vec<Group> = found
        .iter()
        .map(|one| Group {
            function: format!("{:?}", one.function),
            class: one.function.class().number,
            within: one.function.class().within,
            center: m.atom_id(one.center),
            principal: senior.get(&one.center) == Some(&one.function),
        })
        .collect();
    all.sort_by_key(|one| (one.class, one.within, one.center));
    all
}
