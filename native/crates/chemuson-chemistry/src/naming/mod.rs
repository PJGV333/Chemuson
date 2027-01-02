//! Nombres sistemáticos.
//!
//! La puerta es [`describe`]: nombra con el motor de [`systematic`], que mira la molécula entera con
//! las prioridades del CPE, y sólo da por bueno el nombre que la cuenta átomo por átomo. [`name`] es
//! lo mismo para quien sólo quiere el nombre, y contesta `None` si no hay uno completo.
//!
//! El motor antiguo (`chemname` en Python), que buscaba el grupo dentro de una cadena ya elegida,
//! queda para dos cosas: [`legacy_name`], que reproduce lo que daba Python, y el nombre **parcial**
//! que acompaña al diagnóstico cuando el motor de verdad no llega.

mod composition;
mod coordination;
mod cyclic;
pub mod explain;
mod linear;
mod pyrene;
mod render;
mod saccharide;
mod spans;
mod special;
mod substituents;
mod systematic;
mod urea;
mod view;

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Duration;

use chemuson_cpe::graph::Bond as Link;
use chemuson_cpe::stereo::{Assignment, Settled, Verdict};
use chemuson_cpe::Molecule;
use chemuson_document::perception::{layout, structural};
use chemuson_document::stereo::is_directional;
use chemuson_document::{relation, AtomId, MolGraph, Relation};
use serde_json::json;

use crate::client::{Cancel, Fault, Service};
use crate::prepare::payload;
use crate::{abbreviations, stereo};
use composition::Component;
pub use composition::Together;
pub use coordination::roman;
pub use spans::Span;
pub use systematic::reading::Reading;
use systematic::{Gap, Site};
use view::{Named, Rings, Set, View};

/// Lo que se mira como mucho. No es lo que frena a una molécula difícil —eso es el trabajo contado de
/// [`systematic`]—, sino el punto en que un dibujo ya no es una molécula que nadie vaya a nombrar.
pub const REACH: usize = 4000;
/// A partir de aquí se nombra en un hilo con su propia pila: las cadenas y las ramas se recorren
/// bajando, y un polímero de mil átomos no cabe en la de un hilo corriente.
const DEEP: usize = 100;
const LIMIT_TIME: Duration = Duration::from_secs(8);

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Name {
    pub text: String,
    /// Lo que el nombre no cuenta de la molécula. Un nombre completo no se deja nada.
    pub omits: Vec<&'static str>,
    /// Qué número tiene cada átomo *en el nombre*: los localizadores del
    /// progenitor. Vacío cuando el nombre no viene de numerar nada, como los
    /// retenidos o los azúcares reconocidos por plantilla.
    pub locants: BTreeMap<AtomId, String>,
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

/// Qué se pudo hacer con una estructura.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    /// El nombre dice toda la molécula: cada átomo, enlace, carga, isótopo y configuración.
    Complete,
    /// Hay un nombre, pero se deja algo. Sólo vale como diagnóstico.
    Partial,
    /// El motor no sabe nombrar algo de lo que hay.
    Unsupported,
    /// El dibujo no dice una sola cosa, o dos motores leen cosas distintas en él.
    Ambiguous,
    /// Se acabó el trabajo permitido. Es un límite del programa, no de la molécula.
    ResourceLimit,
    /// El nombre construido cuenta otra molécula: es un error del motor, y no se enseña ni a medias.
    Failed,
}

impl Status {
    /// Cómo se escribe fuera, en la línea de órdenes.
    pub fn name(self) -> &'static str {
        match self {
            Status::Complete => "complete",
            Status::Partial => "partial",
            Status::Unsupported => "unsupported",
            Status::Ambiguous => "ambiguous",
            Status::ResourceLimit => "resource-limit",
            Status::Failed => "failed",
        }
    }
}

/// Lo que se dice cuando no hay nombre completo.
pub const NO_NAME: &str = "No se pudo generar un nombre sistemático completo para esta estructura";

/// Un trozo del nombre, con la numeración propia de ese trozo y lo que lleva dentro. Es la numeración
/// jerárquica: la del progenitor es la de la raíz, y cada sustituyente trae la suya.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Part {
    pub text: String,
    /// El localizador que ocupa en el trozo que lo lleva.
    pub at: String,
    pub atoms: Vec<(AtomId, String)>,
    /// Todos los átomos de los que habla, con los de los trozos que lleva: el nitrógeno de «amino» no
    /// tiene número y es suyo.
    pub covers: BTreeSet<AtomId>,
    pub parts: Vec<Part>,
}

/// Qué se sabe de si el nombre es **el preferido** de la IUPAC. No dice nada de si describe la
/// estructura: eso es [`Status::Complete`], que se comprueba átomo por átomo. Un nombre puede contar la
/// molécula entera y no ser el que la norma prefiere.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Preference {
    /// Sale de las reglas de preferencia, sin ningún atajo que se sepa. No es un certificado: con los
    /// ejemplos del Libro Azul acierta el texto exacto unas seis de cada siete veces.
    ByRules,
    /// La norma no tiene todavía uno para esto, o aquí no se decide.
    Pending,
    /// Se sabe que la norma prefiere otro: es un nombre general correcto.
    General,
}

impl Preference {
    /// Cómo se escribe fuera, en la línea de órdenes.
    pub fn name(self) -> &'static str {
        match self {
            Preference::ByRules => "by-rules",
            Preference::Pending => "pending",
            Preference::General => "general",
        }
    }
}

/// Cuánto de la molécula cuenta el nombre.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Coverage {
    pub atoms: usize,
    pub covered_atoms: usize,
    pub bonds: usize,
    pub covered_bonds: usize,
    /// Los átomos en los que el nombre y la molécula no dicen lo mismo.
    pub wrong: Vec<AtomId>,
}

/// Todo lo que el motor sabe del nombre de una estructura.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Report {
    pub status: Status,
    /// Sólo si [`Status::Complete`]: lo que se puede copiar, escribir y numerar.
    pub name: Option<Name>,
    /// Un nombre que **no** describe la molécula entera, con lo que se deja. Es para diagnóstico.
    pub partial: Option<Name>,
    /// Por qué no hay nombre completo.
    pub why: Option<String>,
    /// Si además es el preferido.
    pub preference: Preference,
    pub coverage: Option<Coverage>,
    /// Los átomos del grupo característico principal.
    pub principal: Vec<AtomId>,
    /// Cómo se compone.
    pub parts: Option<Part>,
    /// Lo que se leyó en el texto ya escrito, si se releyó.
    pub reading: Option<Reading>,
}

impl Report {
    fn without(status: Status, why: impl Into<String>) -> Report {
        Report {
            status,
            name: None,
            partial: None,
            why: Some(why.into()),
            preference: Preference::ByRules,
            coverage: None,
            principal: Vec::new(),
            parts: None,
            reading: None,
        }
    }

    /// Un nombre reconocido por la identidad de la molécula, que ya la dice entera.
    fn retained(text: &str) -> Report {
        let name = Name { text: text.into(), omits: Vec::new(), locants: BTreeMap::new() };
        Report {
            status: Status::Complete,
            name: Some(name),
            why: None,
            ..Report::without(Status::Complete, "")
        }
    }
}

/// Relee `text` como si fuera el nombre de esta molécula, con la segunda comprobación y nada más: qué
/// dice, y si sus localizadores son los del nombre que se construyó. Es para medir qué se detecta.
pub fn reread(
    service: &Service,
    graph: &MolGraph,
    text: &str,
    cancel: &Cancel,
) -> Result<Option<(Reading, Vec<String>)>, Fault> {
    let Some(m) = spelled(graph) else { return Ok(None) };
    let Ok((letters, _)) = configurations(service, graph, &m, cancel)? else { return Ok(None) };
    let reading = systematic::reading::read_back(&m, text, &letters);
    let Ok(built) = systematic::build(&m, letters, &|| cancel.is_cancelled()) else { return Ok(None) };
    let root = systematic::Part { text: text.into(), ..built.root };
    Ok(Some((reading, systematic::reading::anchors(&m, &root))))
}

/// El nombre de una molécula si la dice **entera**, o `None`. Quien quiera saber por qué no lo hay,
/// que pregunte a [`describe`].
pub fn name(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Option<Name>, Fault> {
    describe(service, graph, cancel).map(|report| report.name)
}

/// Nombra lo que hay dibujado —una molécula, o una sal con lo que la acompaña— y dice hasta dónde se
/// llegó.
pub fn describe(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Report, Fault> {
    describe_as(service, graph, Together::AsDrawn, cancel)
}

/// Lo mismo, con lo que quien pregunta declare sobre las moléculas neutras que hay juntas.
pub fn describe_as(
    service: &Service,
    graph: &MolGraph,
    how: Together,
    cancel: &Cancel,
) -> Result<Report, Fault> {
    if cancel.is_cancelled() {
        return Err(Fault::Cancelled);
    }
    let graph = abbreviations::expand(graph);
    let heavy = graph.atoms().filter(|atom| atom.element != "H").count();
    if heavy == 0 {
        return Ok(Report::without(Status::Unsupported, "no hay ningún átomo que dé nombre"));
    }
    if heavy > REACH {
        let why = format!("tiene {heavy} átomos y el motor mira hasta {REACH}");
        return Ok(Report::without(Status::ResourceLimit, why));
    }
    if heavy <= DEEP {
        return whole(service, &graph, how, cancel);
    }
    std::thread::scope(|scope| {
        let stack = (8 << 20) + heavy * (64 << 10);
        let run = || whole(service, &graph, how, cancel);
        match std::thread::Builder::new().stack_size(stack).spawn_scoped(scope, run) {
            Ok(thread) => thread.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)),
            Err(_) => Ok(Report::without(Status::ResourceLimit, "el sistema no da memoria para nombrarla")),
        }
    })
}

/// Todo el dibujo: una molécula, o varias especies.
/// Una parte del dibujo que se nombra sola, según lo que su autor ha declarado de las piezas.
#[derive(Clone, Debug)]
pub struct Grouped {
    pub kind: Option<relation::Kind>,
    pub atoms: BTreeSet<AtomId>,
    /// Cuántas piezas sueltas tiene.
    pub pieces: usize,
    pub report: Report,
}

impl Grouped {
    /// Lo que conviene saber de lo declarado y no dice el nombre.
    pub fn note(&self, graph: &MolGraph) -> Option<&'static str> {
        let neutral = || self.atoms.iter().filter_map(|id| graph.atom(*id)).all(|atom| atom.charge == 0);
        match self.kind? {
            relation::Kind::Salt if neutral() => Some(
                "Declarada como sal y dibujada sin cargas: el nombre cuenta lo dibujado, sin mover protones.",
            ),
            relation::Kind::Mixture => {
                Some("En una mezcla no se sabe la proporción: cada pieza va por separado.")
            }
            _ => None,
        }
    }
}

/// El nombre de cada parte del dibujo, con lo declarado. Sin declarar nada hay una sola parte, y su nombre
/// es el de [`describe`]. Lo segundo es cuántas declaraciones ya no describen el dibujo y no se han usado.
pub fn describe_related(
    service: &Service,
    graph: &MolGraph,
    relations: &[Relation],
    cancel: &Cancel,
) -> Result<(Vec<Grouped>, usize), Fault> {
    let (groups, stale) = relation::groups(graph, relations);
    let mut out = Vec::new();
    for group in groups {
        let atoms = group.atoms();
        let part = graph.only(&atoms);
        // Una sal dibujada con sus iones ya dice lo que es; neutra, sólo puede decirse lo que hay.
        let ionic = part.atoms().any(|atom| atom.charge != 0);
        let how = match group.kind {
            Some(relation::Kind::Salt) if ionic => Together::AsDrawn,
            Some(kind) if kind.is_one() => Together::Adduct,
            _ => Together::AsDrawn,
        };
        let report = describe_as(service, &part, how, cancel)?;
        out.push(Grouped { kind: group.kind, atoms, pieces: group.pieces.len(), report });
    }
    Ok((out, stale))
}

/// Lo que se puede decir del dibujo entero: el nombre si es una sola cosa, y si no, que son varias.
pub fn overall(groups: &[Grouped]) -> Report {
    if let [one] = groups {
        return one.report.clone();
    }
    let text = |one: &Grouped| match &one.report.name {
        Some(name) => format!("«{}»", name.text),
        None => "una sin nombre".to_owned(),
    };
    let all: Vec<String> = groups.iter().map(text).collect();
    Report::without(
        Status::Unsupported,
        format!("son {} partes, cada una con el suyo: {}", all.len(), all.join("; ")),
    )
}

fn whole(service: &Service, graph: &MolGraph, how: Together, cancel: &Cancel) -> Result<Report, Fault> {
    let components = graph.components();
    if components.len() == 1 {
        return Ok(single(service, graph, cancel)?.report);
    }
    let mut all = Vec::new();
    for atoms in components {
        if cancel.is_cancelled() {
            return Err(Fault::Cancelled);
        }
        let one = single(service, &graph.only(&atoms), cancel)?;
        if one.report.name.is_none() {
            // Lo que se sabe de una no es el nombre de todas: sólo se cuenta por qué falta.
            let why = one.report.why.unwrap_or_default();
            return Ok(Report::without(one.report.status, format!("son varias especies, y una {why}")));
        }
        all.push(one);
    }
    Ok(composition::together(all, how))
}

/// La molécula con los dobles de un anillo marcado como aromático ya repartidos. Un documento antiguo, o
/// uno dibujado con círculos, guarda unos y una marca; el nombre tiene que ser el del mismo anillo
/// dibujado con dobles. Nada si las marcas no se dejan repartir: leerlas como sencillos sería otra.
fn spelled(graph: &MolGraph) -> Option<Molecule> {
    let m = structural(graph);
    if !m.bonds().iter().any(|bond| bond.aromatic) {
        return Some(m);
    }
    if m.kekule().unresolved.contains(&true) {
        return None;
    }
    let bonds = m.bonds().iter().enumerate();
    let bonds = bonds.map(|(at, bond)| Link { order: m.order(at), aromatic: false, ..bond.clone() });
    Some(Molecule::new(m.atoms().to_vec(), bonds.collect(), m.policy()))
}

/// Una sola especie, con lo que hace falta para juntarla con otras.
fn single(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Component, Fault> {
    let Some(m) = spelled(graph) else {
        let why = "contiene un anillo marcado como aromático cuyos dobles no se dejan repartir";
        let report = Report::without(Status::Ambiguous, why);
        return Ok(Component { report, charge: 0, organic: true, rank: (u8::MAX, 0) });
    };
    let charge = m.atoms().iter().map(|atom| atom.charge).sum();
    if let Some(name) = composition::species(&m) {
        let (atoms, bonds) = (m.atom_count(), m.bond_count());
        let report = Report {
            // La tabla pide la composición y la forma exactas: no queda nada sin contar.
            coverage: Some(Coverage {
                atoms,
                covered_atoms: atoms,
                bonds,
                covered_bonds: bonds,
                wrong: Vec::new(),
            }),
            parts: Some(Part {
                text: name.clone(),
                at: String::new(),
                atoms: Vec::new(),
                covers: m.atoms().iter().map(|atom| atom.id).collect(),
                parts: Vec::new(),
            }),
            ..Report::retained(&name)
        };
        return Ok(Component { report, charge, organic: false, rank: (u8::MAX, 0) });
    }
    let first = chemuson_cpe::characteristic::find(&m).iter().map(|one| one.function.class()).min();
    let rank = first.map_or((u8::MAX, 0), |class| (class.number, class.within));
    let organic = m.atoms().iter().any(|atom| atom.z == 6);
    Ok(Component { report: molecule(service, graph, &m, cancel)?, charge, organic, rank })
}

/// El nombre de una sola molécula.
fn molecule(service: &Service, graph: &MolGraph, m: &Molecule, cancel: &Cancel) -> Result<Report, Fault> {
    if let Some(report) = coordination::report(service, graph, m, cancel)? {
        return Ok(report);
    }
    let (letters, untold) = match configurations(service, graph, m, cancel)? {
        Ok(found) => found,
        Err(why) => {
            let partial = partial_name(service, graph, cancel)?;
            return Ok(Report { partial, ..Report::without(Status::Ambiguous, why) });
        }
    };
    if let Some(sugar) = saccharide::name(m, &layout(graph, m), &letters).filter(|_| untold.is_empty()) {
        let atoms: Vec<(AtomId, String)> =
            sugar.numbers.into_iter().map(|(atom, at)| (m.atom_id(atom), at)).collect();
        let locants = atoms.iter().cloned().collect();
        let covers = m.atoms().iter().map(|atom| atom.id).collect();
        let part = Part { text: sugar.text.clone(), at: String::new(), atoms, covers, parts: Vec::new() };
        return Ok(Report {
            name: Some(Name { text: sugar.text, omits: Vec::new(), locants }),
            why: None,
            coverage: Some(covered(&sugar.cover, Vec::new())),
            principal: sugar.principal.iter().map(|atom| m.atom_id(*atom)).collect(),
            parts: Some(part),
            ..Report::without(Status::Complete, "")
        });
    }
    let built = systematic::build(m, letters, &|| cancel.is_cancelled());
    if cancel.is_cancelled() {
        return Err(Fault::Cancelled);
    }
    let built = match built {
        Ok(mut built) => {
            built.cover.gaps.extend(untold.into_iter().map(Gap::Configuration));
            built
        }
        Err(systematic::Refusal::Limit) => {
            return Ok(Report::without(Status::ResourceLimit, "se acabó el trabajo permitido"));
        }
        Err(systematic::Refusal::Unsupported(what)) => {
            let partial = partial_name(service, graph, cancel)?;
            let why = format!("contiene {what}");
            return Ok(Report { partial, ..Report::without(Status::Unsupported, why) });
        }
    };
    Ok(reported(m, built))
}

/// Un carbeno, un «Si» suelto o un boro con dos enlaces: ningún nombre de los que se escriben aquí
/// cuenta que falta algo.
fn unfilled(m: &Molecule, atom: usize) -> bool {
    let expected = match m.atom(atom).z {
        5 | 7 | 15 => 3,
        6 | 14 => 4,
        8 | 16 => 2,
        _ => return false,
    };
    m.atom(atom).charge == 0 && m.order_sum(atom) + m.implicit_hydrogens(atom) < expected
}

fn reported(m: &Molecule, built: systematic::Built) -> Report {
    let counted = built.cover.complete();
    let reading = match built.misplaced.first() {
        Some(why) => Reading::Differs(why.clone()),
        None => built.reading,
    };
    // Un texto que no dice lo que el programa cree haber dicho no es un nombre, aunque la cuenta cuadre.
    let misread = match &reading {
        Reading::Differs(why) if counted => Some(format!("al releer el nombre escrito, {why}")),
        _ => None,
    };
    let complete = counted && misread.is_none();
    let locants: BTreeMap<AtomId, String> =
        built.root.atoms.iter().map(|(atom, at)| (m.atom_id(*atom), at.clone())).collect();
    let mut wrong: Vec<AtomId> = built.cover.gaps.iter().flat_map(|gap| gap_atoms(m, gap)).collect();
    wrong.sort_unstable();
    wrong.dedup();
    let omits = if complete { Vec::new() } else { gaps_told(&built.cover.gaps) };
    let name = Name { text: built.text, omits, locants };
    // Dejarse una carga o un isótopo es quedarse corto; contar otros átomos es equivocarse.
    let short =
        |gap: &Gap| matches!(gap, Gap::Charge(_) | Gap::Isotope(_) | Gap::Radical(_) | Gap::Configuration(_));
    let (status, why, name, partial) = if complete {
        (Status::Complete, None, Some(name), None)
    } else if misread.is_some() {
        (Status::Partial, misread, None, Some(name))
    } else if (0..m.atom_count()).any(|atom| unfilled(m, atom)) {
        let why = "contiene un átomo con menos enlaces de los que pide su valencia";
        (Status::Unsupported, Some(why.into()), None, None)
    } else if built.cover.gaps.iter().all(short) {
        let why = format!("el nombre no cuenta {}", name.omits.join(", "));
        (Status::Partial, Some(why), None, Some(name))
    } else {
        (Status::Failed, Some("el nombre construido no es el de esta molécula".into()), None, None)
    };
    Report {
        status,
        name,
        partial,
        why,
        preference: if built.alternative || built.unsaid_acid {
            Preference::General
        } else {
            Preference::ByRules
        },
        coverage: Some(covered(&built.cover, wrong)),
        principal: built.decision.centers.iter().map(|atom| m.atom_id(*atom)).collect(),
        parts: Some(identified(m, &built.root)),
        reading: Some(reading),
    }
}

fn covered(cover: &systematic::Cover, wrong: Vec<AtomId>) -> Coverage {
    Coverage {
        atoms: cover.atoms,
        covered_atoms: cover.covered_atoms,
        bonds: cover.bonds,
        covered_bonds: cover.covered_bonds,
        wrong,
    }
}

fn identified(m: &Molecule, part: &systematic::Part) -> Part {
    Part {
        text: part.text.clone(),
        at: part.at.clone(),
        atoms: part.atoms.iter().map(|(atom, at)| (m.atom_id(*atom), at.clone())).collect(),
        covers: part.covers.iter().map(|atom| m.atom_id(*atom)).collect(),
        parts: part.parts.iter().map(|one| identified(m, one)).collect(),
    }
}

fn gap_atoms(m: &Molecule, gap: &Gap) -> Vec<AtomId> {
    let atoms = match *gap {
        Gap::MissingAtom(a)
        | Gap::RepeatedAtom(a)
        | Gap::Element(a)
        | Gap::Charge(a)
        | Gap::Isotope(a)
        | Gap::Hydrogens(a)
        | Gap::Radical(a) => vec![a],
        Gap::MissingBond(b) | Gap::BondOrder(b) => vec![m.ends(b).0, m.ends(b).1],
        Gap::InventedBond(a, b) => vec![a, b],
        Gap::Configuration(site) | Gap::InventedConfiguration(site) => match site {
            Site::Atom(a) => vec![a],
            Site::Bond(b) => vec![m.ends(b).0, m.ends(b).1],
            Site::Axis(_) => Vec::new(),
        },
    };
    atoms.into_iter().map(|atom| m.atom_id(atom)).collect()
}

fn gaps_told(gaps: &[Gap]) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = Vec::new();
    for gap in gaps {
        let told = match gap {
            Gap::Charge(_) => "la carga",
            Gap::Isotope(_) => "los isótopos",
            Gap::Radical(_) => "los electrones desapareados",
            Gap::Configuration(_) | Gap::InventedConfiguration(_) => "toda la configuración R/S o E/Z",
            _ => "todos los átomos y enlaces",
        };
        if !out.contains(&told) {
            out.push(told);
        }
    }
    out
}

/// El descriptor de cada sitio, y los sitios dibujados que se quedan sin él.
type Declared = (BTreeMap<Site, String>, Vec<Site>);

/// Los descriptores que el documento declara, o por qué no se pueden decir.
///
/// Van aparte los sitios dibujados de los que ningún descriptor cuenta lo que el dibujo dice: el nombre
/// sale parcial y lo avisa.
///
/// Los asigna el CPE y los contrasta RDKit, que es la referencia de producción. Si no coinciden, el
/// nombre no elige: dice que la estructura es ambigua para él.
fn configurations(
    service: &Service,
    graph: &MolGraph,
    m: &Molecule,
    cancel: &Cancel,
) -> Result<Result<Declared, String>, Fault> {
    let layout = layout(graph, m);
    let assigned = chemuson_cpe::stereo::assign(m, &layout, 0);
    // Donde el dibujo no declara nada no hay nada que decir, aunque no se sepa si podría haberlo.
    let silent = |one: &Assignment| match one.verdict() {
        Verdict::Undeclared | Verdict::NotStereogenic => true,
        Verdict::Incomplete | Verdict::Unsupported | Verdict::OutOfBudget => {
            match (one.site.bond, one.site.chain) {
                (Some(bond), _) => layout.bonds[bond].is_err(),
                (None, Some(chain)) => layout.chains[chain].seen.is_err(),
                (None, None) => layout.centres[one.site.atom].is_err(),
            }
        }
        _ => false,
    };
    // Un nitrógeno de aziridina no se invierte, y el CPE no lo mira: si está dibujado, se avisa.
    let held = |atom: usize| {
        let near: Vec<usize> = m.neighbors(atom).iter().map(|next| next.atom).collect();
        let tied = |a: &usize| near.iter().any(|b| m.bond_between(*a, *b).is_some());
        let plain = m.atom(atom).z == 7 && m.atom(atom).charge == 0 && near.len() == 3;
        plain && near.iter().any(tied) && !assigned.iter().any(|one| one.site.atom == atom)
    };
    let mut untold: Vec<Site> = (0..m.atom_count())
        .filter(|atom| {
            let id = m.atom_id(*atom);
            let wedge = |bond: &chemuson_document::Bond| is_directional(bond) && bond.a1_id == id;
            held(*atom) && graph.bonds_of(id).any(wedge)
        })
        .map(Site::Atom)
        .collect();
    if assigned.iter().all(&silent) {
        return Ok(Ok((BTreeMap::new(), untold)));
    }
    let drawn = stereo::derive(service, graph, cancel)?;
    let mut letters = BTreeMap::new();
    for one in assigned.iter().filter(|one| !silent(one)) {
        let (site, reference) = match (one.site.bond, one.site.chain) {
            (Some(bond), _) => (Site::Bond(bond), drawn.ez.get(&m.bond_id(bond))),
            (None, Some(chain)) => (Site::Axis(chain), None),
            (None, None) => (Site::Atom(one.site.atom), drawn.cip.get(&m.atom_id(one.site.atom))),
        };
        let element = &m.atom(one.site.atom).element;
        // Está dibujado y depende de otro que no: lo que diga la referencia tampoco vale, que lo que falta lo
        // cuenta como si no fuera nada.
        if one.verdict() == Verdict::Incomplete {
            match chemuson_cpe::stereo::settled(m, &layout, one) {
                Settled::Always(letter) => _ = letters.insert(site, letter.to_owned()),
                Settled::Nothing => {}
                Settled::Partly | Settled::Unknown => untold.push(site),
            }
            continue;
        }
        match (one.letter(), reference) {
            (Some(letter), Some(other)) if !letter.eq_ignore_ascii_case(other) => {
                return Ok(Err(format!(
                    "los dos motores no leen la misma configuración en un {element}: {letter} y {other}"
                )));
            }
            (Some(letter), _) => _ = letters.insert(site, letter.to_owned()),
            (None, Some(other)) => _ = letters.insert(site, other.clone()),
            (None, None) => {
                let why = one.why.unwrap_or("no se pudo decidir");
                return Ok(Err(format!("no se pudo leer una configuración dibujada: {why}")));
            }
        }
    }
    Ok(Ok((letters, untold)))
}

/// Lo que daba el motor de cadena y anillo sueltos: ya no nombra nada, sólo orienta.
fn partial_name(service: &Service, graph: &MolGraph, cancel: &Cancel) -> Result<Option<Name>, Fault> {
    let view = View::new(graph, false);
    let fault = RefCell::new(None);
    let ask = |chain: &[AtomId]| {
        descriptors(service, graph, chain, cancel).unwrap_or_else(|error| {
            fault.replace(Some(error));
            Vec::new()
        })
    };
    let Ok(text) = (Engine { view: &view, ask: &ask }).name() else { return Ok(None) };
    if let Some(error) = fault.take() {
        return Err(error);
    }
    let mut omits = omitted(&view, &text, &stereo::derive(service, graph, cancel)?);
    if omits.is_empty() {
        omits.push("algo que el motor no ha podido comprobar");
    }
    let locants = view.numbering().into_iter().map(|(id, at)| (id, at.to_string())).collect();
    Ok(Some(Name { text, omits, locants }))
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
    let isotopes = || view.atoms().filter_map(|atom| view.isotope(atom));
    let unwritten = |mass: i32| mass > 3 && !text.contains(&mass.to_string());
    if isotopes().count() > text.matches(['(', 'd', 't']).count() || isotopes().any(unwritten) {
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
