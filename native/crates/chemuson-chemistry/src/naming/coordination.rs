//! Complejos de un metal, o de dos iguales con lo mismo alrededor (Red Book 2005, IR-9.2 e IR-10.2), sobre la
//! percepción de [`chemuson_cpe::coordination`].
//!
//! Cada ligando se nombra como lo que es sin el metal —un anión o una molécula— y se le cambia el final
//! (IR-9.2.2.3); el que se une por un carbono, como sustituyente (IR-10.2.2), y el que se une por átomos
//! seguidos lleva su hapticidad (IR-10.2.5.1). Se nombra la constitución. La geometría no: un dibujo plano, o
//! el que coloca el programa desde un SMILES, no dice si un complejo es *cis*.
//!
//! [`name`] es lo que daba la versión en Python, con su ortografía de entonces, y sólo sirve para compararse
//! con ella.

use std::collections::BTreeMap;

use chemuson_cpe::coordination::{leaving, spheres, Ligand as Bound, Sphere};
use chemuson_cpe::graph::Link;
use chemuson_cpe::symmetry::{Same, Symmetry};
use chemuson_cpe::Molecule;
use chemuson_document::graph::AUTOMATIC;
use chemuson_document::{Atom, AtomId, Bond, BondStereo, BondStyle, MolGraph};

use super::composition;
use super::substituents::halogen;
use super::systematic::words::{alphabetical, number, times_complex};
use super::systematic::{self, Refusal, Site};
use super::view::{Set, View};
use super::{
    configurations, describe, identified, spelled, Cancel, Coverage, Fault, Part, Preference, Report,
    Service, Status,
};

struct Ligand {
    name: &'static str,
    charge: i32,
    atoms: Set,
    anchor: AtomId,
}

fn metal_name(element: &str) -> Option<&'static str> {
    Some(match element {
        "Fe" => "iron",
        "Ni" => "nickel",
        "Co" => "cobalt",
        "Cu" => "copper",
        "Zn" => "zinc",
        "Pt" => "platinum",
        "Pd" => "palladium",
        "Ag" => "silver",
        "Au" => "gold",
        _ => return None,
    })
}

pub fn name(view: &View) -> Option<String> {
    let metals: Vec<AtomId> = view.atoms().filter(|a| metal_name(view.element(*a)).is_some()).collect();
    let [metal] = metals.as_slice() else { return None };
    let metal = *metal;
    let mut ligands = cyclopentadienyls(view, metal);
    let mut used: Set = ligands.iter().flat_map(|ligand| ligand.atoms.iter().copied()).collect();
    for next in view.heavy(metal) {
        let atoms = without_metal(view, next, metal);
        if !atoms.is_disjoint(&used) {
            continue;
        }
        used.extend(&atoms);
        ligands.push(classify(view, metal, next, atoms)?);
    }
    // Un ciclopentadienilo con algo puesto no es un ciclopentadienilo.
    let counted: usize = ligands.iter().map(|ligand| ligand.atoms.len()).sum();
    if ligands.is_empty()
        || (!view.legacy && counted + 1 != view.atoms().filter(|atom| !view.is(*atom, "H")).count())
    {
        return None;
    }
    let mut groups: BTreeMap<&str, Vec<AtomId>> = BTreeMap::new();
    for ligand in &ligands {
        groups.entry(ligand.name).or_default().push(ligand.anchor);
    }
    let mut text = String::new();
    for (name, anchors) in &groups {
        let is_complex = name.contains('η');
        let count = anchors.len();
        let word = match (count, is_complex) {
            (1, _) => "",
            (2..=6, false) => ["di", "tri", "tetra", "penta", "hexa"][count - 2],
            (2..=6, true) => ["bis", "tris", "tetrakis", "pentakis", "hexakis"][count - 2],
            _ => return None,
        };
        text += &if is_complex && count > 1 { format!("{word}({name})") } else { format!("{word}{name}") };
    }
    let mut prefix = "";
    if ligands.len() == 4 {
        // La primera pareja según el orden en que aparecen los ligandos.
        let twin = ligands.iter().find(|ligand| groups[ligand.name].len() == 2);
        if let Some(pair) = twin.map(|ligand| &groups[ligand.name]) {
            prefix = if angle(view, metal, pair[0], pair[1]) >= 150.0 { "trans-" } else { "cis-" };
        }
    }
    let state = view.charge(metal) - ligands.iter().map(|ligand| ligand.charge).sum::<i32>();
    Some(format!("{prefix}{text}{}({})", metal_name(view.element(metal))?, roman(state)))
}

fn without_metal(view: &View, start: AtomId, metal: AtomId) -> Set {
    let mut visited = Set::new();
    let mut stack = vec![start];
    while let Some(atom) = stack.pop() {
        if atom != metal && visited.insert(atom) {
            stack.extend(view.heavy(atom));
        }
    }
    visited
}

fn classify(view: &View, metal: AtomId, anchor: AtomId, atoms: Set) -> Option<Ligand> {
    let others: Vec<AtomId> = atoms.iter().copied().filter(|atom| *atom != anchor).collect();
    let (name, charge) = match (view.element(anchor), others.as_slice()) {
        (element, []) => match (halogen(element), element) {
            (Some(name), _) => (name, -1),
            (_, "N") if view.heavy(anchor) == [metal] && view.hydrogens(anchor) >= 3 => ("ammine", 0),
            (_, "O") if view.heavy(anchor) == [metal] && view.hydrogens(anchor) >= 2 => ("aqua", 0),
            _ => return None,
        },
        ("C", [other]) => match (view.element(*other), view.order(anchor, *other)) {
            ("O", 2 | 3) => ("carbonyl", 0),
            ("N", 3) => ("cyano", -1),
            _ => return None,
        },
        _ => return None,
    };
    Some(Ligand { name, charge, atoms, anchor })
}

fn cyclopentadienyls(view: &View, metal: AtomId) -> Vec<Ligand> {
    let carbons: Set = view.neighbors(metal).iter().copied().filter(|n| view.is(*n, "C")).collect();
    let around = |atom: AtomId| -> Vec<AtomId> {
        view.inside(atom, &carbons).into_iter().filter(|n| view.is_aromatic(atom, *n)).collect()
    };
    let mut seen = Set::new();
    let mut found = Vec::new();
    for &atom in &carbons {
        let mut ring = Set::new();
        let mut stack = vec![atom];
        while let Some(current) = stack.pop() {
            if seen.insert(current) {
                ring.insert(current);
                stack.extend(around(current));
            }
        }
        if ring.len() == 5 && ring.iter().all(|a| around(*a).len() == 2) {
            found.push(Ligand { name: "η5-cyclopentadienyl", charge: -1, atoms: ring, anchor: atom });
        }
    }
    found
}

fn angle(view: &View, center: AtomId, a: AtomId, b: AtomId) -> f64 {
    let place = |id| view.graph.atom(id).map_or((0.0, 0.0), |atom| (atom.x, atom.y));
    let (o, p, q) = (place(center), place(a), place(b));
    let (u, v) = ((p.0 - o.0, p.1 - o.1), (q.0 - o.0, q.1 - o.1));
    let size = u.0.hypot(u.1) * v.0.hypot(v.1);
    if size <= 1e-9 {
        return 0.0;
    }
    ((u.0 * v.0 + u.1 * v.1) / size).clamp(-1.0, 1.0).acos().to_degrees()
}

/// El número de oxidación, con el signo delante y el cero en arábigo (IR-9.2.2.4).
pub fn roman(value: i32) -> String {
    const TABLE: [(i32, &str); 5] = [(10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")];
    if value == 0 {
        return "0".into();
    }
    let mut left = value.abs();
    let mut text = String::from(if value < 0 { "-" } else { "" });
    for (size, letters) in TABLE {
        while left >= size {
            text += letters;
            left -= size;
        }
    }
    text
}

/// Los que cambian de raíz al ser parte de un anión: «ferrato», «cuprato». Los demás pierden «-um» o «-ium».
const ROOTS: [(&str, &str); 9] = [
    ("iron", "ferrate"),
    ("copper", "cuprate"),
    ("silver", "argentate"),
    ("gold", "aurate"),
    ("manganese", "manganate"),
    ("molybdenum", "molybdate"),
    ("tungsten", "tungstate"),
    ("mercury", "mercurate"),
    ("cobalt", "cobaltate"),
];

/// El nombre del metal de una entidad aniónica.
fn anionic(metal: &str) -> String {
    if let Some((_, text)) = ROOTS.iter().find(|one| one.0 == metal) {
        return (*text).to_owned();
    }
    let stem = metal.strip_suffix("ium").or(metal.strip_suffix("um")).unwrap_or(metal);
    format!("{stem}ate")
}

/// Cómo se cita un ligando entre los demás (IR-9.2.2.3).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Cited {
    /// «Diclorido».
    Plain,
    /// Un grupo corriente, «dimetil», que solo y entre otros se confundiría con parte del siguiente:
    /// «triclorido(metil)titanio».
    Group,
    /// «Bis(piridina)».
    Enclosed,
}

/// Un ligando ya escrito.
struct Written {
    text: String,
    cited: Cited,
    /// Si se une como los de un organometálico, a los que no se les da estado de oxidación (IR-10.2.1.4).
    organic: bool,
}

impl Written {
    fn plain(text: &str) -> Written {
        Written { text: text.to_owned(), cited: Cited::Plain, organic: false }
    }

    fn enclosed(text: impl Into<String>) -> Written {
        Written { text: text.into(), cited: Cited::Enclosed, organic: false }
    }
}

/// Lo que pasa al nombrar un ligando: su nombre, por qué no lo tiene, o que se canceló.
type Told<T> = Result<Result<T, String>, Fault>;

/// Saca lo escrito, o sale con el motivo.
macro_rules! told {
    ($made:expr) => {
        match $made? {
            Ok(made) => made,
            Err(why) => return Ok(Err(why)),
        }
    };
}

const NEIGHBOURS: &str =
    "se une a él por varios átomos seguidos de un ligando de una manera que no se sabe decir";

const UNSETTLED: &str = "la configuración de un ligando no se lee igual unido al metal que suelto";

/// Lo que hace falta para nombrar los ligandos de una estructura.
struct Namer<'a> {
    service: &'a Service,
    graph: &'a MolGraph,
    m: &'a Molecule,
    cancel: &'a Cancel,
}

/// Si es un complejo, su nombre, o por qué no lo tiene. Nada si no hay ningún metal de transición enlazado.
pub fn report(
    service: &Service,
    graph: &MolGraph,
    m: &Molecule,
    cancel: &Cancel,
) -> Result<Option<Report>, Fault> {
    let all = spheres(m);
    if all.is_empty() {
        return Ok(None);
    }
    let refused = |why: &str| Report::without(Status::Unsupported, format!("es un complejo y {why}"));
    let odd = |one: &Sphere| {
        let metal = m.atom(one.metal);
        metal.isotope.is_some() || metal.radical || metal.hydrogens > 0
    };
    if all.iter().any(odd) {
        return Ok(Some(refused("el metal lleva un isótopo, un radical o hidrógenos sin dibujar")));
    }
    let wedged = |one: &Sphere| {
        graph
            .bonds_of(m.atom_id(one.metal))
            .any(|bond| matches!(bond.stereo, BondStereo::Up | BondStereo::Down))
    };
    if all.iter().any(wedged) {
        return Ok(Some(refused("la configuración dibujada en el metal no se sabe escribir todavía")));
    }
    let namer = Namer { service, graph, m, cancel };
    let made = match &all[..] {
        [one] if one.metals.is_empty() => namer.single(one)?,
        [one, two] => namer.pair(one, two)?,
        _ => Err("tiene más de dos metales".into()),
    };
    let (text, parts) = match made {
        Ok(made) => made,
        Err(why) => return Ok(Some(refused(&why))),
    };
    let (atoms, bonds) = (m.atom_count(), m.bond_count());
    let covers = m.atoms().iter().map(|atom| atom.id).collect();
    Ok(Some(Report {
        // Cada ligando está contado por su propio nombre, y sus uniones por las kappas.
        coverage: Some(Coverage {
            atoms,
            covered_atoms: atoms,
            bonds,
            covered_bonds: bonds,
            wrong: Vec::new(),
        }),
        parts: Some(Part { text: text.clone(), at: String::new(), atoms: Vec::new(), covers, parts }),
        // Para la química inorgánica la IUPAC no fija todavía nombres preferidos (P-10, IR-1).
        preference: Preference::Pending,
        ..Report::retained(&text)
    }))
}

/// Los ligandos en orden alfabético, con cuántos hay de cada uno (IR-9.2.2.1, IR-9.2.2.2).
fn listed(all: &[Written]) -> String {
    // Entre dos que se leen igual, antes el que no lleva kappa: «(η^{5}-ciclopentadienil)(ciclopenta…-κC^{1})».
    let mut groups: BTreeMap<(String, bool, &str), (usize, Cited)> = BTreeMap::new();
    for one in all {
        let key = (alphabetical(&one.text), one.text.contains('κ'), one.text.as_str());
        groups.entry(key).or_insert((0, one.cited)).0 += 1;
    }
    let order: Vec<(&str, usize, Cited)> =
        groups.into_iter().map(|((_, _, text), (count, cited))| (text, count, cited)).collect();
    let mut out = String::new();
    for (at, (text, count, cited)) in order.iter().enumerate() {
        // «Acetil(metil)bis(…)», pero «pentaammina(etil)osmio» y «(etil)hidrido…».
        let apart = order.get(at + 1).is_none_or(|next| next.2 != Cited::Plain);
        out += &match (cited, count) {
            (Cited::Enclosed, _) => composition::enclosing(text, *count),
            (Cited::Group, 1) if order.len() > 1 && (at > 0 || !apart) => composition::enclosing(text, 1),
            (_, 1) => (*text).to_owned(),
            _ => format!("{}{text}", number(*count)),
        };
    }
    out
}

/// «(2+)», o nada en una entidad neutra.
fn charged(total: i32) -> String {
    match total {
        0 => String::new(),
        _ => format!("({}{})", total.abs(), if total > 0 { '+' } else { '-' }),
    }
}

/// El ligando suelto, con la carga con la que se va y los hidrógenos que tiene.
fn loose(graph: &MolGraph, m: &Molecule, ligand: &Bound) -> MolGraph {
    let ids = ligand.atoms.iter().map(|atom| m.atom_id(*atom)).collect();
    let mut out = graph.only(&ids);
    for (atom, by) in &ligand.shifts {
        leave(&mut out, m, *atom, *by);
    }
    out
}

/// Deja a un donante como se queda sin el metal.
fn leave(graph: &mut MolGraph, m: &Molecule, atom: usize, by: i32) {
    if let Some(seen) = graph.atom(m.atom_id(atom)).cloned() {
        let held = m.atom(atom).hydrogens.max(0);
        graph.put_atom(Atom {
            charge: seen.charge + by,
            explicit_h: Some(held),
            no_implicit: true,
            radical_electrons: 0,
            ..seen
        });
    }
}

/// «N^{2}», «N'», «S»: el símbolo de un donante con el localizador que tiene (IR-9.2.4.2).
fn symbol(kind: &str, at: &str) -> String {
    let own = if kind == "N" { at.strip_prefix('N').unwrap_or(at) } else { at };
    let place = own.trim_start_matches('\'');
    let primes = &own[..own.len() - place.len()];
    match place {
        "" => format!("{kind}{primes}"),
        _ => format!("{kind}{primes}^{{{place}}}"),
    }
}

/// Un localizador, para ordenar: «3» antes que «3a» y que «4».
fn rank(at: &str) -> (usize, String) {
    let digits = at.len() - at.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    (at[..digits].parse().unwrap_or(0), at[digits..].to_owned())
}

/// «1–3,3a,7a»: los seguidos, del primero al último (IR-10.2.5.1).
fn ranged(places: &[String]) -> String {
    let plain: Vec<Option<usize>> = places.iter().map(|at| at.parse().ok()).collect();
    let mut out: Vec<String> = Vec::new();
    let mut at = 0;
    while at < places.len() {
        let follows = |next: usize| matches!((plain[at], plain.get(next)), (Some(a), Some(Some(b))) if *b == a + next - at);
        let mut end = at;
        while follows(end + 1) {
            end += 1;
        }
        if end >= at + 2 {
            out.push(format!("{}–{}", places[at], places[end]));
            at = end + 1;
        } else {
            out.push(places[at].clone());
            at += 1;
        }
    }
    out.join(",")
}

/// Los conjuntos de `among` que la simetría no distingue de `chosen`, él incluido. En una molécula simétrica hay
/// varios, y cuál se nombra no puede depender de cómo se dibujó. Nada si son demasiados para mirarlos.
fn images(symmetry: &mut Symmetry, among: &[usize], chosen: &[usize]) -> Option<Vec<Vec<usize>>> {
    /// Cuántos conjuntos se prueban, como mucho.
    const TRIES: usize = 4_096;
    let kinds = symmetry.orbits();
    let of = |atom: usize| kinds.of_atom[atom];
    let sorted = |set: &[usize]| -> Vec<usize> {
        let mut all: Vec<usize> = set.iter().map(|atom| of(*atom)).collect();
        all.sort_unstable();
        all
    };
    let wanted = sorted(chosen);
    let mut alike: Vec<usize> = among.iter().copied().filter(|atom| wanted.contains(&of(*atom))).collect();
    alike.sort_unstable();
    alike.dedup();
    let (n, size) = (alike.len(), chosen.len());
    if size == 0 || n < size {
        return None;
    }
    let mut out = vec![chosen.to_vec()];
    let mut index: Vec<usize> = (0..size).collect();
    let mut tried = 0;
    loop {
        tried += 1;
        if tried > TRIES {
            return None;
        }
        let set: Vec<usize> = index.iter().map(|at| alike[*at]).collect();
        if sorted(&set) == wanted && !chosen.iter().all(|atom| set.contains(atom)) {
            match symmetry.sets(chosen, &set) {
                Same::Proven => out.push(set),
                Same::Unknown => return None,
                _ => {}
            }
        }
        let Some(at) = (0..size).rev().find(|at| index[*at] < n - size + at) else { break };
        index[at] += 1;
        (at + 1..size).for_each(|next| index[next] = index[next - 1] + 1);
    }
    Some(out)
}

/// El de localizadores más bajos entre los equivalentes a `chosen`, con ellos y en su orden.
fn lowest(m: &Molecule, chosen: &[usize], places: &BTreeMap<usize, String>) -> Option<Vec<(usize, String)>> {
    let among: Vec<usize> = places.keys().copied().collect();
    let all = images(&mut Symmetry::new(m), &among, chosen)?;
    let located = |set: &Vec<usize>| -> Option<Vec<(usize, String)>> {
        let mut own: Vec<(usize, String)> =
            set.iter().map(|atom| Some((*atom, places.get(atom)?.clone()))).collect::<Option<_>>()?;
        own.sort_by_key(|(_, at)| rank(at));
        Some(own)
    };
    let key =
        |set: &Vec<(usize, String)>| -> Vec<(usize, String)> { set.iter().map(|one| rank(&one.1)).collect() };
    all.iter().filter_map(located).min_by_key(key)
}

impl Namer<'_> {
    /// Un complejo de un metal.
    fn single(&self, one: &Sphere) -> Told<(String, Vec<Part>)> {
        let mut all = Vec::new();
        for ligand in &one.ligands {
            all.push(told!(self.written(ligand)));
        }
        let m = self.m;
        let Some(own) = composition::metal(m.atom(one.metal).z) else {
            return Ok(Err("el metal no está en la tabla".into()));
        };
        let total: i32 = m.atoms().iter().map(|atom| atom.charge).sum();
        let organic = all.iter().any(|one| one.organic);
        let mut text = listed(&all);
        text += &if total < 0 { anionic(own) } else { own.to_owned() };
        // El estado de oxidación, sólo sin ambigüedad; si no, la carga de la entidad (IR-9.2.2.4).
        text += &match one.oxidation {
            Ok(state) if !organic => format!("({})", roman(state)),
            _ => charged(total),
        };
        Ok(Ok((text, self.parts(&one.ligands, &all))))
    }

    /// Dos metales iguales con lo mismo alrededor: «di-μ-clorido-bis[clorido(…)platino]» (IR-9.2.5.4).
    fn pair(&self, one: &Sphere, two: &Sphere) -> Told<(String, Vec<Part>)> {
        const UNLIKE: &str = "sus dos metales no son iguales o no llevan lo mismo";
        let m = self.m;
        if m.atom(one.metal).z != m.atom(two.metal).z {
            return Ok(Err(UNLIKE.into()));
        }
        let Some(own) = composition::metal(m.atom(one.metal).z) else {
            return Ok(Err("el metal no está en la tabla".into()));
        };
        let mut sides = Vec::new();
        for sphere in [one, two] {
            let mut ends = Vec::new();
            for ligand in sphere.ligands.iter().filter(|one| one.bridges.is_empty()) {
                ends.push(told!(self.written(ligand)));
            }
            sides.push(ends);
        }
        let (left, right) = (listed(&sides[0]), listed(&sides[1]));
        if left != right {
            return Ok(Err(UNLIKE.into()));
        }
        let mut bridges = Vec::new();
        for ligand in one.ligands.iter().filter(|one| !one.bridges.is_empty()) {
            bridges.push(told!(self.bridge(ligand, two)));
        }
        let total: i32 = m.atoms().iter().map(|atom| atom.charge).sum();
        let metal = if total < 0 { anionic(own) } else { own.to_owned() };
        let mut text = listed_bridges(&bridges);
        let simple = bridges.last().is_some_and(|one| one.cited != Cited::Enclosed);
        if !text.is_empty() && simple {
            text += "-";
        }
        text += &match left.is_empty() {
            true => format!("di{metal}"),
            false => composition::enclosing(&format!("{left}{metal}"), 2),
        };
        if one.metals.contains(&two.metal) {
            let symbol = &m.atom(one.metal).element;
            text += &format!("({symbol}—{symbol})");
        }
        text += &charged(total);
        Ok(Ok((text, Vec::new())))
    }

    /// Un ligando entre los dos metales (IR-9.2.5.2).
    fn bridge(&self, ligand: &Bound, other: &Sphere) -> Told<Written> {
        const LOST: &str = "no se sabe decir cómo se une un ligando a los dos metales";
        let far = other.ligands.iter().find(|one| one.atoms == ligand.atoms);
        let (Some(far), [near]) = (far, &ligand.sites[..]) else { return Ok(Err(LOST.into())) };
        let ([a], [there]) = (&near[..], &far.sites[..]) else { return Ok(Err(LOST.into())) };
        let [b] = &there[..] else { return Ok(Err(LOST.into())) };
        let whole = Bound { sites: vec![vec![*a], vec![*b]], ..ligand.clone() };
        if a == b {
            let one = Bound { sites: vec![vec![*a]], ..ligand.clone() };
            let made = told!(self.written(&one));
            if made.organic {
                return Ok(Err(LOST.into()));
            }
            return Ok(Ok(made));
        }
        let made = told!(self.hetero(&whole, true));
        Ok(Ok(made))
    }

    /// Los trozos del nombre, para señalarlos en el dibujo.
    fn parts(&self, ligands: &[Bound], all: &[Written]) -> Vec<Part> {
        let one = |(ligand, written): (&Bound, &Written)| Part {
            text: written.text.clone(),
            at: String::new(),
            atoms: Vec::new(),
            covers: ligand.atoms.iter().map(|atom| self.m.atom_id(*atom)).collect(),
            parts: Vec::new(),
        };
        ligands.iter().zip(all).map(one).collect()
    }

    /// El nombre de un ligando.
    fn written(&self, ligand: &Bound) -> Told<Written> {
        let m = self.m;
        if ligand.hapticity().is_some() {
            return self.haptic(ligand);
        }
        let bound: Vec<usize> = ligand.sites.iter().map(|site| site[0]).collect();
        if let [atom] = ligand.atoms[..] {
            if m.atom(atom).z == 1 && m.atom(atom).isotope.is_none() {
                return match ligand.charge {
                    Ok(_) => Ok(Ok(Written::plain("hydrido"))),
                    Err(why) => Ok(Err(why.why().to_owned())),
                };
            }
        }
        if let ([_, _], [donor]) = (&ligand.atoms[..], &bound[..]) {
            let other = ligand.atoms.iter().find(|atom| *atom != donor).copied().unwrap_or(*donor);
            let bare = ligand.atoms.iter().all(|atom| {
                let seen = m.atom(*atom);
                seen.hydrogens <= 0 && seen.isotope.is_none() && !seen.radical
            });
            // Se entiende unido por el nitrógeno (IR-9.2.4.1), y de su carga no se dice nada.
            if bare && (m.atom(*donor).z, m.atom(other).z) == (7, 8) {
                return Ok(Ok(Written::plain("nitrosyl")));
            }
        }
        let carbon = |atom: &&usize| m.atom(**atom).z == 6;
        match (bound.iter().filter(carbon).count(), ligand.charge) {
            (0, _) => self.hetero(ligand, false),
            (1, Ok(_)) if self.small(ligand) || isocyanide(m, ligand) => self.hetero(ligand, false),
            (1, _) => {
                let carbon = bound.iter().find(carbon).copied().unwrap_or(bound[0]);
                self.carbon(ligand, carbon)
            }
            _ => Ok(Err("se une a dos carbonos de un ligando que no están seguidos".into())),
        }
    }

    /// Un carbonilo o un cianuro: dos átomos y nada más.
    fn small(&self, ligand: &Bound) -> bool {
        let heavy = ligand.atoms.iter().filter(|atom| !self.m.is_drawn_hydrogen(**atom));
        let zs: Vec<u8> = heavy.map(|atom| self.m.atom(*atom).z).collect();
        zs.len() == 2 && zs.contains(&6) && (zs.contains(&8) || zs.contains(&7)) && {
            ligand.atoms.iter().all(|atom| self.m.atom(*atom).hydrogens <= 0)
        }
    }

    /// Las configuraciones de un ligando tienen que leerse igual unido y suelto: el metal cuenta como un
    /// ligando más de quien se une a él, y puede cambiar la letra.
    fn settled(&self, ligand: &Bound, alone: &MolGraph) -> bool {
        let letters = |graph: &MolGraph, m: &Molecule| -> Vec<(AtomId, AtomId, &'static str)> {
            let all = chemuson_document::perception::assign(graph, m, 0);
            let mut out = Vec::new();
            for one in &all {
                let (a, b) = one.site.bond.map_or((one.site.atom, one.site.atom), |bond| m.ends(bond));
                if let Some(letter) = one.letter() {
                    out.push((m.atom_id(a), m.atom_id(b), letter));
                }
            }
            out.sort_unstable();
            out
        };
        let Some(free) = spelled(alone) else { return false };
        let inside: Vec<AtomId> = ligand.atoms.iter().map(|atom| self.m.atom_id(*atom)).collect();
        let mut here = letters(self.graph, self.m);
        here.retain(|(atom, _, _)| inside.contains(atom));
        here == letters(alone, &free)
    }

    /// Un ligando que se une por lo que no es carbono, un carbonilo, un cianuro o un isocianuro.
    fn hetero(&self, ligand: &Bound, between: bool) -> Told<Written> {
        let m = self.m;
        let refused = |why: String| Ok(Err(why));
        let charge = match ligand.charge {
            Ok(charge) => charge,
            Err(why) => return refused(why.why().to_owned()),
        };
        let alone = loose(self.graph, m, ligand);
        let own = describe(self.service, &alone, self.cancel)?;
        let Some(name) = own.name else {
            return refused(format!("un ligando {}", own.why.unwrap_or_default()));
        };
        if !self.settled(ligand, &alone) {
            return refused(UNSETTLED.into());
        }
        let carbon = ligand.sites.iter().any(|site| m.atom(site[0]).z == 6);
        let plain = |text: &str| Ok(Ok(Written::plain(text)));
        match name.text.as_str() {
            "water" => return plain("aqua"),
            "ammonia" => return plain("ammine"),
            "azanetriide" => return plain("nitrido"),
            _ if between && ligand.atoms.len() == 2 => {
                return refused("un ligando de dos átomos une a los dos metales".into());
            }
            "carbon monoxide" if carbon => return plain("carbonyl"),
            "cyanide" if carbon => return plain("cyanido"),
            // Sin decir el átomo se entiende el carbono (IR-9.2.4.1): por el otro lado hay que decirlo.
            "carbon monoxide" => return Ok(Ok(Written::enclosed("carbon monoxide-κO"))),
            "cyanide" => return Ok(Ok(Written::enclosed("cyanido-κN"))),
            _ => {}
        }
        let Some(free) = spelled(&alone) else {
            return refused("un ligando no se puede leer suelto".into());
        };
        let empty = Part {
            text: name.text.clone(),
            at: String::new(),
            atoms: Vec::new(),
            covers: Default::default(),
            parts: Vec::new(),
        };
        let root = own.parts.as_ref().unwrap_or(&empty);
        let Some((base, kappa)) = self.kappa(&free, ligand, root, &name.locants, between) else {
            return refused("no se sabe decir por qué átomos se une un ligando".into());
        };
        let text = if charge < 0 {
            // «4-Metilbenceno-1,2-di(tiolato)».
            let (stem, close) = base.strip_suffix(')').map_or((base.as_str(), ""), |stem| (stem, ")"));
            let end = ["ide", "ite", "ate"].into_iter().any(|end| stem.ends_with(end));
            if !end {
                return refused(format!("no se sabe escribir «{}» como ligando", name.text));
            }
            format!("{}o{close}", &stem[..stem.len() - 1])
        } else {
            base
        };
        let simple = charge < 0 && kappa.is_empty() && composition::repeated(&name.text, 2).starts_with("di");
        let cited = if simple { Cited::Plain } else { Cited::Enclosed };
        Ok(Ok(Written { text: format!("{text}{kappa}"), cited, organic: false }))
    }

    /// Un ligando unido por un carbono, nombrado como sustituyente (IR-10.2.2, IR-10.2.4). Si además se une por
    /// otros átomos, se dice cuáles (IR-10.2.3.3).
    fn carbon(&self, ligand: &Bound, atom: usize) -> Told<Written> {
        const VALENCE: &str = "la valencia dibujada del carbono que se une a él no cuadra";
        let m = self.m;
        let metals: Vec<usize> = m
            .neighbors(atom)
            .iter()
            .map(|n| n.atom)
            .filter(|n| chemuson_cpe::coordination::is_metal(m.atom(*n).z))
            .collect();
        let [metal] = metals[..] else { return Ok(Err(VALENCE.into())) };
        let bond = m.bond_between(atom, metal).expect("es un donante");
        let mut graph = self.graph.only(&ligand.atoms.iter().map(|atom| m.atom_id(*atom)).collect());
        for donor in ligand.sites.iter().map(|site| site[0]).filter(|donor| *donor != atom) {
            match leaving(m, donor) {
                Ok(by) => leave(&mut graph, m, donor, by),
                Err(why) => return Ok(Err(why.why().to_owned())),
            }
        }
        // Un par entero del carbanión es el mismo enlace que una raya.
        let drawn = m.atom(atom).charge;
        let (order, by) = match (m.bond(bond).kind, drawn) {
            (Link::Coordination, -1) => (1, 1),
            (Link::Covalent, 0) => (m.order(bond), 0),
            _ => return Ok(Err(VALENCE.into())),
        };
        let own: i32 = m
            .neighbors(atom)
            .iter()
            .filter(|n| n.bond != bond && m.bond(n.bond).kind == Link::Covalent)
            .map(|n| m.order(n.bond))
            .sum();
        if own + order + m.atom(atom).hydrogens.max(0) != 4 {
            return Ok(Err(VALENCE.into()));
        }
        leave(&mut graph, m, atom, by);
        let root = told!(self.attached(&mut graph, metal, atom, order));
        if ligand.sites.len() > 1 && !self.settled(ligand, &graph) {
            return Ok(Err(UNSETTLED.into()));
        }
        let Some(free) = spelled(&graph) else {
            return Ok(Err("un ligando no se puede leer suelto".into()));
        };
        let locants = root.atoms.iter().cloned().collect();
        let rest = Bound {
            sites: ligand.sites.iter().filter(|site| site[0] != atom).cloned().collect(),
            ..ligand.clone()
        };
        let Some((mut text, mut kappa)) = (match rest.sites.is_empty() {
            true => Some((root.text.clone(), String::new())),
            false => self.beside(&free, &rest, &root, &locants),
        }) else {
            return Ok(Err("no se sabe decir por qué átomos se une un ligando".into()));
        };
        let place = locants.get(&m.atom_id(atom)).cloned().unwrap_or_default();
        if !rest.sites.is_empty() {
            let own = format!("κ{}", symbol("C", &place));
            kappa = if kappa.is_empty() { format!("-{own}") } else { format!("-{own},{}", &kappa[1..]) };
        } else if text == "cyclopenta-2,4-dien-1-yl" {
            // Hay que decir que no es la otra manera, la corriente (IR-10.2.5.1).
            kappa = "-κC^{1}".into();
        }
        text += &kappa;
        const COMMON: [&str; 7] = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "acetyl"];
        let cited = if COMMON.contains(&text.as_str()) { Cited::Group } else { Cited::Enclosed };
        Ok(Ok(Written { text, cited, organic: true }))
    }

    /// El grupo unido al metal por un átomo, con el enlace de ese orden ya puesto en el dibujo.
    fn attached(&self, graph: &mut MolGraph, metal: usize, atom: usize, order: i32) -> Told<Part> {
        let (to, from) = (self.m.atom_id(metal), self.m.atom_id(atom));
        let Some(seen) = self.graph.atom(to).cloned() else { return Ok(Err(NEIGHBOURS.into())) };
        let held = Atom { charge: 0, explicit_h: Some(0), no_implicit: true, ..seen };
        graph.put_atom(held);
        graph.put_bond(Bond { order, style: BondStyle::Plain, ..Bond::new(from, to) });
        let Some(whole) = spelled(graph) else {
            return Ok(Err("un ligando no se puede leer suelto".into()));
        };
        let letters = match configurations(self.service, graph, &whole, self.cancel)? {
            Ok((letters, untold)) if untold.iter().all(|site| self.is_to_metal(&whole, site, to)) => letters,
            Ok(_) => return Ok(Err("un ligando tiene una configuración que no se sabe decir".into())),
            Err(why) => return Ok(Err(why)),
        };
        let (Some(p), Some(s)) = (whole.index_of(to), whole.index_of(from)) else {
            return Ok(Err(NEIGHBOURS.into()));
        };
        let made = systematic::attached(&whole, letters, (p, s), &|| self.cancel.is_cancelled());
        if self.cancel.is_cancelled() {
            return Err(Fault::Cancelled);
        }
        Ok(match made {
            Ok(part) => Ok(identified(&whole, &part)),
            Err(Refusal::Limit) => Err("se acabó el trabajo permitido".into()),
            Err(Refusal::Unsupported(what)) => Err(format!("un ligando contiene {what}")),
        })
    }

    /// La posición alrededor de un doble enlace al metal es de la esfera, y de ella no se dice nada.
    fn is_to_metal(&self, m: &Molecule, site: &Site, metal: AtomId) -> bool {
        matches!(site, Site::Bond(bond) if m.index_of(metal).is_some_and(|at| {
            let (a, b) = m.ends(*bond);
            a == at || b == at
        }))
    }

    /// Un ligando unido por átomos seguidos (IR-10.2.5.1).
    fn haptic(&self, ligand: &Bound) -> Told<Written> {
        let m = self.m;
        let lost = || Ok(Err(NEIGHBOURS.to_owned()));
        let site: Vec<usize> = ligand.sites.iter().flatten().copied().collect();
        if ligand.sites.iter().any(|one| one.len() < 2) || !ligand.bridges.is_empty() {
            return lost();
        }
        let held = |atom: usize| ligand.atoms.contains(&atom);
        let near = |atom: usize| -> Vec<(usize, usize)> {
            m.neighbors(atom).iter().filter(|n| held(n.atom)).map(|n| (n.atom, n.bond)).collect()
        };
        // Cuántos enlaces le faltan a cada uno sin el metal y sin los dobles que había dibujados entre ellos.
        let mut wants: BTreeMap<usize, i32> = BTreeMap::new();
        for atom in &site {
            let seen = m.atom(*atom);
            let full = match seen.z {
                6 if matches!(seen.charge, -1 | 0) => 4,
                8 if seen.charge == 0 && site.len() == 2 => 2,
                _ => return lost(),
            };
            let inner = |n: &(usize, usize)| if site.contains(&n.0) { 1 } else { m.order(n.1) };
            let own: i32 = near(*atom).iter().map(inner).sum();
            wants.insert(*atom, full - own - seen.hydrogens.max(0));
        }
        if site.iter().all(|atom| m.atom(*atom).z == 8) {
            // ¿Dioxígeno o peróxido? No lo dice el dibujo.
            return Ok(Err("un ligando admite más de una carga formal".into()));
        }
        let links: Vec<(usize, usize, usize)> = (0..m.bond_count())
            .map(|bond| (m.ends(bond).0, m.ends(bond).1, bond))
            .filter(|(a, b, _)| site.contains(a) && site.contains(b))
            .collect();
        let triple = site.len() == 2 && wants.values().all(|want| *want == 2);
        if !triple && wants.values().any(|want| *want != 1) {
            return lost();
        }
        let mut base = self.graph.only(&ligand.atoms.iter().map(|atom| m.atom_id(*atom)).collect());
        for atom in &site {
            leave(&mut base, m, *atom, -m.atom(*atom).charge);
        }
        let with = |pairs: &[usize]| -> MolGraph {
            let mut out = base.clone();
            for bond in (0..m.bond_count()).filter(|bond| held(m.ends(*bond).0) && held(m.ends(*bond).1)) {
                let Some(seen) = out.bond(m.bond_id(bond)).cloned() else { continue };
                let inner = links.iter().any(|one| one.2 == bond);
                let order = match (inner, pairs.contains(&bond)) {
                    (false, _) => m.order(bond),
                    (true, false) => 1,
                    (true, true) => 2 + i32::from(triple),
                };
                // Un doble que no estaba dibujado no declara su configuración.
                let unsaid = order == 2 && m.order(bond) != 2;
                let ez_origin = if unsaid { Some(AUTOMATIC.to_owned()) } else { seen.ez_origin.clone() };
                out.put_bond(Bond { order, is_aromatic: false, ez_origin, ..seen });
            }
            out
        };
        // Los repartos de dobles entre ellos: todos emparejados, o todos menos uno, que es por donde se iría.
        /// Cuántos repartos se prueban, como mucho.
        const TRIES: usize = 64;
        let mut all: Vec<(Option<usize>, Vec<usize>)> = Vec::new();
        let odd = site.len() % 2 == 1;
        let spare: Vec<Option<usize>> =
            if odd { site.iter().copied().map(Some).collect() } else { vec![None] };
        for left in spare {
            let free: Vec<usize> = site.iter().copied().filter(|atom| Some(*atom) != left).collect();
            matchings(&free, &links, &mut Vec::new(), TRIES, &mut |pairs| all.push((left, pairs.to_vec())));
        }
        if all.is_empty() || all.len() > TRIES {
            return lost();
        }
        if let Some(text) = told!(self.cyclopentadienyl(ligand, &site)) {
            return Ok(Ok(Written { organic: true, ..Written::enclosed(text) }));
        }
        let metal = ligand.sites[0][0];
        let metal = m.neighbors(metal).iter().map(|n| n.atom).find(|n| !held(*n)).unwrap_or(metal);
        let mut best: Option<((usize, String), String)> = None;
        for (left, pairs) in all {
            let mut graph = with(&pairs);
            let (text, locants, free, start) = match left {
                None => {
                    let own = describe(self.service, &graph, self.cancel)?;
                    let Some(name) = own.name else {
                        return Ok(Err(format!("un ligando {}", own.why.unwrap_or_default())));
                    };
                    (name.text, name.locants, spelled(&graph), rank("0"))
                }
                Some(left) => {
                    let root = match self.attached(&mut graph, metal, left, 1)? {
                        Ok(root) => root,
                        Err(why) if best.is_none() && site.len() < 3 => return Ok(Err(why)),
                        Err(_) => continue,
                    };
                    let locants: BTreeMap<AtomId, String> = root.atoms.iter().cloned().collect();
                    let start =
                        locants.get(&m.atom_id(left)).map_or((usize::MAX, String::new()), |at| rank(at));
                    (root.text, locants, spelled(&graph), start)
                }
            };
            let Some(free) = free else { return lost() };
            let inside: Vec<usize> = site.iter().filter_map(|atom| free.index_of(m.atom_id(*atom))).collect();
            // Todos sus átomos con enlaces múltiples, y seguidos: basta con cuántos son.
            let many = |atom: usize| free.neighbors(atom).iter().any(|n| free.order(n.bond) > 1);
            let whole = ligand.sites.len() == 1
                && (0..free.atom_count()).all(|atom| !many(atom) || inside.contains(&atom));
            let text = if whole {
                format!("η^{{{}}}-{text}", site.len())
            } else {
                let places: BTreeMap<usize, String> = locants
                    .iter()
                    .filter(|(_, at)| !at.is_empty())
                    .filter_map(|(id, at)| Some((free.index_of(*id)?, at.clone())))
                    .collect();
                let Some(chosen) = lowest(&free, &inside, &places) else { continue };
                let places: Vec<String> = chosen.into_iter().map(|(_, at)| at).collect();
                format!("({}-η)-{text}", ranged(&places))
            };
            let key = (start, text);
            if best.as_ref().is_none_or(|known| key < *known) {
                best = Some(key);
            }
        }
        match best {
            Some((_, text)) => Ok(Ok(Written { organic: true, ..Written::enclosed(text) })),
            None => lost(),
        }
    }

    /// Un ciclopentadienilo, con lo que lleve puesto: «pentametil-η^{5}-ciclopentadienilo» (IR-10.2.5.1).
    fn cyclopentadienyl(&self, ligand: &Bound, site: &[usize]) -> Told<Option<String>> {
        let m = self.m;
        let near = |atom: usize| -> Vec<usize> {
            let all = m.neighbors(atom).iter().map(|n| n.atom);
            all.filter(|n| ligand.atoms.contains(n) && !m.is_drawn_hydrogen(*n)).collect()
        };
        let carbon = |atom: &usize| m.atom(*atom).z == 6 && m.atom(*atom).isotope.is_none();
        if site.len() != 5 || !site.iter().all(carbon) {
            return Ok(Ok(None));
        }
        let around: Vec<Vec<usize>> =
            site.iter().map(|atom| near(*atom).into_iter().filter(|n| site.contains(n)).collect()).collect();
        if around.iter().any(|one: &Vec<usize>| one.len() != 2) {
            return Ok(Ok(None));
        }
        // El anillo, en su orden.
        let mut ring = vec![site[0]];
        while ring.len() < 5 {
            let last = *ring.last().expect("no está vacío");
            let at = site.iter().position(|atom| *atom == last).expect("es del anillo");
            let Some(next) = around[at].iter().copied().find(|n| !ring.contains(n)) else {
                return Ok(Ok(None));
            };
            ring.push(next);
        }
        let mut hung: Vec<Option<(String, bool)>> = Vec::new();
        for atom in &ring {
            let out: Vec<usize> = near(*atom).into_iter().filter(|n| !site.contains(n)).collect();
            let single = |n: &usize| m.bond_between(*atom, *n).is_some_and(|bond| m.order(bond) == 1);
            hung.push(match out[..] {
                [] => None,
                [one] if single(&one) => {
                    // Lo que cuelga, sin volver al anillo: si vuelve, no es un sustituyente.
                    let mut seen = vec![one];
                    let mut head = 0;
                    while head < seen.len() {
                        for n in m.neighbors(seen[head]).iter().map(|n| n.atom) {
                            let back = n == *atom && head == 0;
                            if !ligand.atoms.contains(&n) || site.contains(&n) && !back {
                                return Ok(Ok(None));
                            }
                            if !back && !seen.contains(&n) {
                                seen.push(n);
                            }
                        }
                        head += 1;
                    }
                    let mut graph = self.graph.only(&seen.iter().map(|at| m.atom_id(*at)).collect());
                    let root = told!(self.hanging(&mut graph, *atom, one));
                    let plain = !root.text.contains(['-', '(', '[', '{']);
                    Some((root.text, plain))
                }
                _ => return Ok(Ok(None)),
            });
        }
        // Los localizadores más bajos, y entre ellos los más bajos para el que se cita antes (P-14.4).
        let mut best: Option<(Vec<usize>, Vec<(String, usize)>)> = None;
        for start in 0..5 {
            for back in [false, true] {
                let order = (0..5).map(|step| if back { (start + 5 - step) % 5 } else { (start + step) % 5 });
                let mut all: Vec<(String, usize)> = order
                    .enumerate()
                    .filter_map(|(at, from)| hung[from].as_ref().map(|one| (one.0.clone(), at + 1)))
                    .collect();
                let places = all.iter().map(|one| one.1).collect();
                all.sort_by_cached_key(|(text, at)| (alphabetical(text), text.clone(), *at));
                let key = (places, all);
                if best.as_ref().is_none_or(|known| key < *known) {
                    best = Some(key);
                }
            }
        }
        let all = best.map(|one| one.1).unwrap_or_default();
        let mut kinds: Vec<(&str, Vec<String>)> = Vec::new();
        for (text, at) in &all {
            match kinds.last_mut() {
                Some((known, places)) if known == text => places.push(at.to_string()),
                _ => kinds.push((text, vec![at.to_string()])),
            }
        }
        let bare = all.len() < 2 || (all.len() == 5 && kinds.len() == 1);
        let mut front = String::new();
        for (text, places) in kinds {
            let plain = !text.contains(['-', '(', '[', '{']) && !text.starts_with("tri");
            let word = match (plain, places.len()) {
                (true, 1) => text.to_owned(),
                (true, count) => format!("{}{text}", number(count)),
                (false, count) => composition::enclosing(text, count),
            };
            if !bare {
                front += &format!("{}{}-", if front.is_empty() { "" } else { "-" }, places.join(","));
            }
            front += &word;
        }
        let dash = if front.is_empty() { "" } else { "-" };
        Ok(Ok(Some(format!("{front}{dash}η^{{5}}-cyclopentadienyl"))))
    }

    /// Lo que cuelga de un átomo de un anillo unido al metal, nombrado como sustituyente.
    fn hanging(&self, graph: &mut MolGraph, ring: usize, atom: usize) -> Told<Part> {
        let (to, from) = (self.m.atom_id(ring), self.m.atom_id(atom));
        // Un carbono con tres hidrógenos hace de anillo: sólo se mira lo que cuelga.
        let Some(seen) = self.graph.atom(to).cloned() else { return Ok(Err(NEIGHBOURS.into())) };
        let stands = Atom { charge: 0, explicit_h: Some(3), no_implicit: true, radical_electrons: 0, ..seen };
        let drawn = self.graph.bond_between(from, to).cloned();
        graph.put_atom(stands);
        graph.put_bond(Bond { order: 1, is_aromatic: false, ..drawn.unwrap_or_else(|| Bond::new(from, to)) });
        let Some(whole) = spelled(graph) else {
            return Ok(Err("un ligando no se puede leer suelto".into()));
        };
        let letters = match configurations(self.service, graph, &whole, self.cancel)? {
            // El anillo de verdad ordena de otra manera que el carbono que lo representa.
            Ok((letters, untold)) if letters.is_empty() && untold.is_empty() => letters,
            _ => return Ok(Err("lo que cuelga de un anillo unido a él tiene una configuración".into())),
        };
        let (Some(p), Some(s)) = (whole.index_of(to), whole.index_of(from)) else {
            return Ok(Err(NEIGHBOURS.into()));
        };
        Ok(match systematic::attached(&whole, letters, (p, s), &|| self.cancel.is_cancelled()) {
            Ok(part) => Ok(identified(&whole, &part)),
            Err(Refusal::Limit) if self.cancel.is_cancelled() => return Err(Fault::Cancelled),
            Err(Refusal::Limit) => Err("se acabó el trabajo permitido".into()),
            Err(Refusal::Unsupported(what)) => Err(format!("un ligando contiene {what}")),
        })
    }

    /// Por qué átomos se une (IR-9.2.4): el nombre del ligando, con lo que haya que decir en sus trozos, y lo que
    /// va al final. No hace falta decirlo si se une por todos los que puede, y un carboxilato se entiende unido
    /// por un oxígeno. Nada si no se sabe distinguirlos en el nombre.
    fn kappa(
        &self,
        alone: &Molecule,
        ligand: &Bound,
        root: &Part,
        locants: &BTreeMap<AtomId, String>,
        between: bool,
    ) -> Option<(String, String)> {
        let m = self.m;
        let text = root.text.clone();
        let inside = |atom: usize| -> Vec<usize> {
            m.neighbors(atom).iter().map(|n| n.atom).filter(|n| ligand.atoms.contains(n)).collect()
        };
        let bound: Vec<usize> = ligand.sites.iter().map(|site| site[0]).collect();
        let peers = |atom: usize| self.peers(ligand, atom);
        // El otro oxígeno de un carboxilato.
        let twin = |atom: usize| -> Option<usize> {
            let all = peers(atom);
            let one = |o: &usize| *o != atom && m.atom(inside(atom)[0]).z == 6;
            (all.len() == 2).then(|| all.iter().copied().find(one)).flatten()
        };
        let donors = self.donors(ligand);
        let both = bound.iter().any(|atom| twin(*atom).is_some_and(|other| bound.contains(&other)));
        let covered =
            |atom: &usize| bound.contains(atom) || twin(*atom).is_some_and(|other| bound.contains(&other));
        if !both && !between && donors.iter().all(covered) {
            return Some((text, String::new()));
        }
        if bound.iter().any(|atom| !donors.contains(atom)) {
            // Un haluro, un boro o un isocianuro: un solo átomo, y no hay otro por el que pudiera ser.
            let sure = bound.len() == 1 && (donors.is_empty() || isocyanide(m, ligand));
            return sure.then_some((text, String::new()));
        }
        // El nitrógeno de una terminación lleva el número del átomo del que cuelga, «N2» (P-62.2.4.1.2), y lo
        // mismo se hace aquí con cualquier donante, salvo que dos lo compartan.
        let mut locants = locants.clone();
        let mut lent: BTreeMap<(u8, String), Vec<usize>> = BTreeMap::new();
        for donor in donors.iter().filter(|atom| !locants.contains_key(&m.atom_id(**atom))) {
            let id = m.atom_id(*donor);
            if inner(root, id).is_some() {
                continue;
            }
            let near = inside(*donor)
                .into_iter()
                .filter_map(|n| root.atoms.iter().find(|one| one.0 == m.atom_id(n)));
            let near: Vec<&String> = near.map(|one| &one.1).filter(|at| !at.is_empty()).collect();
            if let [at] = near[..] {
                lent.entry((m.atom(*donor).z, at.clone())).or_default().push(*donor);
            }
        }
        for ((_, at), atoms) in lent {
            if atoms.iter().all(|atom| *atom == atoms[0] || peers(atoms[0]).contains(atom)) {
                locants.extend(atoms.iter().map(|atom| (m.atom_id(*atom), at.clone())));
            }
        }
        let locants = &locants;
        let even = evened(alone);
        let mut symmetry = Symmetry::new(&even);
        let at = |atom: &usize| alone.index_of(m.atom_id(*atom));
        let back = |atom: &usize| m.index_of(alone.atom_id(*atom));
        let every: Vec<usize> = donors.iter().map(at).collect::<Option<_>>()?;
        let own: Vec<usize> = bound.iter().map(at).collect::<Option<_>>()?;
        let all = images(&mut symmetry, &every, &own)?;
        // Los mismos, como átomos del dibujo.
        let all: Vec<Vec<usize>> =
            all.iter().map(|set| set.iter().map(back).collect::<Option<_>>()).collect::<Option<_>>()?;
        let element = |atom: &usize| m.atom(*atom).element.as_str();
        let located = |set: &Vec<usize>| -> Option<Vec<(usize, String)>> {
            let place = |atom: &usize| locants.get(&m.atom_id(*atom)).filter(|at| !at.is_empty()).cloned();
            let mut own: Vec<(usize, String)> =
                set.iter().map(|atom| Some((*atom, place(atom)?))).collect::<Option<_>>()?;
            own.sort_by_key(|(_, at)| rank(at));
            Some(own)
        };
        let lowest = all
            .iter()
            .filter_map(located)
            .min_by_key(|set| set.iter().map(|one| rank(&one.1)).collect::<Vec<_>>());
        // Entre dos metales cada extremo lleva lo suyo: «κN:κN'» (IR-9.2.5.2).
        if between {
            let [a, b] = bound[..] else { return None };
            let classes = symmetry.orbits();
            if element(&a) != element(&b) || !classes.same(own[0], own[1]) {
                return None;
            }
            let kind = element(&a);
            if donors.iter().filter(|atom| element(atom) == kind).count() == 2 {
                return Some((text, format!("-κ{kind}:κ{kind}'")));
            }
            let set = lowest?;
            return Some((text, format!("-κ{}:κ{}", symbol(kind, &set[0].1), symbol(kind, &set[1].1))));
        }
        let mut kinds: Vec<&str> = bound.iter().map(element).collect();
        kinds.sort_unstable();
        kinds.dedup();
        let of = |set: &[usize], kind: &str| set.iter().filter(|atom| element(atom) == kind).count();
        let written = |named: &dyn Fn(&str) -> Vec<String>| -> String {
            let one = |kind: &&str| {
                let count = of(&bound, kind);
                let count = if count > 1 { format!("^{{{count}}}") } else { String::new() };
                format!("κ{count}{}", named(kind).join(","))
            };
            format!("-{}", kinds.iter().map(one).collect::<Vec<_>>().join(","))
        };
        let primed = |kind: &str| -> Vec<String> {
            (0..of(&bound, kind)).map(|at| format!("{kind}{}", "'".repeat(at))).collect()
        };
        // Sin localizadores, si lo que se dice —cuántos de cada elemento— no puede ser otra cosa.
        let sets: usize = kinds.iter().map(|kind| choose(of(&donors, kind), of(&bound, kind))).product();
        if sets == all.len() {
            return Some((text, written(&primed)));
        }
        if let Some(set) = lowest {
            let named = |kind: &str| -> Vec<String> {
                if of(&donors, kind) == of(&bound, kind) {
                    return primed(kind);
                }
                set.iter().filter(|one| element(&one.0) == kind).map(|one| symbol(kind, &one.1)).collect()
            };
            return Some((text, written(&named)));
        }
        let spliced = |set: &Vec<usize>| self.spliced(ligand, root, set, &donors, locants);
        all.iter().filter_map(spliced).min()
    }

    /// Los otros donantes de un ligando unido por un carbono, que se dicen siempre y detrás de su trozo
    /// (IR-10.2.3.3): «2-(piridin-2-il-κN)fenil-κC^{1}».
    fn beside(
        &self,
        alone: &Molecule,
        rest: &Bound,
        root: &Part,
        locants: &BTreeMap<AtomId, String>,
    ) -> Option<(String, String)> {
        let bound: Vec<usize> = rest.sites.iter().map(|site| site[0]).collect();
        let inside = |atom: &usize| inner(root, self.m.atom_id(*atom)).is_some();
        if bound.iter().all(inside) {
            return self.spliced(rest, root, &bound, &self.donors(rest), locants);
        }
        let (text, kappa) = self.kappa(alone, rest, root, locants, false)?;
        if text != root.text || !kappa.is_empty() {
            return Some((text, kappa));
        }
        // Se une por todos los que tiene: basta con cuáles son.
        let [one] = bound[..] else { return None };
        Some((text, format!("-κ{}", self.m.atom(one).element)))
    }

    /// Los oxígenos de punta del mismo átomo: en un oxoanión son iguales, esté donde esté dibujada la carga.
    fn peers(&self, ligand: &Bound, atom: usize) -> Vec<usize> {
        let m = self.m;
        let inside = |atom: usize| -> Vec<usize> {
            m.neighbors(atom).iter().map(|n| n.atom).filter(|n| ligand.atoms.contains(n)).collect()
        };
        let tip = |o: usize| m.atom(o).z == 8 && m.atom(o).hydrogens <= 0 && inside(o).len() == 1;
        if !tip(atom) {
            return Vec::new();
        }
        inside(inside(atom)[0]).into_iter().filter(|o| tip(*o)).collect()
    }

    /// Lo que puede donar: un heteroátomo que no sea un halógeno unido ni un nitrógeno de amida u onio.
    fn donors(&self, ligand: &Bound) -> Vec<usize> {
        let free = |atom: &usize| {
            let seen = self.m.atom(*atom);
            let full = seen.charge > 0 && !ligand.sites.iter().any(|site| site[0] == *atom);
            matches!(seen.z, 7 | 8 | 15 | 16 | 33 | 34 | 52) && !full
        };
        ligand.atoms.iter().copied().filter(free).collect()
    }

    /// Los donantes que están en un sustituyente se dicen detrás de él (IR-9.2.4.2):
    /// «2-(piridin-2-il-κN)fenilo».
    fn spliced(
        &self,
        ligand: &Bound,
        root: &Part,
        bound: &[usize],
        donors: &[usize],
        locants: &BTreeMap<AtomId, String>,
    ) -> Option<(String, String)> {
        let m = self.m;
        // El trozo más de dentro que habla de un átomo.
        let owner = |atom: usize| -> Vec<usize> {
            let (id, mut at, mut path) = (m.atom_id(atom), root, Vec::new());
            while let Some(index) = inner(at, id) {
                path.push(index);
                at = &at.parts[index];
            }
            path
        };
        let spans = root.spans(&root.text);
        let mut groups: BTreeMap<(usize, usize), BTreeMap<Vec<usize>, Vec<usize>>> = BTreeMap::new();
        for donor in donors.iter().filter(|atom| ligand.atoms.contains(atom)) {
            let path = owner(*donor);
            let span = spans.iter().find(|one| one.path == path)?;
            let letters = (span.letters.end, span.letters.start);
            groups.entry(letters).or_default().entry(path).or_default().push(*donor);
        }
        let mut text = root.text.clone();
        let mut last = String::new();
        // De atrás adelante, para que las letras de delante sigan en su sitio.
        for ((end, _), copies) in groups.into_iter().rev() {
            let mut said: Option<String> = None;
            for (path, own) in copies {
                let here: Vec<usize> = own.iter().copied().filter(|atom| bound.contains(atom)).collect();
                let part = root.at_path(&path)?;
                let mut kinds: Vec<&str> = here.iter().map(|atom| m.atom(*atom).element.as_str()).collect();
                kinds.sort_unstable();
                kinds.dedup();
                let mut out = Vec::new();
                for kind in kinds {
                    let of = |atom: &&usize| m.atom(**atom).element == kind;
                    let mine: Vec<usize> = here.iter().filter(of).copied().collect();
                    // «2-Hidroxibenzoato-κO»: los dos oxígenos del carboxilato son el mismo.
                    let peers = self.peers(ligand, mine[0]);
                    let one = mine.len() == 1 && own.iter().filter(of).all(|atom| peers.contains(atom));
                    let symbols: Vec<String> = if one || own.iter().filter(of).count() == mine.len() {
                        (0..mine.len()).map(|at| format!("{kind}{}", "'".repeat(at))).collect()
                    } else {
                        let place = |atom: &usize| {
                            let id = m.atom_id(*atom);
                            let own = part.atoms.iter().find(|one| one.0 == id).map(|one| one.1.clone());
                            own.or_else(|| locants.get(&id).filter(|_| path.is_empty()).cloned())
                        };
                        let mut places: Vec<String> = mine.iter().map(place).collect::<Option<_>>()?;
                        places.sort_by_key(|at| rank(at));
                        places.iter().map(|at| symbol(kind, at)).collect()
                    };
                    let count = if mine.len() > 1 { format!("^{{{}}}", mine.len()) } else { String::new() };
                    out.push(format!("κ{count}{}", symbols.join(",")));
                }
                let now = if out.is_empty() { String::new() } else { format!("-{}", out.join(",")) };
                // Lo que se dice una vez por varias copias vale para todas.
                if said.as_ref().is_some_and(|known| *known != now) {
                    return None;
                }
                said = Some(now);
            }
            let now = said.unwrap_or_default();
            if end == root.text.len() {
                last = now;
            } else if !now.is_empty() {
                let dash = text[end..].starts_with(|c: char| c.is_alphabetic());
                text.insert_str(end, &format!("{now}{}", if dash { "-" } else { "" }));
            }
        }
        Some((text, last))
    }
}

/// El trozo de dentro que habla de un átomo. Un progenitor que se repite, «di(etano-1,2-diamina)», no es un trozo
/// aparte: sus átomos llevan los números de fuera.
fn inner(part: &Part, atom: AtomId) -> Option<usize> {
    let own = |one: &Part| !part.atoms.iter().any(|(id, _)| one.covers.contains(id));
    part.parts.iter().position(|one| one.covers.contains(&atom) && own(one))
}

/// La misma molécula con los oxígenos de punta de cada oxoanión iguales: cuál lleva la carga es cosa del dibujo.
fn evened(m: &Molecule) -> Molecule {
    let tip = |o: usize| {
        m.atom(o).z == 8 && m.implicit_hydrogens(o) <= 0 && m.degree(o) == 1 && m.atom(o).isotope.is_none()
    };
    let center = |o: usize| m.neighbors(o)[0].atom;
    let shared = |o: usize| {
        let c = center(o);
        let all: Vec<usize> = m.neighbors(c).iter().map(|n| n.atom).filter(|n| tip(*n)).collect();
        all.len() > 1 && all.iter().any(|o| m.atom(*o).charge < 0)
    };
    let even: Vec<bool> = (0..m.atom_count()).map(|o| tip(o) && shared(o)).collect();
    let atoms = m.atoms().iter().zip(&even);
    let atoms = atoms.map(|(atom, even)| match even {
        true => chemuson_cpe::graph::Atom { charge: 0, ..atom.clone() },
        false => atom.clone(),
    });
    let bonds = m.bonds().iter().enumerate().map(|(at, bond)| {
        let (a, b) = m.ends(at);
        let order = if even[a] || even[b] { 1 } else { bond.order };
        chemuson_cpe::graph::Bond { order, ..bond.clone() }
    });
    Molecule::new(atoms.collect(), bonds.collect(), m.policy())
}

/// De cuántas maneras se eligen `k` entre `n`.
fn choose(n: usize, k: usize) -> usize {
    (0..k.min(n)).fold(1, |all, at| all * (n - at) / (at + 1))
}

/// Los puentes, con su μ: «di-μ-clorido», «bis(μ-difenilfosfanido)» (IR-9.2.5.2).
fn listed_bridges(all: &[Written]) -> String {
    let mut groups: BTreeMap<(String, &str), (usize, Cited)> = BTreeMap::new();
    for one in all {
        groups.entry((alphabetical(&one.text), &one.text)).or_insert((0, one.cited)).0 += 1;
    }
    let mut out = String::new();
    for ((_, text), (count, cited)) in groups {
        if cited == Cited::Enclosed {
            let times = if count > 1 { times_complex(count) } else { String::new() };
            out += &format!("{times}{}", composition::enclosing(&format!("μ-{text}"), 1));
        } else {
            let times = if count > 1 { format!("{}-", number(count)) } else { String::new() };
            out += &format!("{}{times}μ-{text}", if out.is_empty() { "" } else { "-" });
        }
    }
    out
}

/// Cada manera de emparejar todos esos átomos por los enlaces que hay entre ellos, hasta `most`.
fn matchings(
    free: &[usize],
    links: &[(usize, usize, usize)],
    taken: &mut Vec<usize>,
    most: usize,
    found: &mut dyn FnMut(&[usize]),
) {
    let Some(first) = free.first() else { return found(taken) };
    if taken.len() > most {
        return;
    }
    for (a, b, bond) in links {
        let other = if a == first { b } else { a };
        if (a == first || b == first) && free.contains(other) {
            let rest: Vec<usize> = free.iter().copied().filter(|at| at != first && at != other).collect();
            taken.push(*bond);
            matchings(&rest, links, taken, most, found);
            taken.pop();
        }
    }
}

/// Si se une por el carbono de un isocianuro y no tiene otro átomo por el que pudiera hacerlo.
fn isocyanide(m: &Molecule, ligand: &Bound) -> bool {
    let [site] = &ligand.sites[..] else { return false };
    let inside: Vec<_> = m.neighbors(site[0]).iter().filter(|n| ligand.atoms.contains(&n.atom)).collect();
    let hetero = ligand.atoms.iter().filter(|atom| !matches!(m.atom(**atom).z, 1 | 6 | 9 | 17 | 35 | 53));
    matches!(inside[..], [n] if m.atom(n.atom).z == 7 && m.order(n.bond) == 3) && hetero.count() == 1
}
