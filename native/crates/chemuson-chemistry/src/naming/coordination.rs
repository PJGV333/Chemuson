//! Complejos de un solo metal (Red Book 2005, IR-9.2), sobre la percepción de [`chemuson_cpe::coordination`].
//!
//! Cada ligando se nombra como lo que es sin el metal —un anión o una molécula— y se le cambia el final
//! (IR-9.2.2.3). Se nombra la constitución. La geometría no: un dibujo plano, o el que coloca el programa
//! desde un SMILES, no dice si un complejo es *cis*.
//!
//! [`name`] es lo que daba la versión en Python, con su ortografía de entonces, y sólo sirve para compararse
//! con ella.

use std::collections::BTreeMap;

use chemuson_cpe::coordination::{spheres, Ligand as Bound};
use chemuson_cpe::symmetry::orbits;
use chemuson_cpe::Molecule;
use chemuson_document::{Atom, AtomId, BondStereo, MolGraph};

use super::composition;
use super::substituents::halogen;
use super::systematic::words::{alphabetical, number};
use super::view::{Set, View};
use super::{describe, spelled, Cancel, Coverage, Fault, Part, Preference, Report, Service, Status};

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

/// Un ligando ya escrito, y si va entre paréntesis.
struct Written {
    text: String,
    complex: bool,
}

/// Si es un complejo, su nombre, o por qué no lo tiene. Nada si no hay ningún metal de transición enlazado.
pub fn report(
    service: &Service,
    graph: &MolGraph,
    m: &Molecule,
    cancel: &Cancel,
) -> Result<Option<Report>, Fault> {
    let all = spheres(m);
    let Some(one) = all.first() else { return Ok(None) };
    let refused =
        |why: &str| Ok(Some(Report::without(Status::Unsupported, format!("es un complejo y {why}"))));
    if all.len() > 1 || !one.metals.is_empty() {
        return refused("tiene más de un metal");
    }
    let metal = m.atom(one.metal);
    if metal.isotope.is_some() || metal.radical || metal.hydrogens > 0 {
        return refused("el metal lleva un isótopo, un radical o hidrógenos sin dibujar");
    }
    let wedged = graph.bonds_of(metal.id).any(|bond| !matches!(bond.stereo, BondStereo::None));
    if wedged {
        return refused("la configuración dibujada en el metal no se sabe escribir todavía");
    }
    let mut groups: BTreeMap<String, (usize, bool)> = BTreeMap::new();
    for ligand in &one.ligands {
        let written = match written(service, graph, m, ligand, cancel)? {
            Ok(written) => written,
            Err(why) => return refused(&why),
        };
        groups.entry(written.text).or_insert((0, written.complex)).0 += 1;
    }
    let mut order: Vec<(String, (usize, bool))> = groups.into_iter().collect();
    order.sort_by_cached_key(|(text, _)| (alphabetical(text), text.clone()));
    let mut text = String::new();
    for (name, (count, complex)) in order {
        text += &match (complex, count) {
            (true, _) => composition::enclosing(&name, count),
            (false, 1) => name,
            (false, _) => format!("{}{name}", number(count)),
        };
    }
    let Some(own) = composition::metal(metal.z) else { return refused("el metal no está en la tabla") };
    let total: i32 = m.atoms().iter().map(|atom| atom.charge).sum();
    text += &if total < 0 { anionic(own) } else { own.to_owned() };
    // El estado de oxidación, sólo sin ambigüedad; si no, la carga de la entidad (IR-9.2.2.4).
    text += &match one.oxidation {
        Ok(state) => format!("({})", roman(state)),
        Err(_) if total != 0 => format!("({}{})", total.abs(), if total > 0 { '+' } else { '-' }),
        Err(_) => String::new(),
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
        parts: Some(Part {
            text: text.clone(),
            at: String::new(),
            atoms: Vec::new(),
            covers,
            parts: Vec::new(),
        }),
        // Para la química inorgánica la IUPAC no fija todavía nombres preferidos (P-10, IR-1).
        preference: Preference::Pending,
        ..Report::retained(&text)
    }))
}

/// El ligando suelto, con la carga con la que se va y los hidrógenos que tiene.
fn loose(graph: &MolGraph, m: &Molecule, ligand: &Bound) -> MolGraph {
    let ids = ligand.atoms.iter().map(|atom| m.atom_id(*atom)).collect();
    let mut out = graph.only(&ids);
    for (atom, by) in &ligand.shifts {
        let (id, held) = (m.atom_id(*atom), m.atom(*atom).hydrogens.max(0));
        if let Some(seen) = out.atom(id).cloned() {
            out.put_atom(Atom {
                charge: seen.charge + by,
                explicit_h: Some(held),
                no_implicit: true,
                ..seen
            });
        }
    }
    out
}

fn written(
    service: &Service,
    graph: &MolGraph,
    m: &Molecule,
    ligand: &Bound,
    cancel: &Cancel,
) -> Result<Result<Written, String>, Fault> {
    let plain = |text: &str| Ok(Ok(Written { text: text.to_owned(), complex: false }));
    let refused = |why: String| Ok(Err(why));
    if let Some(size) = ligand.hapticity() {
        // Un hidrógeno dibujado cuenta como el que no se dibuja.
        let heavy: Vec<usize> =
            ligand.atoms.iter().copied().filter(|atom| !m.is_drawn_hydrogen(*atom)).collect();
        let bare = |atom: usize| {
            let links = heavy.iter().filter(|other| m.bond_between(atom, **other).is_some()).count();
            m.implicit_hydrogens(atom) == 1 && m.atom(atom).isotope.is_none() && links == 2
        };
        let ring = heavy.len() == 5 && size == 5 && heavy.iter().all(|atom| bare(*atom));
        return match ring {
            true => Ok(Ok(Written { text: "η^{5}-cyclopentadienyl".into(), complex: true })),
            false => refused("se une a él por varios átomos seguidos de un ligando".into()),
        };
    }
    let charge = match ligand.charge {
        Ok(charge) => charge,
        Err(why) => return refused(why.why().to_owned()),
    };
    if let [atom] = ligand.atoms[..] {
        if m.atom(atom).z == 1 && m.atom(atom).isotope.is_none() {
            return plain("hydrido");
        }
    }
    let alone = loose(graph, m, ligand);
    let own = describe(service, &alone, cancel)?;
    let Some(name) = own.name else {
        return refused(format!("un ligando {}", own.why.unwrap_or_default()));
    };
    let carbon = ligand.sites.iter().any(|site| m.atom(site[0]).z == 6);
    match name.text.as_str() {
        "water" => return plain("aqua"),
        "ammonia" => return plain("ammine"),
        "carbon monoxide" if carbon => return plain("carbonyl"),
        "cyanide" if carbon => return plain("cyanido"),
        "azanetriide" => return plain("nitrido"),
        // Sin decir el átomo se entiende el carbono (IR-9.2.4.1): por el otro lado hay que decirlo.
        "carbon monoxide" => return Ok(Ok(Written { text: "carbon monoxide-κO".into(), complex: true })),
        "cyanide" => return Ok(Ok(Written { text: "cyanido-κN".into(), complex: true })),
        // Un isocianuro sólo puede unirse por su carbono.
        _ if carbon && isocyanide(m, ligand) => {}
        _ if carbon => {
            return refused("se une a un carbono que no es de un carbonilo ni de un cianuro".into())
        }
        _ => {}
    }
    let Some(free) = spelled(&alone) else {
        return refused("un ligando no se puede leer suelto".into());
    };
    let Some(kappa) = kappa(m, &free, ligand, &name.locants) else {
        return refused("no se sabe decir por qué átomos se une un ligando".into());
    };
    let text = if charge < 0 {
        let end = ["ide", "ite", "ate"].into_iter().any(|end| name.text.ends_with(end));
        if !end {
            return refused(format!("no se sabe escribir «{}» como ligando", name.text));
        }
        format!("{}o", &name.text[..name.text.len() - 1])
    } else {
        name.text.clone()
    };
    let simple = charge < 0 && kappa.is_empty() && composition::repeated(&name.text, 2).starts_with("di");
    Ok(Ok(Written { text: format!("{text}{kappa}"), complex: !simple }))
}

/// Si se une por el carbono de un isocianuro y no tiene otro átomo por el que pudiera hacerlo.
fn isocyanide(m: &Molecule, ligand: &Bound) -> bool {
    let [site] = &ligand.sites[..] else { return false };
    let inside: Vec<_> = m.neighbors(site[0]).iter().filter(|n| ligand.atoms.contains(&n.atom)).collect();
    let hetero = ligand.atoms.iter().filter(|atom| !matches!(m.atom(**atom).z, 1 | 6 | 9 | 17 | 35 | 53));
    matches!(inside[..], [n] if m.atom(n.atom).z == 7 && m.order(n.bond) == 3) && hetero.count() == 1
}

/// Por qué átomos se une (IR-9.2.4). No hace falta decirlo si se une por todos los que puede, y un
/// carboxilato se entiende unido por un oxígeno. Nada si no se sabe distinguirlos en el nombre.
fn kappa(
    m: &Molecule,
    alone: &Molecule,
    ligand: &Bound,
    locants: &BTreeMap<AtomId, String>,
) -> Option<String> {
    let inside = |atom: usize| -> Vec<usize> {
        m.neighbors(atom).iter().map(|n| n.atom).filter(|n| ligand.atoms.contains(n)).collect()
    };
    let bound: Vec<usize> = ligand.sites.iter().map(|site| site[0]).collect();
    // Los oxígenos de punta del mismo átomo: en un oxoanión son iguales, esté donde esté dibujada la carga.
    let peers = |atom: usize| -> Vec<usize> {
        let tip = |o: usize| m.atom(o).z == 8 && m.atom(o).hydrogens <= 0 && inside(o).len() == 1;
        let own = tip(atom).then(|| inside(atom)[0]);
        own.map_or(Vec::new(), |own| inside(own).into_iter().filter(|o| tip(*o)).collect())
    };
    // El otro oxígeno de un carboxilato.
    let twin = |atom: usize| -> Option<usize> {
        let all = peers(atom);
        let one = |o: &usize| *o != atom && m.atom(inside(atom)[0]).z == 6;
        (all.len() == 2).then(|| all.iter().copied().find(one)).flatten()
    };
    // Lo que puede donar: un heteroátomo que no sea un halógeno unido ni un nitrógeno de amida u onio.
    let free = |atom: &usize| {
        let seen = m.atom(*atom);
        let full = seen.charge > 0 && !bound.contains(atom);
        matches!(seen.z, 7 | 8 | 15 | 16 | 33 | 34 | 52) && !full
    };
    let donors: Vec<usize> = ligand.atoms.iter().copied().filter(free).collect();
    let both = bound.iter().any(|atom| twin(*atom).is_some_and(|other| bound.contains(&other)));
    let covered =
        |atom: &usize| bound.contains(atom) || twin(*atom).is_some_and(|other| bound.contains(&other));
    if !both && donors.iter().all(covered) {
        return Some(String::new());
    }
    if bound.iter().any(|atom| !donors.contains(atom)) {
        // Un haluro, un boro o un isocianuro: un solo átomo, y no hay otro por el que pudiera ser.
        return (bound.len() == 1 && (donors.is_empty() || isocyanide(m, ligand))).then(String::new);
    }
    // Iguales en el ligando suelto: al unirse por uno dejan de serlo.
    let classes = orbits(alone);
    let place = |atom: usize| alone.index_of(m.atom_id(atom));
    let same = |a: usize, b: usize| matches!((place(a), place(b)), (Some(a), Some(b)) if classes.same(a, b));
    let alike = |a: usize, b: usize| same(a, b) || peers(b).into_iter().any(|b| b == a || same(a, b));
    let mut kinds: Vec<&str> = bound.iter().map(|atom| m.atom(*atom).element.as_str()).collect();
    kinds.sort_unstable();
    kinds.dedup();
    let mut out = Vec::new();
    for kind in kinds {
        let own: Vec<usize> = bound.iter().copied().filter(|atom| m.atom(*atom).element == kind).collect();
        let every: Vec<usize> = donors.iter().copied().filter(|atom| m.atom(*atom).element == kind).collect();
        let count = if own.len() > 1 { format!("^{{{}}}", own.len()) } else { String::new() };
        let cited: Option<Vec<String>> = own
            .iter()
            .map(|atom| locants.get(&m.atom_id(*atom)).filter(|at| !at.is_empty()).cloned())
            .collect();
        let uniform = every.iter().all(|atom| alike(*atom, own[0]));
        let symbols = if own.len() == every.len()
            || (uniform && (own.len() == 1 || every.iter().all(|atom| peers(own[0]).contains(atom))))
        {
            (0..own.len()).map(|at| format!("{kind}{}", "'".repeat(at))).collect()
        } else {
            let mut cited = cited?;
            cited.sort_by_key(|at| (at.trim_end_matches('\'').parse::<usize>().unwrap_or(0), at.clone()));
            cited.iter().map(|at| format!("{kind}^{{{at}}}")).collect::<Vec<_>>()
        };
        out.push(format!("κ{count}{}", symbols.join(",")));
    }
    Some(format!("-{}", out.join(",")))
}
