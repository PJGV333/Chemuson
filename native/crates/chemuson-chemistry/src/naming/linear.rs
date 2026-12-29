//! Moléculas que se nombran por su cadena de carbonos.

use std::collections::{BTreeMap, HashMap, VecDeque};

use chemuson_document::AtomId;

use super::render::{multiplier, render, Key, Show, Sub};
use super::substituents::{self as subs, joined, linear_alkyl};
use super::view::{Named, Rings, Set, Unsupported, View};
use super::Engine;

/// Grupo funcional que da el sufijo y los que quedan como prefijos.
pub struct Functional {
    kind: &'static str,
    suffix: &'static str,
    /// El que da el sufijo y, salvo en modo antiguo, los demás iguales.
    atoms: Vec<AtomId>,
    ignored: Set,
    prefixes: Vec<(&'static str, AtomId)>,
}

struct Occurrence {
    kind: &'static str,
    atom: AtomId,
    aux: Set,
    prefix: &'static str,
    suffix: &'static str,
}

/// La cadena de carbonos más larga dentro de `allowed`; entre iguales, la de
/// identificadores menores.
/// Jerarquía de los grupos característicos: cuanto menor, más manda. Es la
/// misma lista que decide el sufijo del nombre.
pub fn seniority(kind: &str) -> usize {
    match kind {
        "acid" | "sulfonic_acid" => 0,
        "carboxylate" | "sulfonate" => 1,
        "ester" => 2,
        "amide" => 3,
        "nitrile" => 4,
        "aldehyde" => 5,
        "ketone" => 6,
        "alcohol" | "thiol" => 7,
        _ => 8,
    }
}

/// La cadena principal: la más larga que además lleve el grupo que manda.
///
/// Con dos cadenas igual de largas, `longest_chain` se quedaba con la de
/// identificadores menores, que es el orden en que se dibujó la molécula: el
/// acetato de etilo salía «1-acetoxyethane» o «ethyl ethanoate» según por
/// dónde se hubiera empezado a dibujar. La IUPAC dice que la cadena principal
/// es la que lleva el grupo característico principal, y eso no depende del
/// dibujo.
pub fn main_chain(view: &View, allowed: impl Fn(AtomId) -> bool + Copy) -> Vec<AtomId> {
    pick(view, &allowed)
}

/// Lo de `main_chain`, con el filtro como objeto: así puede volver a llamarse
/// a sí misma con un filtro más estrecho sin que el compilador tenga que
/// fabricar una función nueva por cada cierre.
fn pick(view: &View, allowed: &dyn Fn(AtomId) -> bool) -> Vec<AtomId> {
    let first = longest_chain(view, allowed);
    if view.legacy || first.len() < 2 {
        return first;
    }
    let rank =
        |chain: &[AtomId]| functional_group(view, chain).map_or(usize::MAX, |group| seniority(group.kind));
    let best = rank(&first);
    // Un nitrilo que no manda se cita como prefijo «ciano-», y **ese prefijo
    // se lleva su carbono**: si además se deja en el esqueleto, el nombre
    // cuenta un carbono de más. `N#CCCC(=O)O` tiene cuatro carbonos y salía
    // «4-cyanobutanoic acid», que son cinco. El progenitor es propanoico.
    if best < seniority("nitrile") && first.iter().any(|atom| nitrile_carbon(view, *atom)) {
        let without = |atom: AtomId| allowed(atom) && !nitrile_carbon(view, atom);
        // El filtro nuevo deja fuera **todos** los carbonos de nitrilo, así
        // que la llamada de dentro ya no cumple la condición: no hay
        // recursión sin fin.
        let shorter = pick(view, &without);
        if !shorter.is_empty() {
            return shorter;
        }
    }
    if best == 0 {
        return first;
    }
    let mut chosen = (best, first);
    for chain in longest_chains(view, allowed, chosen.1.len()) {
        let rank = rank(&chain);
        if (rank, &chain) < (chosen.0, &chosen.1) {
            chosen = (rank, chain);
        }
    }
    chosen.1
}

/// Si este carbono es el de un nitrilo: triple enlace a un nitrógeno que no
/// se une a nada más.
fn nitrile_carbon(view: &View, atom: AtomId) -> bool {
    if !view.is(atom, "C") {
        return false;
    }
    view.heavy(atom)
        .into_iter()
        .any(|other| view.is(other, "N") && view.order(atom, other) == 3 && view.heavy(other) == [atom])
}

/// Todas las cadenas de esa longitud, cada una en su forma canónica.
fn longest_chains(view: &View, allowed: impl Fn(AtomId) -> bool, length: usize) -> Vec<Vec<AtomId>> {
    let carbons: Vec<AtomId> = view.atoms().filter(|a| allowed(*a) && view.is(*a, "C")).collect();
    let inside: Set = carbons.iter().copied().collect();
    let mut found: Vec<Vec<AtomId>> = Vec::new();
    for start in &carbons {
        let mut from = HashMap::from([(*start, (*start, 1usize))]);
        let mut queue = VecDeque::from([*start]);
        while let Some(node) = queue.pop_front() {
            if from[&node].1 == length {
                let mut path = vec![node];
                while path[path.len() - 1] != *start {
                    path.push(from[&path[path.len() - 1]].0);
                }
                let reversed: Vec<AtomId> = path.iter().rev().copied().collect();
                let canon = path.min(reversed);
                if !found.contains(&canon) {
                    found.push(canon);
                }
                continue;
            }
            for next in view.inside(node, &inside) {
                let length = from[&node].1;
                from.entry(next).or_insert_with(|| {
                    queue.push_back(next);
                    (node, length + 1)
                });
            }
        }
    }
    found
}

pub fn longest_chain(view: &View, allowed: impl Fn(AtomId) -> bool) -> Vec<AtomId> {
    let mut carbons: Vec<AtomId> = view.atoms().filter(|a| allowed(*a) && view.is(*a, "C")).collect();
    carbons.sort_unstable();
    let inside: Set = carbons.iter().copied().collect();
    let mut best: Vec<AtomId> = Vec::new();
    for start in carbons {
        let mut from = HashMap::from([(start, (start, 1usize))]);
        let mut queue = VecDeque::from([start]);
        while let Some(node) = queue.pop_front() {
            let length = from[&node].1;
            if length >= best.len() {
                let mut path = vec![node];
                while path[path.len() - 1] != start {
                    path.push(from[&path[path.len() - 1]].0);
                }
                let reversed: Vec<AtomId> = path.iter().rev().copied().collect();
                let canon = path.min(reversed);
                if length > best.len() || canon < best {
                    best = canon;
                }
            }
            for next in view.inside(node, &inside) {
                from.entry(next).or_insert_with(|| {
                    queue.push_back(next);
                    (node, length + 1)
                });
            }
        }
    }
    best
}

fn locant(chain: &[AtomId], atom: AtomId) -> Option<usize> {
    chain.iter().position(|id| *id == atom).map(|index| index + 1)
}

pub fn functional_group(view: &View, chain: &[AtomId]) -> Option<Functional> {
    let set: Set = chain.iter().copied().collect();
    // En una cadena de un solo carbono no hay vecino dentro de la cadena: el
    // extremo está a cero. Sin esto, el metanal y el ácido metanoico se
    // quedaban sin nombre. En modo antiguo se conserva lo que daba Python.
    let terminal = usize::from(chain.len() > 1 || view.legacy);
    // Con dos nitrógenos sustituidos en la misma cadena, el nombre sólo
    // sabría citar lo que cuelga del primero, así que no se pone el sufijo
    // de amina: antes de decir media verdad, el motor se queda como estaba.
    let substituted_amines = chain
        .iter()
        .flat_map(|atom| view.heavy(*atom))
        .filter(|other| {
            !set.contains(other)
                && view.is(*other, "N")
                && view.charge(*other) == 0
                && view.heavy(*other).len() > 1
        })
        .count();
    let mut found: Vec<Occurrence> = Vec::new();
    let mut add = |kind, atom, aux: Vec<AtomId>, prefix, suffix| {
        let same = |o: &Occurrence| (o.kind, o.atom, o.prefix, o.suffix) == (kind, atom, prefix, suffix);
        if !found.iter().any(same) {
            found.push(Occurrence { kind, atom, aux: aux.into_iter().collect(), prefix, suffix });
        }
    };
    for &atom in chain {
        let in_chain = view.inside(atom, &set).len();
        let outside: Vec<AtomId> = view.heavy(atom).into_iter().filter(|n| !set.contains(n)).collect();
        let carbonyl = joined(view, atom, &outside, "O", 2);
        let oxygens = joined(view, atom, &outside, "O", 1);
        let nitriles = joined(view, atom, &outside, "N", 3);
        let nitrogens = joined(view, atom, &outside, "N", 1);
        let mut acid = None;
        if let ([double], [single]) = (carbonyl.as_slice(), oxygens.as_slice()) {
            let hydrogens = view.hydrogens(*single);
            if view.heavy(*single).len() == 1 && in_chain == terminal {
                if hydrogens >= 1 {
                    add("acid", atom, vec![*double, *single], "carboxy", "oic acid");
                    acid = Some(*single);
                } else if view.charge(*single) <= -1 {
                    add("carboxylate", atom, vec![*double, *single], "carboxylate", "oate");
                    acid = Some(*single);
                }
            }
        }
        if (carbonyl.len(), in_chain) == (1, terminal) {
            let double = &carbonyl[0];
            let bridging =
                |o: &&AtomId| Some(**o) != acid && view.hydrogens(**o) == 0 && view.heavy(**o).len() == 2;
            if let Some(single) = oxygens.iter().find(bridging) {
                add("ester", atom, vec![*double, *single], "alkoxycarbonyl", "oate");
            }
            if let Some(&nitrogen) = nitrogens.first() {
                let prefix = if view.heavy(nitrogen).len() == 1 { "amido" } else { "acylamido" };
                add("amide", atom, vec![*double, nitrogen], prefix, "amide");
            }
        }
        for sulfur in joined(view, atom, &outside, "S", 1) {
            if let Some(group) = subs::sulfonic(view, sulfur, &set) {
                let aux = group.atoms.into_iter().collect();
                if group.is_acid {
                    add("sulfonic_acid", atom, aux, "sulfo", "sulfonic acid");
                } else {
                    add("sulfonate", atom, aux, "sulfo", "sulfonate");
                }
            }
        }
        if let ([double], 1) = (carbonyl.as_slice(), outside.len()) {
            if in_chain == terminal {
                add("aldehyde", atom, vec![*double], "oxo", "al");
            } else if in_chain == 2 {
                add("ketone", atom, vec![*double], "oxo", "one");
            }
        }
        if let ([nitrogen], 1) = (nitriles.as_slice(), outside.len()) {
            if in_chain == terminal {
                add("nitrile", atom, vec![*nitrogen], "cyano", "nitrile");
            }
        }
        // El nitrógeno de una amida ya está contado en el sufijo: volver a
        // citarlo como «amino» daba «1-aminoethanamide» en vez de
        // «ethanamide». En modo antiguo se conserva, porque ese modo
        // reproduce lo que daba la versión en Python.
        let amide_nitrogen = (!view.legacy && carbonyl.len() == 1 && in_chain == terminal)
            .then(|| nitrogens.first().copied())
            .flatten();
        for &next in outside
            .iter()
            .filter(|n| Some(**n) != acid && Some(**n) != amide_nitrogen && view.order(atom, **n) == 1)
        {
            let (kind, prefix, suffix) = match view.element(next) {
                "O" if !view.has_radical(next) => ("alcohol", "hydroxy", "ol"),
                "N" => ("amine", "amino", "amine"),
                "S" => ("thiol", "mercapto", "thiol"),
                _ => continue,
            };
            // Una amina secundaria o terciaria también es una amina: la
            // dimetilamina y la trietilamina se quedaban sin nombre porque el
            // sufijo sólo se ponía con el nitrógeno libre. Se acepta cuando
            // lo que lleva el nitrógeno se sabe nombrar; si no, se deja como
            // estaba.
            let substituted = !view.legacy
                && kind == "amine"
                && substituted_amines == 1
                && view.charge(next) == 0
                && view.heavy(next).len() > 1
                && nameable_rest(view, next, atom);
            if (view.hydrogens(next) >= 1 && view.heavy(next).len() == 1) || substituted {
                add(kind, atom, vec![next], prefix, suffix);
            }
        }
    }
    let place = |atom: AtomId| locant(chain, atom).unwrap_or(999);
    let rank = seniority;
    let primary = (0..found.len()).min_by_key(|i| (rank(found[*i].kind), place(found[*i].atom)))?;
    let several = !view.legacy && !matches!(found[primary].kind, "ester" | "amide");
    let named: Vec<usize> = (0..found.len())
        .filter(|i| *i == primary || several && found[*i].kind == found[primary].kind)
        .collect();
    let mut prefixes: Vec<(&'static str, AtomId)> = found
        .iter()
        .enumerate()
        .filter(|(i, _)| !named.contains(i))
        .map(|(_, o)| (o.prefix, o.atom))
        .collect();
    prefixes.sort_by_key(|(name, atom)| (place(*atom), *name));
    Some(Functional {
        kind: found[primary].kind,
        suffix: found[primary].suffix,
        atoms: named.iter().map(|i| found[*i].atom).collect(),
        ignored: found.iter().flat_map(|o| o.aux.iter().copied()).collect(),
        prefixes,
    })
}

fn unsaturations(view: &View, chain: &[AtomId]) -> Named<Vec<(i32, usize)>> {
    let mut found = Vec::new();
    for (index, pair) in chain.windows(2).enumerate() {
        match view.order(pair[0], pair[1]) {
            1 => {}
            order @ (2 | 3) => found.push((order, index + 1)),
            _ => return Err(Unsupported),
        }
    }
    Ok(found)
}

fn on_chain(view: &View, chain: &[AtomId], ignored: &Set, rings: Option<&Rings>) -> Named<Vec<Sub>> {
    let set: Set = chain.iter().copied().collect();
    let mut found = Vec::new();
    for (index, &atom) in chain.iter().enumerate() {
        for &next in view.neighbors(atom).iter().filter(|n| !ignored.contains(n) && !set.contains(n)) {
            let element = view.element(next);
            let name = match element {
                "H" => match subs::isotope(view, next) {
                    Some(name) => name,
                    None => continue,
                },
                "C" => match subs::cyano(view, next, &set)
                    .or_else(|| subs::amide(view, next, &set))
                    .or_else(|| subs::halomethyl(view, next, &set))
                    .or_else(|| subs::ring(view, next, &set, rings))
                {
                    Some(name) => name,
                    None => subs::alkyl_name(view, next, &set)?,
                },
                "O" => match subs::oxyl(view, next, &set)
                    .or_else(|| subs::peroxy(view, next, &set))
                    .or_else(|| subs::ester(view, next, &set))
                {
                    Some(name) => name,
                    None => subs::alkoxy(view, next, &set)?.ok_or(Unsupported)?,
                },
                "N" => match subs::azido(view, next, &set).or_else(|| subs::amide(view, next, &set)) {
                    Some(name) => name,
                    None => match subs::nitro(view, next, &set)? {
                        Some(name) => name,
                        None => subs::amino(view, next, &set)?.ok_or(Unsupported)?,
                    },
                },
                "S" => subs::sulfur(view, next, &set)?,
                _ => subs::halogen(element).ok_or(Unsupported)?.to_owned(),
            };
            let name = subs::attached(view, atom, next, name)?;
            found.push(Sub::new(name, index + 1));
        }
    }
    Ok(found)
}

/// Con un bencilo en un extremo, el carbono de unión pasa al sustituyente.
fn without_linker(view: &View, chain: &[AtomId], rings: &Rings) -> Vec<AtomId> {
    let set: Set = chain.iter().copied().collect();
    let is_linker = |atom: AtomId| {
        let around = view.heavy(atom);
        let outside: Vec<AtomId> = around.iter().copied().filter(|n| !set.contains(n)).collect();
        around.len() == 2
            && outside.len() == 1
            && rings
                .of(outside[0])
                .any(|ring| rings.kind(ring) == Some("benzene") && chain.len() - 1 > ring.len())
    };
    match chain {
        [first, rest @ ..] if !rest.is_empty() && is_linker(*first) => rest.to_vec(),
        [rest @ .., last] if !rest.is_empty() && is_linker(*last) => rest.to_vec(),
        _ => chain.to_vec(),
    }
}

fn unsaturated(list: &[(i32, usize)], terminal_e: bool) -> Named<(String, bool)> {
    let mut blocks = Vec::new();
    let mut many = false;
    let has_triple = list.iter().any(|(order, _)| *order == 3);
    for (order, base) in [(2, "en"), (3, "yn")] {
        let locants: Vec<String> =
            list.iter().filter(|(o, _)| *o == order).map(|(_, l)| l.to_string()).collect();
        if locants.is_empty() {
            continue;
        }
        many |= locants.len() > 1;
        let prefix = if locants.len() == 1 { "" } else { multiplier(locants.len())? };
        let end = if terminal_e && (order == 3 || !has_triple) { "e" } else { "" };
        blocks.push(format!("{}-{prefix}{base}{end}", locants.join(",")));
    }
    Ok((blocks.join("-"), many))
}

/// Nombre de la cadena con sus insaturaciones y su sufijo en esas posiciones.
pub fn parent_name(
    length: usize,
    double: &[(i32, usize)],
    suffix: Option<(&str, &[usize])>,
    bare: bool,
) -> Named<String> {
    let parent = subs::alkane(length).ok_or(Unsupported)?;
    let ending = suffix.map(|(name, _)| name);
    let several = suffix.is_some_and(|(_, at)| at.len() > 1);
    let count = if several { multiplier(suffix.map_or(0, |(_, at)| at.len()))? } else { "" };
    // La «e» final cae sólo ante vocal: «thiol» empieza por consonante, así
    // que es «methanethiol» y no «methanthiol».
    let keeps_e = several
        || matches!(ending, None | Some("nitrile" | "sulfonic acid" | "sulfonate"))
        || (bare && ending == Some("thiol"));
    let base = if double.is_empty() {
        if keeps_e {
            parent.clone()
        } else {
            parent.trim_end_matches('e').to_owned()
        }
    } else {
        let terminal_e =
            several || matches!(ending, None | Some("nitrile")) || (bare && ending == Some("thiol"));
        let (text, many) = unsaturated(double, terminal_e)?;
        let root = parent.trim_end_matches("ane");
        format!("{root}{}-{text}", if many && !root.ends_with('a') { "a" } else { "" })
    };
    Ok(match suffix {
        None => base,
        Some(("sulfonic acid" | "sulfonate", at)) if several || at != [1] => return Err(Unsupported),
        Some((
            name @ ("al" | "oic acid" | "oate" | "nitrile" | "amide" | "sulfonic acid" | "sulfonate"),
            at,
        )) => {
            if at[0] != 1 || at.len() > 2 || several && at[1] != length {
                return Err(Unsupported);
            }
            format!("{base}{count}{name}")
        }
        // Un metano no tiene más posición que la uno: «methan-1-ol» sobra.
        Some((_, [1])) if bare && length == 1 => {
            format!("{base}{count}{ending}", ending = ending.unwrap_or(""))
        }
        Some((name, at)) => {
            let at: Vec<String> = at.iter().map(usize::to_string).collect();
            format!("{base}-{}-{count}{name}", at.join(","))
        }
    })
}

/// Si lo que cuelga del nitrógeno de una amina se sabe citar como `N-metilo`
/// o `N,N-dimetilo`. Es lo mismo que sabe hacer `unnamed_rest`.
fn nameable_rest(view: &View, nitrogen: AtomId, atom: AtomId) -> bool {
    let blocked = Set::from([nitrogen]);
    let lengths: Option<Vec<usize>> = view
        .heavy(nitrogen)
        .into_iter()
        .filter(|other| *other != atom)
        .map(|other| linear_alkyl(view, other, &blocked).ok())
        .collect();
    match lengths.as_deref() {
        Some([one]) => subs::alkyl(*one).is_some(),
        Some([one, other]) => one == other && subs::alkyl(*one).is_some(),
        _ => false,
    }
}

/// Átomos del sufijo que no son de la cadena.
fn suffix_size(suffix: &str) -> usize {
    match suffix {
        "oic acid" | "oate" | "amide" => 2,
        "sulfonic acid" | "sulfonate" => 4,
        _ => 1,
    }
}

/// Lo que el éster o la amida llevan al otro lado, y cuántos átomos son. El
/// recuento de `render` avisa si algo queda sin nombrar.
fn unnamed_rest(view: &View, func: &Functional, chain: &[AtomId]) -> Option<(String, usize)> {
    let atom = func.atoms[0];
    let element = match func.kind {
        "ester" => "O",
        "amide" | "amine" => "N",
        _ => return None,
    };
    let outside: Vec<AtomId> = view.heavy(atom).into_iter().filter(|n| !chain.contains(n)).collect();
    let bridge = *joined(view, atom, &outside, element, 1).first()?;
    let blocked = Set::from([bridge]);
    let lengths: Named<Vec<usize>> = view
        .heavy(bridge)
        .into_iter()
        .filter(|n| *n != atom)
        .map(|n| linear_alkyl(view, n, &blocked))
        .collect();
    let lengths = lengths.ok()?;
    let names: Vec<&str> = lengths.iter().filter_map(|n| subs::alkyl(*n)).collect();
    let text = match (element, names.as_slice()) {
        ("O", [one]) => format!("{one} "),
        ("N", [one]) => format!("N-{one}"),
        ("N", [one, other]) if one == other => format!("N,N-di{one}"),
        _ => return None,
    };
    Some((text, lengths.iter().sum()))
}

impl Engine<'_> {
    pub fn linear(&self, chain: Option<&[AtomId]>, rings: Option<&Rings>) -> Named<String> {
        let view = self.view;
        if rings.is_none() && !view.is_acyclic() {
            return Err(Unsupported);
        }
        const ELEMENTS: [&str; 12] = ["C", "H", "F", "Cl", "Br", "I", "O", "N", "S", "P", "Si", "B"];
        if view.atoms().any(|atom| !ELEMENTS.contains(&view.element(atom))) {
            return Err(Unsupported);
        }
        let mut chain = match chain {
            Some(chain) => chain.to_vec(),
            None => main_chain(view, |_| true),
        };
        if chain.is_empty() {
            return Err(Unsupported);
        }
        let func = functional_group(view, &chain);
        if chain.len() == 1 && !view.legacy && func.as_ref().is_some_and(|f| f.kind != "alcohol") {
            // Un carbono suelto unido a un anillo no es una cadena con sufijo.
            if rings.is_some() {
                return Err(Unsupported);
            }
        }
        let ignored = func.as_ref().map(|f| f.ignored.clone()).unwrap_or_default();
        let double = unsaturations(view, &chain)?;
        if let (Some(rings), None, true) = (rings, &func, double.is_empty()) {
            chain = without_linker(view, &chain, rings);
        }
        let prefixes = func.as_ref().map(|f| f.prefixes.clone()).unwrap_or_default();
        let named = |chain: &[AtomId]| -> Named<(Key, Vec<Sub>)> {
            let mut found = on_chain(view, chain, &ignored, rings)?;
            found.extend(
                prefixes.iter().filter_map(|(name, atom)| Some(Sub::new(*name, locant(chain, *atom)?))),
            );
            let primary: Vec<usize> =
                func.iter().flat_map(|f| f.atoms.iter().filter_map(|a| locant(chain, *a))).collect();
            let bonds = unsaturations(view, chain)?.into_iter().map(|(_, at)| at).collect();
            Ok((Key::new(view, primary, bonds, &found), found))
        };
        let reversed: Vec<AtomId> = chain.iter().rev().copied().collect();
        let (forward, backward) = (named(&chain)?, named(&reversed)?);
        let mut found = forward.1;
        if backward.0 < forward.0 {
            (chain, found) = (reversed, backward.1);
        }
        for (index, &atom) in chain.iter().enumerate() {
            found.extend(subs::isotope(view, atom).map(|name| Sub::new(name, index + 1)));
        }
        // La cadena ya está en el sentido que gana: ese es el número que cada
        // átomo tiene en el nombre.
        view.number(chain.iter().enumerate().map(|(index, atom)| (*atom, index + 1)));
        if prefixes.iter().any(|(name, _)| matches!(*name, "alkoxycarbonyl" | "acylamido")) {
            view.vaguely(());
        }
        let suffix = func.as_ref().map(|f| {
            let mut at: Vec<usize> = f.atoms.iter().filter_map(|atom| locant(&chain, *atom)).collect();
            at.sort_unstable();
            (f.suffix, at)
        });
        let double = unsaturations(view, &chain)?;
        let parent = parent_name(
            chain.len(),
            &double,
            suffix.as_ref().map(|(name, at)| (*name, at.as_slice())),
            !view.legacy,
        )?;
        let rest = func.as_ref().filter(|_| !view.legacy).and_then(|f| unnamed_rest(view, f, &chain));
        let counted = chain.len()
            + suffix.map_or(0, |(name, at)| at.len() * suffix_size(name))
            + rest.as_ref().map_or(0, |(_, size)| *size);
        // En un metano no hay más posición que la uno: «1-nitromethane» no
        // es un nombre, es un localizador de adorno.
        let locants = if chain.len() == 1 && !view.legacy { Show::Never } else { Show::Always };
        let mut name = render(view, &found, (&parent, counted), locants, &self.descriptors(&chain))?;
        if let Some((rest, _)) = rest {
            let dash = rest.starts_with('N') && name.starts_with(|c: char| c.is_ascii_digit() || c == '(');
            name = format!("{rest}{}{name}", if dash { "-" } else { "" });
        }
        self.radical(&chain, &found, name)
    }

    fn radical(&self, chain: &[AtomId], found: &[Sub], name: String) -> Named<String> {
        let view = self.view;
        let radicals: Vec<AtomId> = view.atoms().filter(|atom| view.has_radical(*atom)).collect();
        if radicals.is_empty() || found.iter().any(|sub| sub.name == "oxyl") {
            return Ok(name);
        }
        if !radicals.iter().all(|atom| chain.contains(atom)) {
            return Err(Unsupported);
        }
        view.vaguely(());
        Ok(match name.strip_suffix('e') {
            Some(stem) => format!("{stem}yl"),
            None => format!("{name}-yl"),
        })
    }

    /// R/S y E/Z de la cadena según RDKit o, si no puede, según lo anotado.
    fn descriptors(&self, chain: &[AtomId]) -> Vec<String> {
        let found = (self.ask)(chain);
        let is_basic = |text: &String| {
            text.ends_with(['R', 'S', 'E', 'Z']) && text.starts_with(|c: char| c.is_ascii_digit())
        };
        let mut all: Vec<String> = Vec::new();
        if !found.iter().any(is_basic) {
            let at: BTreeMap<AtomId, usize> = chain.iter().enumerate().map(|(i, id)| (*id, i + 1)).collect();
            for (atom, place) in &at {
                if let Some(label @ ("R" | "S")) =
                    self.view.graph.atom(*atom).and_then(|atom| atom.stereo_cip.as_deref())
                {
                    all.push(format!("{place}{label}"));
                }
            }
            for bond in self.view.graph.bonds() {
                if let (Some(a), Some(b), Some(label @ ("E" | "Z"))) =
                    (at.get(&bond.a1_id), at.get(&bond.a2_id), bond.stereo_ez.as_deref())
                {
                    all.push(format!("{}{label}", a.min(b)));
                }
            }
        }
        all.extend(found);
        let mut seen = std::collections::HashSet::new();
        all.retain(|text| seen.insert(text.clone()));
        all
    }
}
