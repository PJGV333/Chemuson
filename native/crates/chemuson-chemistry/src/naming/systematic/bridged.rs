//! Los sistemas fusionados con puentes (P-25.4): 1,4-metanonaftaleno, 9,10-[1,2]bencenoantraceno.
//!
//! Se quitan del sistema los menos puentes que dejan uno fusionado con nombre, y se devuelven con el suyo
//! delante. Los puentes son divalentes, unidos por enlaces sencillos: cadenas de carbono, un heteroátomo,
//! dos iguales seguidos, las mezclas de esas cosas y el benceno. Lo que no se pueda decir así se queda con
//! su nombre de von Baeyer.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use super::cover::Order;
use super::fusion::Namer;
use super::layout::{Fused, Numbering};
use super::skeleton::{Fixed, Frame, Hydride, Web, REPLACEMENT};
use super::words::{root, times, Label};

/// Cuántos puentes se quitan como mucho, y cuántos sistemas se prueban.
const MOST: usize = 4;
const TRIES: usize = 600;
/// Los anillos mínimos que se miran: un sistema que tenga más no se nombra por puentes.
const FACES: usize = 4_096;
/// El trabajo de colocar y repartir anillos que vale por un intento más.
const EACH: usize = 2_000;

/// Un trozo que se puede quitar: sus átomos de dentro, seguidos, y las cabezas de las que sale.
#[derive(Clone)]
struct Bridge {
    inner: Vec<usize>,
    ends: [usize; 2],
    /// Si es un benceno, y qué lugar ocupa en él la segunda unión contando la primera como 1.
    benzene: Option<usize>,
    /// El anillo de dobles alternos que cruza entero, si lo hay: entonces da igual cuál de sus dos
    /// repartos esté dibujado.
    shared: Option<Vec<usize>>,
    /// El otro lado de ese anillo, si para el esqueleto es igual: se busca con uno y se numera con los dos.
    twin: Option<Vec<usize>>,
    /// Si el dibujo trae el otro reparto: los dobles del puente son los sencillos de la hoja.
    turned: bool,
}

pub struct Bonds<'a> {
    pub order: &'a dyn Fn(usize, usize) -> i32,
    /// Los anillos del sistema entero.
    pub rings: &'a [Vec<usize>],
}

/// Las numeraciones del sistema con puentes, o nada si no se sabe nombrar así.
pub fn frames(web: &Web, bonds: &Bonds) -> Vec<Frame> {
    let all = candidates(web, bonds);
    let mut tries = 0;
    for count in 1..=MOST.min(all.len()) {
        let mut best: Option<(Key, Vec<Frame>)> = None;
        let mut chosen = Vec::new();
        if !choose(web, &all, count, 0, &mut chosen, &mut tries, &mut |chosen, kept, name, ways, row| {
            let Some((key, frames)) = written(web, bonds, chosen, kept, name, ways, row) else { return };
            match best.as_ref().map(|old| key.cmp(&old.0)) {
                Some(std::cmp::Ordering::Greater) => {}
                Some(std::cmp::Ordering::Equal) => best.as_mut().into_iter().for_each(|old| {
                    old.1.extend(frames.iter().cloned());
                }),
                _ => best = Some((key, frames)),
            }
        }) {
            return Vec::new();
        }
        if let Some((_, mut frames)) = best {
            let mut seen: Vec<Frame> = Vec::new();
            frames.retain(|one| {
                let new = !seen.contains(one);
                if new {
                    seen.push(one.clone());
                }
                new
            });
            return frames;
        }
    }
    Vec::new()
}

/// Todo lo que puede ser un puente: los tramos sin ramas entre dos cabezas, y los bencenos unidos por dos
/// de sus átomos.
fn candidates(web: &Web, bonds: &Bonds) -> Vec<Bridge> {
    let single = |a: usize, b: usize| (bonds.order)(a, b) == 1;
    // Los anillos en que se alternan: en ellos se pueden cambiar todos a la vez.
    let alternate = |ring: &&Vec<usize>| {
        let order = |at: usize| (bonds.order)(ring[at], ring[(at + 1) % ring.len()]);
        ring.len() == 6 && (0..6).all(|at| (1..=2).contains(&order(at)) && order(at) != order((at + 1) % 6))
    };
    let even: Vec<&Vec<usize>> = bonds.rings.iter().filter(alternate).collect();
    let mut out = Vec::new();
    for head in (0..web.near.len()).filter(|a| web.near[*a].len() > 2) {
        for first in web.near[head].iter().filter(|a| web.near[**a].len() == 2) {
            let mut path = vec![head, *first];
            while web.near[path[path.len() - 1]].len() == 2 {
                let (last, before) = (path[path.len() - 1], path[path.len() - 2]);
                let Some(next) = web.near[last].iter().find(|one| **one != before) else { break };
                path.push(*next);
            }
            let size = path.len();
            let (start, end) = (path[0], path[size - 1]);
            let free = single(start, path[1]) && single(end, path[size - 2]);
            let held = !single(start, path[1]) && !single(end, path[size - 2]);
            let shared =
                even.iter().find(|ring| path.iter().all(|a| ring.contains(a))).map(|one| one.to_vec());
            let turned = held && shared.is_some();
            // Un anillo fusionado por un lado no es un puente: quitarlo es quitar un anillo del sistema.
            let beside = shared.is_some() && web.near[start].contains(&end);
            if start < end && (free || turned) && !beside {
                let inner = path[1..size - 1].to_vec();
                let other = |ring: &Vec<usize>| -> Option<Vec<usize>> {
                    let at = ring.iter().position(|a| *a == start)?;
                    let round: Vec<usize> = (1..ring.len()).map(|by| ring[(at + by) % ring.len()]).collect();
                    let cut = round.iter().position(|a| *a == end)?;
                    let (near, mut far) = (round[..cut].to_vec(), round[cut + 1..].to_vec());
                    far.reverse();
                    let far = if near == inner { far } else { near };
                    let plain = |a: &usize| web.near[*a].len() == 2;
                    let same = far.iter().map(|a| web.z[*a]).eq(inner.iter().map(|a| web.z[*a]));
                    (same && far.iter().all(plain)).then_some(far)
                };
                let twin = shared.as_ref().and_then(other);
                // De los dos lados iguales se queda uno: el otro sale de él.
                if twin.as_ref().is_some_and(|twin| twin < &inner) {
                    continue;
                }
                out.push(Bridge { inner, ends: [start, end], benzene: None, shared, twin, turned });
            }
        }
    }
    for ring in bonds.rings.iter().filter(|ring| ring.len() == 6 && ring.iter().all(|a| web.z[*a] == 6)) {
        let heads: Vec<usize> = (0..6).filter(|at| web.near[ring[*at]].len() == 3).collect();
        let doubles = (0..6).filter(|at| (bonds.order)(ring[*at], ring[(at + 1) % 6]) == 2).count();
        let [one, two] = heads[..] else { continue };
        let outside = |at: usize| web.near[ring[at]].iter().copied().find(|a| !ring.contains(a));
        let (Some(a), Some(b)) = (outside(one), outside(two)) else { continue };
        if doubles != 3 || a == b || !single(ring[one], a) || !single(ring[two], b) {
            continue;
        }
        let inner: Vec<usize> = (0..6).map(|step| ring[(one + step) % 6]).collect();
        out.push(Bridge {
            inner,
            ends: [a, b],
            benzene: Some(two - one + 1),
            shared: None,
            twin: None,
            turned: false,
        });
    }
    // Por su tamaño y no por el orden del dibujo: los pequeños dejan más átomos en el sistema.
    out.sort_by_key(|one| (one.benzene.is_some(), one.inner.len()));
    out
}

type Found<'a> = dyn FnMut(&[Bridge], &[usize], &str, &[Numbering], usize) + 'a;

/// Prueba todas las maneras de quitar `count` puentes. Contesta si acabó dentro de lo permitido.
fn choose(
    web: &Web,
    all: &[Bridge],
    count: usize,
    from: usize,
    chosen: &mut Vec<Bridge>,
    tries: &mut usize,
    found: &mut Found,
) -> bool {
    if count == 0 {
        *tries += 1;
        if *tries > TRIES || (web.stop)() {
            return false;
        }
        if let Some((kept, name, ways, row)) = left(web, chosen, tries) {
            // Cambiar un puente por su gemelo no cambia el nombre, sólo de quién es cada número.
            for (chosen, kept) in twins(chosen, &kept) {
                found(&chosen, &kept, &name, &ways, row);
            }
        }
        return true;
    }
    for at in from..all.len() {
        let one = &all[at];
        // Independientes: ninguno sale de otro.
        let apart = chosen.iter().all(|other| {
            let touches =
                |a: &Bridge, b: &Bridge| a.ends.iter().chain(&a.inner).any(|atom| b.inner.contains(atom));
            // Dos anillos pegados no siempre se pueden cambiar los dos.
            let tied = (one.turned || other.turned)
                && one.shared.iter().flatten().any(|atom| other.shared.iter().flatten().any(|b| b == atom));
            !touches(one, other) && !touches(other, one) && !tied
        });
        if apart {
            chosen.push(one.clone());
            let inside = choose(web, all, count - 1, at + 1, chosen, tries, found);
            chosen.pop();
            if !inside {
                return false;
            }
        }
    }
    true
}

/// Las maneras de elegir un lado en cada puente que tiene dos iguales, con lo que queda en cada una.
fn twins(chosen: &[Bridge], kept: &[usize]) -> Vec<(Vec<Bridge>, Vec<usize>)> {
    let mut all = vec![(chosen.to_vec(), kept.to_vec())];
    for (at, one) in chosen.iter().enumerate() {
        let Some(twin) = &one.twin else { continue };
        for (mut chosen, mut kept) in all.clone() {
            for atom in &mut kept {
                if let Some(place) = twin.iter().position(|other| other == atom) {
                    *atom = one.inner[place];
                }
            }
            chosen[at].inner = twin.clone();
            // Dos dobles enfrentados a dos sencillos: los dos lados no se dibujan nunca igual.
            chosen[at].turned = !one.turned;
            all.push((chosen, kept));
        }
    }
    all
}

type Left = (Vec<usize>, String, Vec<Numbering>, usize);

/// Lo que queda sin los puentes, si es un sistema fusionado con nombre: sus átomos, y lo demás con los
/// índices de esa lista.
fn left(web: &Web, chosen: &[Bridge], tries: &mut usize) -> Option<Left> {
    let gone: BTreeSet<usize> = chosen.iter().flat_map(|one| one.inner.iter().copied()).collect();
    let kept: Vec<usize> = (0..web.near.len()).filter(|a| !gone.contains(a)).collect();
    let place: BTreeMap<usize, usize> = kept.iter().enumerate().map(|(at, a)| (*a, at)).collect();
    let near: Vec<Vec<usize>> =
        kept.iter().map(|a| web.near[*a].iter().filter_map(|b| place.get(b).copied()).collect()).collect();
    if near.iter().any(|one: &Vec<usize>| !(2..=3).contains(&one.len())) {
        return None;
    }
    let edges = near.iter().map(Vec::len).sum::<usize>() / 2;
    let count = (edges + 1).checked_sub(kept.len())?;
    let rings = small_rings(&near, count)?;
    if count < 2 || rings.iter().filter(|ring| ring.len() > 4).count() < 2 {
        return None;
    }
    let z: Vec<u8> = kept.iter().map(|a| web.z[*a]).collect();
    let system = Fused::new(z, near, rings, web.stop)?;
    let named = Namer::new(&system).name();
    // Un sistema grande cuesta por muchos pequeños.
    *tries += system.worked() / EACH;
    let (name, ways) = named?;
    let row = system.numbered(system.whole()).map_or(0, |one| one.row);
    Some((kept, name, ways, row))
}

/// Los anillos del sistema: de cada enlace, los más cortos que pasan por él, y de ellos los que no salen de
/// otros menores. En uno fusionado plano son justo sus caras.
fn small_rings(near: &[Vec<usize>], count: usize) -> Option<Vec<Vec<usize>>> {
    let mut bonds: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (a, list) in near.iter().enumerate() {
        for b in list.iter().filter(|b| **b > a) {
            let at = bonds.len();
            bonds.insert((a, *b), at);
        }
    }
    let mut all: BTreeSet<(usize, Vec<usize>)> = BTreeSet::new();
    for (start, end) in bonds.keys() {
        // Todos los caminos más cortos de una punta a la otra sin pasar por el enlace.
        let mut far = vec![usize::MAX; near.len()];
        far[*end] = 0;
        let mut line = std::collections::VecDeque::from([*end]);
        while let Some(at) = line.pop_front() {
            for next in near[at].iter().filter(|next| (at, **next) != (*end, *start)) {
                if far[*next] == usize::MAX {
                    far[*next] = far[at] + 1;
                    line.push_back(*next);
                }
            }
        }
        if far[*start] == usize::MAX {
            return None;
        }
        let mut open = vec![vec![*start]];
        while let Some(path) = open.pop() {
            let last = path[path.len() - 1];
            if last == *end {
                let mut ring = path;
                let low = ring.iter().enumerate().min_by_key(|(_, a)| **a).map_or(0, |(at, _)| at);
                ring.rotate_left(low);
                if ring[1] > ring[ring.len() - 1] {
                    ring[1..].reverse();
                }
                all.insert((ring.len(), ring));
                // Un macrociclo de para-fenilenos tiene dos caminos por cada uno: se multiplican.
                if all.len() > FACES {
                    return None;
                }
                continue;
            }
            let on = near[last].iter().filter(|b| far[**b] + 1 == far[last] && (last, **b) != (*start, *end));
            open.extend(on.map(|b| [&path[..], &[*b]].concat()));
            if open.len() > 64 {
                return None;
            }
        }
    }
    // Independientes entre sí, los cortos primero (eliminación sobre los enlaces de cada uno).
    let mut rows: Vec<BTreeSet<usize>> = Vec::new();
    let mut out = Vec::new();
    for (_, ring) in all {
        let mut row: BTreeSet<usize> = (0..ring.len())
            .map(|at| {
                let (a, b) = (ring[at], ring[(at + 1) % ring.len()]);
                bonds[&(a.min(b), a.max(b))]
            })
            .collect();
        for other in &rows {
            if other.first().is_some_and(|pivot| row.contains(pivot)) {
                row = row.symmetric_difference(other).copied().collect();
            }
        }
        if !row.is_empty() {
            rows.push(row);
            out.push(ring);
        }
        if out.len() == count {
            return Some(out);
        }
    }
    None
}

/// P-25.4.3.4.2 y P-25.4.3.3: los anillos ya son los más; luego más átomos, menos heteroátomos, el sistema
/// más antiguo, y los localizadores de los puentes, juntos y en el orden en que se citan.
/// Al final, cuantos menos dobles en los puentes, más en el sistema.
type Key = (Reverse<usize>, usize, Senior, Vec<Label>, Vec<Label>, usize);
type Senior = (Vec<usize>, Vec<Reverse<usize>>, Reverse<usize>, Vec<Label>);

fn written(
    web: &Web,
    bonds: &Bonds,
    chosen: &[Bridge],
    kept: &[usize],
    name: &str,
    ways: &[Numbering],
    row: usize,
) -> Option<(Key, Vec<Frame>)> {
    let hetero: Vec<usize> = (0..kept.len()).filter(|at| web.z[kept[*at]] != 6).collect();
    // El que tiene nitrógeno, y si no el de heteroátomo más antiguo, va primero (P-44.2.1).
    let mut elements: Vec<usize> = hetero
        .iter()
        .filter_map(|at| match web.z[kept[*at]] {
            7 => Some(0),
            z => REPLACEMENT.iter().position(|(one, _)| *one == z).map(|at| at + 1),
        })
        .collect();
    elements.sort_unstable();
    let mut sizes: Vec<Reverse<usize>> = sizes(web, kept);
    sizes.sort();
    let mut best: Option<(Key, Vec<Frame>)> = None;
    for way in ways {
        let of = |atom: usize| -> Option<Label> {
            way.labels.get(&kept.iter().position(|one| *one == atom)?).cloned()
        };
        // Cada puente, con el sentido en que se cita.
        let mut options: Vec<Vec<Cited>> = Vec::new();
        for one in chosen {
            options.push(cited(web, bonds, one, &of)?);
        }
        for cited in product(&options) {
            let mut cited = cited;
            cited.sort_by(|a, b| (&a.word, &a.at).cmp(&(&b.word, &b.at)));
            let mut set: Vec<Label> = cited.iter().flat_map(|one| one.at.iter().cloned()).collect();
            let order = set.clone();
            set.sort();
            let senior = (elements.clone(), sizes.clone(), Reverse(row), way.of(hetero.iter().copied()));
            let doubles = cited.iter().map(|one| one.doubles).sum();
            let key = (Reverse(kept.len()), hetero.len(), senior, set, order, doubles);
            let against = best.as_ref().map(|old| key.cmp(&old.0));
            if against == Some(std::cmp::Ordering::Greater) {
                continue;
            }
            let frame = framed(web, bonds, kept, name, way, &cited);
            match (&mut best, against) {
                (Some(old), Some(std::cmp::Ordering::Equal)) => old.1.push(frame),
                (best, _) => *best = Some((key, vec![frame])),
            }
        }
    }
    best
}

fn sizes(web: &Web, kept: &[usize]) -> Vec<Reverse<usize>> {
    let place = |a: &usize| kept.iter().position(|one| one == a);
    let near: Vec<Vec<usize>> =
        kept.iter().map(|a| web.near[*a].iter().filter_map(place).collect::<Vec<usize>>()).collect();
    let edges = near.iter().map(Vec::len).sum::<usize>() / 2;
    let rings = small_rings(&near, edges + 1 - kept.len()).unwrap_or_default();
    rings.iter().map(|ring| Reverse(ring.len())).collect()
}

/// Un puente puesto en un sentido.
#[derive(Clone)]
struct Cited {
    /// Por lo que se ordena, sin sus números.
    word: String,
    text: String,
    compound: bool,
    at: [Label; 2],
    /// Sus átomos desde la cabeza de número más alto, que es como se numeran.
    inner: Vec<usize>,
    benzene: bool,
    /// Cuántos dobles lleva dentro.
    doubles: usize,
    /// Las cabezas de las que salen el primero y el último, si comparte con ellas los dobles de un anillo.
    heads: Option<[usize; 2]>,
}

fn cited(web: &Web, bonds: &Bonds, one: &Bridge, of: &dyn Fn(usize) -> Option<Label>) -> Option<Vec<Cited>> {
    let ends = [of(one.ends[0])?, of(one.ends[1])?];
    if let Some(far) = one.benzene {
        let place = far.min(8 - far);
        let (low, high) = if ends[0] < ends[1] { (0, 1) } else { (1, 0) };
        // La unión a la cabeza alta es el primer átomo, y la otra queda lo antes posible.
        let size = one.inner.len();
        let first = if high == 0 { 0 } else { far - 1 };
        let other = if high == 0 { far - 1 } else { 0 };
        let mut ways = Vec::new();
        for forward in [true, false] {
            let step = |by: usize| if forward { (first + by) % size } else { (first + size - by) % size };
            if step(place - 1) == other {
                ways.push(Cited {
                    word: "benzeno".into(),
                    text: format!("[1,{place}]benzeno"),
                    compound: false,
                    at: [ends[low].clone(), ends[high].clone()],
                    inner: (0..size).map(|by| one.inner[step(by)]).collect(),
                    benzene: true,
                    doubles: 0,
                    heads: None,
                });
            }
        }
        return Some(ways);
    }
    let back: Vec<usize> = one.inner.iter().rev().copied().collect();
    let mut ways = Vec::new();
    let order = |a: usize, b: usize| match (bonds.order)(a, b) {
        order if one.turned => 3 - order,
        order => order,
    };
    let bonds = &Bonds { order: &order, rings: bonds.rings };
    let doubles = one.inner.windows(2).filter(|pair| order(pair[0], pair[1]) == 2).count();
    for (path, from, to) in [(&one.inner, 0, 1), (&back, 1, 0)] {
        let Some((rank, word, text, parts)) = chain(web, bonds, path) else { continue };
        let inner = if ends[from] > ends[to] { path.clone() } else { path.iter().rev().copied().collect() };
        let at = [ends[from].clone(), ends[to].clone()];
        let shared = one.shared.as_ref().map(|_| {
            if ends[from] > ends[to] {
                one.ends
            } else {
                [one.ends[1], one.ends[0]]
            }
        });
        let heads = shared.map(|heads| if from == 0 { heads } else { [heads[1], heads[0]] });
        ways.push((
            rank,
            Cited { word, text, compound: parts > 1, at, inner, benzene: false, doubles, heads },
        ));
    }
    let best = ways.iter().map(|one| one.0.clone()).min()?;
    let mut ways: Vec<Cited> = ways.into_iter().filter(|one| one.0 == best).map(|one| one.1).collect();
    // Uno simétrico se cita con sus localizadores en orden.
    if ways.len() == 2 {
        ways.retain(|one| one.at[0] <= one.at[1]);
    }
    Some(ways)
}

type Chain = (Vec<(usize, Reverse<usize>, String)>, String, String, usize);

/// El nombre de una cadena en este sentido: cada tramo del mismo elemento, con el suyo.
fn chain(web: &Web, bonds: &Bonds, path: &[usize]) -> Option<Chain> {
    let mut runs: Vec<Vec<usize>> = Vec::new();
    for atom in path {
        match runs.last_mut() {
            Some(run) if web.z[run[0]] == web.z[*atom] => run.push(*atom),
            _ => runs.push(vec![*atom]),
        }
    }
    let many = runs.len();
    for pair in runs.windows(2) {
        if (bonds.order)(pair[0][pair[0].len() - 1], pair[1][0]) != 1 {
            return None;
        }
    }
    let (mut rank, mut text) = (Vec::new(), String::new());
    for (at, run) in runs.iter().enumerate() {
        let orders: Vec<i32> = run.windows(2).map(|pair| (bonds.order)(pair[0], pair[1])).collect();
        let single = orders.iter().all(|order| *order == 1);
        let word = match (web.z[run[0]], run.len()) {
            (6, size) => {
                let doubles: Vec<usize> = (0..orders.len()).filter(|at| orders[*at] == 2).collect();
                if orders.iter().any(|order| *order > 2) {
                    return None;
                }
                let named: Vec<String> = doubles.iter().map(|at| (at + 1).to_string()).collect();
                match (size, &doubles[..]) {
                    (_, []) => format!("{}ano", root(size)),
                    (2, _) => "etheno".into(),
                    (_, [_]) => format!("{}[{}]eno", root(size), named[0]),
                    _ => format!("{}a[{}]{}eno", root(size), named.join(","), times(doubles.len())),
                }
            }
            (8, 1) => "epoxy".into(),
            (8, 2) if single => "epidioxy".into(),
            (16, 1) => "sulfano".into(),
            (16, 2) if single => "disulfano".into(),
            (34, 1) => "selano".into(),
            (52, 1) => "tellano".into(),
            (7, 1) => "azano".into(),
            (7, 2) if orders == [2] => "diazeno".into(),
            (7, 2) if single => "diazano".into(),
            (14, 1) => "silano".into(),
            (15, 1) => "phosphano".into(),
            (5, 1) => "borano".into(),
            _ => return None,
        };
        // «Epi» sólo va en el primero (P-25.4.2.3.1).
        let word: String = match at {
            0 => word,
            _ => word.strip_prefix("epi").or(word.strip_prefix("ep")).unwrap_or(&word).to_owned(),
        };
        let place = REPLACEMENT.iter().position(|(z, _)| *z == web.z[run[0]]).unwrap_or(REPLACEMENT.len());
        rank.push((place, Reverse(run.len()), word.clone()));
        text.push_str(&word);
    }
    let plain: String = text.chars().filter(char::is_ascii_alphabetic).collect();
    Some((rank, plain, text, many))
}

fn product(options: &[Vec<Cited>]) -> Vec<Vec<Cited>> {
    options.iter().fold(vec![Vec::new()], |all, one| {
        all.iter()
            .flat_map(|before| one.iter().map(move |way| [&before[..], std::slice::from_ref(way)].concat()))
            .collect()
    })
}

fn framed(web: &Web, bonds: &Bonds, kept: &[usize], name: &str, way: &Numbering, cited: &[Cited]) -> Frame {
    let mut atoms: Vec<(usize, Label)> =
        way.labels.iter().map(|(at, label)| (web.atoms[kept[*at]], label.clone())).collect();
    // Los átomos de los puentes siguen la cuenta, desde el puente de cabeza más alta (P-25.4.5.2).
    let mut next = way.labels.values().map(Label::value).max().unwrap_or(0);
    let mut order: Vec<usize> = (0..cited.len()).collect();
    order.sort_by_key(|at| {
        let mut heads = cited[*at].at.to_vec();
        heads.sort();
        heads.reverse();
        (Reverse(heads), *at)
    });
    let mut fixed = Fixed::default();
    for at in order {
        let one = &cited[at];
        for atom in &one.inner {
            next += 1;
            atoms.push((web.atoms[*atom], Label::new(next)));
            fixed.atoms.push(web.atoms[*atom]);
        }
        let size = one.inner.len();
        for step in 0..size {
            let (a, b) = (one.inner[step], one.inner[(step + 1) % size]);
            let (x, y) = (web.atoms[a], web.atoms[b]);
            if one.benzene || (one.heads.is_some() && step + 1 < size) {
                fixed.orders.push((x, y, Order::Conjugated));
            } else if step + 1 < size && (bonds.order)(a, b) > 1 {
                fixed.orders.push((x, y, Order::Of((bonds.order)(a, b))));
            }
        }
        if let Some([first, last]) = one.heads {
            fixed.orders.push((web.atoms[first], web.atoms[one.inner[0]], Order::Conjugated));
            fixed.orders.push((web.atoms[last], web.atoms[one.inner[size - 1]], Order::Conjugated));
        }
        if one.benzene || one.heads.is_some() {
            fixed.shared.extend(one.inner.iter().map(|atom| web.atoms[*atom]));
        }
    }
    // «1,4:5,8-dimetano», «bis(epoximetano)».
    let mut groups: Vec<(&Cited, Vec<String>)> = Vec::new();
    for one in cited {
        let at = format!("{},{}", one.at[0], one.at[1]);
        match groups.last_mut() {
            Some((first, list)) if first.text == one.text => list.push(at),
            _ => groups.push((one, vec![at])),
        }
    }
    let words: Vec<String> = groups
        .iter()
        .map(|(one, list)| {
            let word = match (one.compound, list.len()) {
                (false, 1) => one.text.clone(),
                (false, count) if one.text.contains("[1]") || one.text.starts_with("di") => {
                    format!("{}({})", super::words::times_complex(count), one.text)
                }
                (false, count) => format!("{}{}", times(count), one.text),
                (true, 1) => format!("({})", one.text),
                (true, count) => format!("{}({})", super::words::times_complex(count), one.text),
            };
            format!("{}-{word}", list.join(":"))
        })
        .collect();
    let dash = if name.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
    let name = format!("{}{dash}{name}", words.join("-"));
    Frame {
        atoms,
        hydride: Hydride::Mancude { name, saturated: None },
        ring: true,
        uniform: false,
        alternative: false,
        fixed,
    }
}
