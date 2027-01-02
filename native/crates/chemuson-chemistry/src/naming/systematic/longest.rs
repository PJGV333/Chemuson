//! Los ciclos simples más largos de un grafo, todos, por barrido.
//!
//! Se decide enlace a enlace si entra en el ciclo, y de lo ya decidido sólo importa cómo quedan unidos los
//! átomos que aún tienen enlaces por delante. Dos repartos que los dejan igual admiten las mismas
//! continuaciones: se guarda el más largo, y sus empates. Un macrociclo de piezas repetidas tiene siempre
//! pocos átomos a la vista, así que el trabajo crece con el número de piezas y no con el de caminos, que se
//! multiplica con cada una.

use std::collections::HashMap;

/// Un enlace del grafo: sus dos puntas y cuánto alarga el ciclo.
pub struct Edge {
    pub ends: [usize; 2],
    pub length: usize,
}

/// Con quién está unido cada vértice a la vista: consigo mismo si aún está libre, con la otra punta de su
/// camino, o con nadie si ya va por dentro.
type State = Vec<u16>;
const INNER: u16 = u16::MAX;

struct Reached {
    length: usize,
    /// De qué estados del paso anterior sale, y si el enlace se tomó.
    from: Vec<(usize, bool)>,
    /// Cuántos caminos llegan aquí con esa longitud.
    ways: usize,
}

/// Los ciclos más largos, cada uno con los enlaces que lo forman. `None` si harían falta más de `limit`
/// estados, o hay más de `limit` ciclos.
pub fn cycles(
    vertices: usize,
    edges: &[Edge],
    limit: usize,
    stop: &dyn Fn() -> bool,
) -> Option<(usize, Vec<Vec<usize>>)> {
    let order = sweep(vertices, edges);
    let mut last = vec![0; vertices];
    for (step, edge) in order.iter().enumerate() {
        edges[*edge].ends.iter().for_each(|end| last[*end] = step);
    }
    // Los lazos son ciclos ellos solos, y no entran en ningún otro.
    let mut best =
        edges.iter().filter(|one| one.ends[0] == one.ends[1]).map(|one| one.length).max().unwrap_or(0);
    let loops = (0..edges.len()).filter(|at| edges[*at].ends[0] == edges[*at].ends[1]);
    let mut found: Vec<Vec<usize>> =
        loops.filter(|at| edges[*at].length == best).map(|at| vec![at]).collect();
    let mut closed: Vec<(usize, usize)> = Vec::new();

    let mut view: Vec<usize> = Vec::new();
    let mut levels: Vec<Vec<Reached>> = vec![vec![Reached { length: 0, from: Vec::new(), ways: 1 }]];
    let mut states: Vec<State> = vec![Vec::new()];
    let mut total = 0;
    for (step, edge) in order.iter().enumerate() {
        let Edge { ends, length } = &edges[*edge];
        let fresh: Vec<usize> = ends.iter().copied().filter(|end| !view.contains(end)).collect();
        view.extend(&fresh);
        let places = ends.map(|end| view.iter().position(|one| *one == end).expect("recién puesto"));
        let kept: Vec<usize> = (0..view.len()).filter(|at| last[view[*at]] != step).collect();
        let mut next: HashMap<State, usize> = HashMap::new();
        let mut reached: Vec<Reached> = Vec::new();
        let mut put = |state: &State, length: usize, from: (usize, bool), ways: usize| {
            // Quien se va no puede dejar un camino a medias.
            let done = |at: usize| state[at] == INNER || state[at] as usize == at;
            if (0..state.len()).any(|at| !done(at) && kept.binary_search(&at).is_err()) {
                return;
            }
            let moved = |at: usize| match state[at] {
                INNER => INNER,
                mate => kept.binary_search(&(mate as usize)).map_or(INNER, |place| place as u16),
            };
            let short: State = kept.iter().map(|at| moved(*at)).collect();
            let at = *next.entry(short).or_insert_with(|| {
                reached.push(Reached { length, from: Vec::new(), ways: 0 });
                reached.len() - 1
            });
            let one = &mut reached[at];
            if length > one.length {
                one.from.clear();
                one.ways = 0;
                one.length = length;
            }
            if length == one.length {
                one.from.push(from);
                one.ways = one.ways.saturating_add(ways);
            }
        };
        for (index, old) in states.iter().enumerate() {
            let Reached { length: before, ways, .. } = levels[step][index];
            let mut state = old.clone();
            state.extend((old.len()..view.len()).map(|at| at as u16));
            put(&state, before, (index, false), ways);
            let [a, b] = places;
            let (x, y) = (state[a], state[b]);
            if x == INNER || y == INNER {
                continue;
            }
            if x as usize == b {
                // Se cierra: es un ciclo si no queda ningún otro camino abierto.
                let alone = |at: usize| at == a || at == b || state[at] == INNER || state[at] as usize == at;
                let size = before + length;
                if (0..state.len()).all(alone) && size >= best {
                    if size > best {
                        best = size;
                        closed.clear();
                        found.clear();
                    }
                    closed.push((step, index));
                }
                continue;
            }
            state[a] = INNER;
            state[b] = INNER;
            state[x as usize] = y;
            state[y as usize] = x;
            put(&state, before + length, (index, true), ways);
        }
        let mut list: Vec<(State, usize)> = next.into_iter().collect();
        list.sort_unstable_by_key(|(_, at)| *at);
        states = list.into_iter().map(|(state, _)| state).collect();
        total += states.len();
        if total > limit || stop() {
            return None;
        }
        view = kept.iter().map(|at| view[*at]).collect();
        levels.push(reached);
    }
    // Se cuentan antes de escribirlos: con dos caminos por anillo, setenta anillos dan más de los que caben.
    let ways = closed.iter().fold(found.len(), |all, (step, at)| all.saturating_add(levels[*step][*at].ways));
    if ways > limit {
        return None;
    }
    for (step, index) in closed {
        let mut open = vec![(step, index, vec![order[step]])];
        while let Some((step, index, path)) = open.pop() {
            if step == 0 {
                found.push(path);
                continue;
            }
            for (from, taken) in &levels[step][index].from {
                let mut path = path.clone();
                if *taken {
                    path.push(order[step - 1]);
                }
                open.push((step - 1, *from, path));
            }
        }
    }
    Some((best, found))
}

/// El orden de los enlaces, a lo ancho: así cada vértice se va pronto. Sin los lazos.
fn sweep(vertices: usize, edges: &[Edge]) -> Vec<usize> {
    let mut near: Vec<Vec<usize>> = vec![Vec::new(); vertices];
    for (at, edge) in edges.iter().enumerate().filter(|(_, edge)| edge.ends[0] != edge.ends[1]) {
        edge.ends.iter().for_each(|end| near[*end].push(at));
    }
    let other = |edge: usize, end: usize| edges[edge].ends[0] + edges[edge].ends[1] - end;
    let mut out = Vec::new();
    let mut seen = vec![false; vertices];
    for start in 0..vertices {
        if std::mem::replace(&mut seen[start], true) {
            continue;
        }
        let mut line = vec![start];
        let mut at = 0;
        while at < line.len() {
            for edge in &near[line[at]] {
                let next = other(*edge, line[at]);
                if !std::mem::replace(&mut seen[next], true) {
                    line.push(next);
                }
            }
            at += 1;
        }
        let place = |vertex: usize| line.iter().position(|one| *one == vertex).unwrap_or(0);
        for (at, vertex) in line.iter().enumerate() {
            let mut back: Vec<(usize, usize)> =
                near[*vertex].iter().map(|edge| (place(other(*edge, *vertex)), *edge)).collect();
            back.retain(|(earlier, _)| *earlier < at);
            back.sort_unstable();
            out.extend(back.into_iter().map(|(_, edge)| edge));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Todos los ciclos simples, a mano: subconjuntos de enlaces con grado dos y una sola pieza.
    fn by_hand(vertices: usize, edges: &[Edge]) -> (usize, Vec<Vec<usize>>) {
        let (mut best, mut found) = (0, Vec::new());
        for mask in 1u32..1 << edges.len() {
            let chosen: Vec<usize> = (0..edges.len()).filter(|at| mask >> at & 1 == 1).collect();
            let mut degree = vec![0; vertices];
            chosen.iter().flat_map(|at| edges[*at].ends).for_each(|end| degree[end] += 1);
            if degree.iter().any(|d| *d != 0 && *d != 2) {
                continue;
            }
            let mut root: Vec<usize> = (0..vertices).collect();
            for _ in 0..vertices {
                for at in &chosen {
                    let [a, b] = edges[*at].ends;
                    let low = root[a].min(root[b]);
                    (root[a], root[b]) = (low, low);
                }
            }
            let mut pieces: Vec<usize> = (0..vertices).filter(|v| degree[*v] == 2).map(|v| root[v]).collect();
            pieces.sort_unstable();
            pieces.dedup();
            if pieces.len() != 1 {
                continue;
            }
            let size = chosen.iter().map(|at| edges[*at].length).sum();
            if size > best {
                best = size;
                found.clear();
            }
            if size == best {
                found.push(chosen);
            }
        }
        (best, found)
    }

    #[test]
    fn it_finds_the_same_cycles_as_trying_them_all() {
        let mut seed = 7u64;
        let mut draw = |below: usize| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize % below
        };
        for round in 0..400 {
            let vertices = 2 + draw(6);
            // Con enlaces dobles y lazos, que también los hay: dos tramos entre las mismas cabezas.
            let count = 2 + draw(10);
            let edges: Vec<Edge> = (0..count)
                .map(|_| Edge { ends: [draw(vertices), draw(vertices)], length: 1 + draw(4) })
                .collect();
            let (best, mut want) = by_hand(vertices, &edges);
            let (size, mut got) = cycles(vertices, &edges, 1_000_000, &|| false).expect("es pequeño");
            got.iter_mut().for_each(|one| one.sort_unstable());
            got.sort();
            want.sort();
            assert_eq!((size, got), (best, want), "{round}");
        }
    }

    #[test]
    fn a_long_ladder_is_no_harder_than_a_short_one() {
        // Un prisma de cien peldaños: por caminos serían más de 2^100.
        let rungs = 100;
        let mut edges = Vec::new();
        for at in 0..rungs {
            let next = (at + 1) % rungs;
            for ends in [[2 * at, 2 * at + 1], [2 * at, 2 * next], [2 * at + 1, 2 * next + 1]] {
                edges.push(Edge { ends, length: 1 });
            }
        }
        let (size, all) = cycles(2 * rungs, &edges, 200_000, &|| false).expect("cabe");
        // Hamiltonianos: uno por peldaño que abre, y los dos en zigzag de un prisma par.
        assert_eq!((size, all.len()), (200, 102));
        assert!(cycles(2 * rungs, &edges, 100, &|| false).is_none(), "el límite se respeta y se dice");
    }

    /// Un collar de anillos tiene dos caminos por cada uno. Se cuentan sin escribirlos: con cuarenta no
    /// cabrían en la memoria de ningún equipo.
    #[test]
    fn too_many_cycles_are_counted_and_not_written() {
        let necklace = |rings: usize| -> Vec<Edge> {
            let bead = |at: usize| {
                let (one, two, next) = (3 * at, 3 * at + 1, 3 * ((at + 1) % rings));
                let ways = [[one, two], [one, two + 1], [two, next], [two + 1, next]];
                ways.map(|ends| Edge { ends, length: 1 })
            };
            (0..rings).flat_map(bead).collect()
        };
        let (length, found) = cycles(15, &necklace(5), 200_000, &|| false).expect("caben");
        assert_eq!((length, found.len()), (10, 32));
        assert!(cycles(120, &necklace(40), 200_000, &|| false).is_none());
    }
}
