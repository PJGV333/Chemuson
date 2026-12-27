//! Abreviaturas de grupos (`OMe`, `Boc`, `Ph`…) y su expansión en átomos.

use chemuson_document::{Atom, Bond, MolGraph};

/// Etiquetas, átomos y enlaces de un grupo. El primer átomo es el que se une a
/// la molécula. Enlaces: `-` sencillo, `=` doble, `#` triple, `:` aromático.
struct Group(&'static [&'static str], &'static str, &'static str);

const GROUPS: &[Group] = &[
    Group(&["Me", "CH3"], "C", ""),
    Group(&["Et", "C2H5"], "C C", "0-1"),
    Group(&["iPr"], "C C C", "0-1 0-2"),
    Group(&["tBu"], "C C C C", "0-1 0-2 0-3"),
    Group(&["OMe", "MeO", "OCH3", "CH3O"], "O C", "0-1"),
    Group(&["OEt", "EtO"], "O C C", "0-1 1-2"),
    Group(&["Ph"], "C C C C C C", "0:1 1:2 2:3 3:4 4:5 5:0"),
    Group(&["CN"], "C N", "0#1"),
    Group(&["CHO"], "C O", "0=1"),
    Group(&["COOH", "CO2H"], "C O O", "0=1 0-2"),
    Group(&["NO2"], "N+ O O-", "0=1 0-2"),
    Group(&["SO3H"], "S O O O", "0=1 0=2 0-3"),
    Group(&["Ac"], "C O C", "0=1 0-2"),
    Group(&["Boc"], "C O O C C C C", "0=1 0-2 2-3 3-4 3-5 3-6"),
    Group(&["Ts"], "S O O C C C C C C C", "0=1 0=2 0-3 3:4 4:5 5:6 6:7 7:8 8:3 6-9"),
    Group(&["TBS"], "Si C C C C C C", "0-1 0-2 0-3 3-4 3-5 3-6"),
];

fn find(label: &str) -> Option<&'static Group> {
    let label = label.trim();
    GROUPS.iter().find(|group| group.0.iter().any(|name| name.eq_ignore_ascii_case(label)))
}

pub fn is_known(label: &str) -> bool {
    find(label).is_some()
}

/// Todas las etiquetas que se pueden expandir.
pub fn labels() -> impl Iterator<Item = &'static str> {
    GROUPS.iter().flat_map(|group| group.0.iter().copied())
}

fn atoms_of(group: &Group) -> impl Iterator<Item = (&'static str, i32)> {
    group.1.split(' ').map(|text| match text.as_bytes()[text.len() - 1] {
        b'+' => (&text[..text.len() - 1], 1),
        b'-' => (&text[..text.len() - 1], -1),
        _ => (text, 0),
    })
}

/// Copia del grafo con las abreviaturas conocidas convertidas en átomos reales,
/// apilados en el punto del grupo. Sólo sirve para calcular y exportar.
pub fn expand(graph: &MolGraph) -> MolGraph {
    if !graph.atoms().any(|atom| is_known(&atom.element)) {
        return graph.clone();
    }
    let mut result = MolGraph::new();
    let member = |source: &Atom, element: &str, charge: i32, id: i64| {
        let mut atom = Atom::new(element, source.x, source.y);
        atom.id = id;
        atom.charge = source.charge + charge;
        atom.is_explicit = element != "C";
        atom
    };
    let mut pending = Vec::new();
    for atom in graph.atoms() {
        match find(&atom.element) {
            None => {
                result.put_atom(atom.clone());
            }
            Some(group) => {
                let (element, charge) = atoms_of(group).next().unwrap_or(("C", 0));
                result.put_atom(member(atom, element, charge, atom.id));
                pending.push((atom, group));
            }
        }
    }
    let mut members = Vec::new();
    for (atom, group) in &pending {
        let mut ids = vec![atom.id];
        ids.extend(
            atoms_of(group)
                .skip(1)
                .map(|(element, charge)| result.put_atom(member(atom, element, charge, 0))),
        );
        members.push(ids);
    }
    for bond in crate::prepare::unique_bonds(graph) {
        result.put_bond(bond.clone());
    }
    for ((_, group), ids) in pending.iter().zip(&members) {
        for text in group.2.split(' ').filter(|text| !text.is_empty()) {
            let (first, second) = text.split_once(['-', '=', '#', ':']).unwrap_or(("0", "0"));
            let index = |digits: &str| ids[digits.parse::<usize>().unwrap_or(0)];
            let mut bond = Bond::new(index(first), index(second));
            match text.as_bytes()[first.len()] {
                b'=' => bond.order = 2,
                b'#' => bond.order = 3,
                b':' => bond.is_aromatic = true,
                _ => {}
            }
            result.put_bond(bond);
        }
    }
    result
}
