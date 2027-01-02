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
    Group(&["CH2OH", "HOCH2", "HOH2C"], "C O", "0-1"),
    Group(&["nPr"], "C C C", "0-1 1-2"),
    Group(&["nBu"], "C C C C", "0-1 1-2 2-3"),
    Group(&["iBu"], "C C C C", "0-1 1-2 1-3"),
    Group(&["Cy"], "C C C C C C", "0-1 1-2 2-3 3-4 4-5 5-0"),
    Group(&["CF3", "F3C"], "C F F F", "0-1 0-2 0-3"),
    Group(&["Bn"], "C C C C C C C", "0-1 1:2 2:3 3:4 4:5 5:6 6:1"),
    Group(&["Bz"], "C O C C C C C C", "0=1 0-2 2:3 3:4 4:5 5:6 6:7 7:2"),
    Group(&["CO2Me", "COOMe", "MeO2C"], "C O O C", "0=1 0-2 2-3"),
    Group(&["CO2Et", "COOEt", "EtO2C"], "C O O C C", "0=1 0-2 2-3 3-4"),
    Group(&["CONH2", "H2NCO"], "C O N", "0=1 0-2"),
    Group(&["OAc", "AcO"], "O C O C", "0-1 1=2 1-3"),
    Group(&["OBn", "BnO"], "O C C C C C C C", "0-1 1-2 2:3 3:4 4:5 5:6 6:7 7:2"),
    Group(&["OPh", "PhO"], "O C C C C C C", "0-1 1:2 2:3 3:4 4:5 5:6 6:1"),
    Group(&["OtBu"], "O C C C C", "0-1 1-2 1-3 1-4"),
    Group(&["NMe2", "Me2N"], "N C C", "0-1 0-2"),
    Group(&["NHMe", "MeHN"], "N C", "0-1"),
    Group(&["NHAc", "AcHN"], "N C O C", "0-1 1=2 1-3"),
    Group(&["NHBoc", "BocHN"], "N C O O C C C C", "0-1 1=2 1-3 3-4 4-5 4-6 4-7"),
    Group(&["N3"], "N N+ N-", "0=1 1=2"),
    Group(&["Ms"], "S O O C", "0=1 0=2 0-3"),
    Group(&["Tf"], "S O O C F F F", "0=1 0=2 0-3 3-4 3-5 3-6"),
    Group(&["OMs", "MsO"], "O S O O C", "0-1 1=2 1=3 1-4"),
    Group(&["OTf", "TfO"], "O S O O C F F F", "0-1 1=2 1=3 1-4 4-5 4-6 4-7"),
    Group(&["OTs", "TsO"], "O S O O C C C C C C C", "0-1 1=2 1=3 1-4 4:5 5:6 6:7 7:8 8:9 9:4 7-10"),
    Group(&["Cbz"], "C O O C C C C C C C", "0=1 0-2 2-3 3-4 4:5 5:6 6:7 7:8 8:9 9:4"),
    Group(&["TMS"], "Si C C C", "0-1 0-2 0-3"),
    Group(&["OTMS", "TMSO"], "O Si C C C", "0-1 1-2 1-3 1-4"),
    Group(&["OTBS", "TBSO"], "O Si C C C C C C", "0-1 1-2 1-3 1-4 4-5 4-6 4-7"),
    Group(&["TIPS"], "Si C C C C C C C C C", "0-1 1-2 1-3 0-4 4-5 4-6 0-7 7-8 7-9"),
    Group(&["MOM"], "C O C", "0-1 1-2"),
    Group(&["PMB"], "C C C C C C C O C", "0-1 1:2 2:3 3:4 4:5 5:6 6:1 4-7 7-8"),
    Group(&["Bpin"], "B O C C O C C C C", "0-1 1-2 2-3 3-4 4-0 2-5 2-6 3-7 3-8"),
];

fn find(label: &str) -> Option<&'static Group> {
    let label = label.trim();
    let found = GROUPS.iter().find(|group| group.0.iter().any(|name| name.eq_ignore_ascii_case(label)))?;
    // «Cn» es el copernicio; el ciano se escribe «CN». Con las letras exactas manda el grupo.
    let exact = found.0.contains(&label);
    (exact || !chemuson_document::elements::is_element(label)).then_some(found)
}

/// La abreviatura que es este átomo. «Ac» es también el actinio: suelto, con más de un enlace, con una
/// carga que un acetilo no tiene o con los hidrógenos declarados, es el elemento.
fn group_of(graph: &MolGraph, atom: &Atom) -> Option<&'static Group> {
    let element = chemuson_document::elements::is_element(atom.element.trim());
    let metal = element
        && (graph.degree(atom.id) != 1
            || atom.charge.abs() > 1
            || atom.no_implicit
            || atom.explicit_h.is_some());
    find(&atom.element).filter(|_| !metal)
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
    if !graph.atoms().any(|atom| group_of(graph, atom).is_some()) {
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
        match group_of(graph, atom) {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_lone_ac_is_actinium() {
        let mut graph = MolGraph::new();
        let metal = graph.put_atom(Atom::new("Ac", 0.0, 0.0));
        assert_eq!(expand(&graph).atoms().len(), 1);
        let oxygen = graph.put_atom(Atom::new("O", 40.0, 0.0));
        graph.put_bond(Bond::new(metal, oxygen));
        assert_eq!(expand(&graph).atoms().len(), 4, "unido a algo es un acetilo");
        graph.put_atom(Atom { charge: 3, ..graph.atom(metal).unwrap().clone() });
        assert_eq!(expand(&graph).atoms().len(), 2, "con carga 3+ no lo es");
        graph.put_atom(Atom { charge: 0, no_implicit: true, ..graph.atom(metal).unwrap().clone() });
        assert_eq!(expand(&graph).atoms().len(), 2, "el que viene de un SMILES o de un MOL tampoco");
    }
}
