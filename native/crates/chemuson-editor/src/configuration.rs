//! Huella de la estereoquímica dibujada. No asigna descriptores: sirve para saber si una
//! transformación cambia la configuración. Lee el dibujo como lo lee el CPE: cuñas, dobles enlaces,
//! alenos y proyecciones de Fischer y de Haworth.

use std::collections::{BTreeMap, BTreeSet};

use chemuson_document::perception::engine::stereo::{Hand, Ligand, Side};
use chemuson_document::perception::engine::Molecule;
use chemuson_document::{perception, AtomId, BondId, MolGraph};

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Configuration {
    centers: BTreeMap<AtomId, bool>,
    doubles: BTreeMap<BondId, bool>,
    /// Por los átomos de las puntas.
    chains: BTreeMap<[AtomId; 2], bool>,
}

/// Un ligando de este extremo que no dependa de cómo se haya leído.
fn first(m: &Molecule, end: usize, inner: usize) -> Ligand {
    let near = m.neighbors(end).iter().map(|near| near.atom).filter(|atom| *atom != inner);
    near.min_by_key(|atom| m.atom_id(*atom)).map_or(Ligand::Hydrogen, Ligand::Atom)
}

impl Configuration {
    pub fn of(graph: &MolGraph) -> Configuration {
        let m = perception::structural(graph);
        let layout = perception::layout(graph, &m);
        let mut out = Configuration::default();
        for (atom, centre) in layout.centres.iter().enumerate() {
            let Ok(centre) = centre else { continue };
            let mut order = centre.ligands.to_vec();
            order.sort_by_key(|ligand| match ligand {
                Ligand::Atom(atom) => (0, m.atom_id(*atom)),
                Ligand::Hydrogen => (1, 0),
                Ligand::LonePair => (2, 0),
            });
            if let Some(hand) = centre.hand(&order) {
                out.centers.insert(m.atom_id(atom), hand == Hand::R);
            }
        }
        for (bond, planar) in layout.bonds.iter().enumerate() {
            let Ok(planar) = planar else { continue };
            let (a, b) = m.ends(bond);
            out.doubles.insert(m.bond_id(bond), planar.side([first(&m, a, b), first(&m, b, a)]) == Side::Z);
        }
        for chain in &layout.chains {
            let (Ok(planar), [a, inside @ .., b]) = (chain.seen, &chain.atoms[..]) else { continue };
            let (Some(inner), Some(other)) = (inside.first(), inside.last()) else { continue };
            let side = planar.side([first(&m, *a, *inner), first(&m, *b, *other)]);
            out.chains.insert([m.atom_id(*a), m.atom_id(*b)], side == Side::Z);
        }
        out
    }

    /// Cuántas unidades dicen ahora otra cosa, o han dejado de decir algo.
    pub fn changed(&self, now: &Configuration) -> usize {
        fn count<K: Ord>(old: &BTreeMap<K, bool>, new: &BTreeMap<K, bool>) -> usize {
            old.iter().filter(|(key, value)| new.get(key) != Some(value)).count()
        }
        count(&self.centers, &now.centers)
            + count(&self.doubles, &now.doubles)
            + count(&self.chains, &now.chains)
    }
}

/// Parejas de átomos iguales, sin enlace entre ellos, dibujados uno encima de otro. Al copiar o
/// analizar se leen como uno solo, porque así se unen dos trozos a mano.
pub fn stacked(graph: &MolGraph) -> BTreeSet<(AtomId, AtomId)> {
    let place = |id: AtomId| graph.atom(id).map(|atom| (atom.x, atom.y));
    let long = |bond: &chemuson_document::Bond| {
        let (a, b) = (place(bond.a1_id)?, place(bond.a2_id)?);
        Some((a.0 - b.0).hypot(a.1 - b.1))
    };
    let mut lengths: Vec<f64> = graph.bonds().filter_map(long).collect();
    lengths.sort_by(f64::total_cmp);
    let near = (lengths.get(lengths.len() / 2).copied().unwrap_or(40.0) * 0.15).min(6.0);
    let mut atoms: Vec<_> = graph.atoms().filter(|atom| atom.element != "H").collect();
    atoms.sort_by(|a, b| a.x.total_cmp(&b.x));
    let mut out = BTreeSet::new();
    for (at, one) in atoms.iter().enumerate() {
        for two in atoms[at + 1..].iter().take_while(|two| two.x - one.x <= near) {
            let same = (&one.element, one.charge, one.isotope, one.radical_electrons)
                == (&two.element, two.charge, two.isotope, two.radical_electrons);
            if same
                && (one.x - two.x).hypot(one.y - two.y) <= near
                && !graph.bonds_of(one.id).any(|bond| bond.touches(two.id))
            {
                out.insert((one.id.min(two.id), one.id.max(two.id)));
            }
        }
    }
    out
}
