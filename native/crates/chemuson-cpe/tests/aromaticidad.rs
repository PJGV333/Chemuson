//! AR-01: un anillo aromático lo es se escriba como se escriba. Y las marcas no
//! convierten en aromático lo que no lo es.
mod common;

use chemuson_cpe::chemistry::{aromatic_parts, aromaticity, ring_electrons, unsaturation, Aromatic};
use chemuson_cpe::testing::{marked, other_kekule, shuffled, with_drawn_hydrogens, Dice};
use chemuson_cpe::{Atom, Bond, Molecule, Policy};
use common::{formula, smiles};

/// Nombre, forma de Kekulé, fórmula, tamaños de los anillos y cuántos son aromáticos.
#[rustfmt::skip]
const RINGS: [(&str, &str, &str, &[usize], usize); 18] = [
    ("benceno",       "C1=CC=CC=C1",                          "C6H6",     &[6], 1),
    ("piridina",      "N1=CC=CC=C1",                          "C5H5N",    &[6], 1),
    ("pirrol",        "N1C=CC=C1",                            "C4H5N",    &[5], 1),
    ("furano",        "O1C=CC=C1",                            "C4H4O",    &[5], 1),
    ("tiofeno",       "S1C=CC=C1",                            "C4H4S",    &[5], 1),
    ("imidazol",      "N1C=NC=C1",                            "C3H4N2",   &[5], 1),
    ("naftaleno",     "C1=CC=C2C=CC=CC2=C1",                  "C10H8",    &[6, 6], 2),
    ("antraceno",     "C1=CC=C2C=C3C=CC=CC3=CC2=C1",          "C14H10",   &[6, 6, 6], 3),
    ("fenantreno",    "C1=CC=C2C(=C1)C=CC1=CC=CC=C21",        "C14H10",   &[6, 6, 6], 3),
    ("pireno",        "C1=CC2=C3C(=C1)C=CC1=CC=CC(=C13)C=C2", "C16H10",   &[6, 6, 6, 6], 4),
    ("coroneno",      "C1=CC2=C3C4=C1C=CC1=C4C4=C(C=C1)C=CC1=C4C3=C(C=C2)C=C1", "C24H12", &[6; 7], 7),
    ("azuleno",       "C1=CC2=CC=CC=CC2=C1",                  "C10H8",    &[5, 7], 2),
    ("pentaleno",     "C1=CC2=CC=CC2=C1",                     "C8H6",     &[5, 5], 0),
    ("antraquinona",  "O=C1C2=CC=CC=C2C(=O)C2=CC=CC=C12",     "C14H8O2",  &[6, 6, 6], 2),
    ("ciclobutadieno","C1=CC=C1",                             "C4H4",     &[4], 0),
    ("ciclopentadienilo", "[CH-]1C=CC=C1",                    "C5H5-1",   &[5], 1),
    ("tropilio",      "[CH+]1C=CC=CC=C1",                     "C7H7+1",   &[7], 1),
    ("porfina",       "C1=CC2=CC3=CC=C(N3)C=C3C=CC(=N3)C=C3C=CC(N3)=CC1=N2", "C20H14N4", &[5, 5, 5, 5, 16], 0),
];

fn how_many(m: &Molecule) -> usize {
    aromaticity(m, m.rings()).iter().filter(|(answer, _)| *answer == Aromatic::Yes).count()
}

#[test]
fn every_way_of_writing_an_aromatic_ring_is_the_same_ring() {
    for (index, (name, text, hill, sizes, aromatic)) in RINGS.into_iter().enumerate() {
        let m = smiles(text);
        // Primero, que la referencia es la molécula que dice ser.
        assert_eq!(formula(&m), hill, "{name}");
        let mut found: Vec<usize> = m.rings().rings.iter().map(|ring| ring.size()).collect();
        found.sort_unstable();
        assert_eq!(found, sizes, "{name}");
        if name != "porfina" {
            assert_eq!(how_many(&m), aromatic, "{name}");
        }
        let expected = (how_many(&m), aromatic_parts(&m, m.rings()).atoms.len());
        let same = |what: &str, other: &Molecule| {
            let got = (how_many(other), aromatic_parts(other, other.rings()).atoms.len());
            assert_eq!(got, expected, "{name}, {what}");
            let count = unsaturation(other);
            if m.atoms().iter().all(|atom| atom.charge == 0) {
                assert!(count.agree, "{name}, {what}: {count:?}");
            }
        };
        let mut dice = Dice::new(index as u64 + 1);
        same("marcada", &marked(&m));
        for _ in 0..100 {
            let turned = other_kekule(&m, &mut dice);
            same("otra forma de Kekulé", &turned);
            same("marcada y permutada", &shuffled(&marked(&turned), &mut dice).m);
            same("con H a suertes", &with_drawn_hydrogens(&marked(&m), || dice.below(2) == 0).m);
        }
    }
}

/// La porfina, fijada aparte: el motor da aromáticos los cuatro anillos de cinco y
/// RDKit deja fuera los β de las pirroleninas. Son dos convenios; ver
/// `KNOWN_LIMITATIONS.md`.
#[test]
fn porphine_keeps_its_documented_reading() {
    let m = smiles(RINGS[17].1);
    let judged = aromaticity(&m, m.rings());
    for (ring, (answer, why)) in m.rings().rings.iter().zip(&judged) {
        if ring.size() == 5 {
            assert_eq!(*answer, Aromatic::Yes, "{why}");
        }
    }
}

#[test]
fn a_mark_does_not_make_a_ring_aromatic() {
    let flagged = |text: &str| {
        let m = smiles(text);
        let bonds: Vec<Bond> =
            m.bonds().iter().map(|bond| Bond { order: 1, aromatic: true, ..bond.clone() }).collect();
        let atoms: Vec<Atom> = m.atoms().iter().map(|a| Atom { aromatic: true, ..a.clone() }).collect();
        Molecule::new(atoms, bonds, Policy::Covalent)
    };
    let judge = |m: &Molecule| aromaticity(m, m.rings())[0].0;
    assert_eq!(judge(&flagged("C1CCCCC1")), Aromatic::No, "ciclohexano marcado");
    assert_eq!(judge(&flagged("C1=CC=C1")), Aromatic::No, "ciclobutadieno marcado: cuatro electrones");
    // Una cadena marcada, lo que deja un anillo recién abierto, no recibe dobles.
    let open = flagged("C=CC=CC=C");
    assert!((0..open.bond_count()).all(|bond| open.order(bond) == 1));
    // Un pirrol sin su H no tiene reparto posible: no se sabe, y no se inventa.
    let m = flagged("N1C=CC=C1");
    let mut atoms = m.atoms().to_vec();
    atoms[0].hydrogens = 0;
    let odd = Molecule::new(atoms, m.bonds().to_vec(), Policy::Covalent);
    assert_eq!(judge(&odd), Aromatic::Unknown);
    assert_eq!(ring_electrons(&odd, odd.rings(), 0), None);
}

/// D-H2: la cuenta de un anillo fusionado es la de su sistema.
#[test]
fn a_fused_ring_is_counted_inside_its_system() {
    let m = smiles("C1=CC=C2C=CC=CC2=C1");
    for ring in 0..2 {
        assert_eq!(ring_electrons(&m, m.rings(), ring), Some(6));
    }
}

/// 1,4-diciclopropilciclohexano, hallado contra el `AuxInfo` de InChI: el refinamiento no
/// distingue el CH₂ del anillo de tres del de seis; la búsqueda, sí.
#[test]
fn orbits_tell_apart_what_refinement_cannot() {
    use chemuson_cpe::symmetry;
    let m = common::smiles("C1CC1C1CCC(C2CC2)CC1");
    assert_eq!(symmetry::classes(&m).count, 2);
    let orbits = symmetry::orbits(&m);
    assert_eq!((orbits.count, orbits.complete()), (4, true));
}
