//! Complejos (Red Book 2005, IR-9 e IR-10): lo que no se sabe decir se calla, y el dibujo no cambia el nombre.
//!
//! Los nombres buenos están en `datos/nombres.tsv` («N.4 Red Book»), con el ejemplo de la norma del que salen.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::naming::{describe, Report};
use chemuson_chemistry::{formats, worker, Service};

fn ask(smiles: &str) -> Report {
    let service =
        Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()]);
    let graph = formats::from_smiles(&service, smiles).expect("se lee");
    describe(&service, &graph, &Cancel::default()).expect("el motor contestó")
}

#[test]
fn what_cannot_be_said_has_no_name_and_says_why() {
    for (smiles, why) in [
        ("[Cl][Fe]O[Fe]O[Fe][Cl]", "más de dos metales"),
        ("Cl[Fe]O[Co]Cl", "no son iguales"),
        ("C1CCC[Pt]1", "no están seguidos"),
        ("Cl[Pd]12<-[O](C)[P]->1(OC)[O]->2C", "átomos seguidos"),
        // La E declarada no se puede callar.
        ("C1=CC=C(/[N]2=N/C3=CC=CC=[C]3[Os]<-2)C=C1", "configuración"),
        // Sin enlaces dibujados no hay complejo que nombrar.
        ("N.N.[Pt]", "no dice qué las une"),
    ] {
        let report = ask(smiles);
        assert!(report.name.is_none(), "{smiles}: {:?}", report.name.map(|name| name.text));
        let told = report.why.unwrap_or_default();
        assert!(told.contains(why), "{smiles}: {told}");
    }
}

#[test]
fn the_same_complex_drawn_another_way_has_the_same_name() {
    for (name, drawings) in [
        (
            "trichlorido(1,4,8,12-tetrathiacyclopentadecane-κ^{3}S^{1},S^{4},S^{8})molybdenum(III)",
            // Los tres azufres seguidos, tomados por un lado y por el otro del anillo.
            ["Cl[Mo]12(Cl)(Cl)<-S3CCS->1CCCS->2CCCSCCC3", "Cl[Mo]12(Cl)(Cl)<-S3CCCS->1CCS->2CCCSCCC3"],
        ),
        (
            "[(2S)-2-aminopropanoato]chloridopalladium(II)",
            ["C[C@H]1C(=O)O[Pd](Cl)<-[NH2]1", "C[C@H]1C(=O)[O-]->[Pd+](Cl)<-[NH2]1"],
        ),
        ("dimethylzinc", ["C[Zn]C", "[CH3-]->[Zn+2]<-[CH3-]"]),
    ] {
        for smiles in drawings {
            let report = ask(smiles);
            assert_eq!(
                report.name.map(|name| name.text).as_deref(),
                Some(name),
                "{smiles}: {:?}",
                report.why
            );
        }
    }
}
