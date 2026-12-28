//! `cobertura [salida.tsv]`
//!
//! Auditoría del motor de nombres, familia por familia (D2). Para cada caso
//! imprime el nombre de referencia, el que da el modo corregido, el que daba
//! la versión en Python y un veredicto.
//!
//! El nombre de referencia está escrito a mano desde las reglas de la IUPAC,
//! no sacado del propio motor: comparar el motor consigo mismo no valida
//! nada. Donde la referencia y el motor difieren, el veredicto dice de qué
//! clase es la diferencia, y el informe lo razona caso por caso.

use chemuson_chemistry::client::Cancel;
use chemuson_chemistry::{formats, naming, worker, Service};

/// Familia, estructura, nombre de referencia. Un nombre entre corchetes es
/// una limitación conocida: el motor no cubre esa familia todavía.
const CASES: [(&str, &str, &str); 120] = [
    ("hidrocarburos", "CCCC", "butane"),
    ("hidrocarburos", "CC(C)C", "2-methylpropane"),
    ("hidrocarburos", "CC(C)(C)C", "2,2-dimethylpropane"),
    ("hidrocarburos", "CCCCCCC", "heptane"),
    ("hidrocarburos", "CCC(C)CC", "3-methylpentane"),
    ("insaturados", "C=CCC", "but-1-ene"),
    ("insaturados", "CC=CC", "but-2-ene"),
    ("insaturados", "C=CC=CC=C", "hexa-1,3,5-triene"),
    ("insaturados", "C#CC", "prop-1-yne"),
    ("insaturados", "C#CC#C", "buta-1,3-diyne"),
    ("insaturados", "C=CC#C", "but-1-en-3-yne"),
    ("cicloalcanos", "C1CC1", "cyclopropane"),
    ("cicloalcanos", "C1CCCC1", "cyclopentane"),
    ("cicloalcanos", "C1CCCCC1", "cyclohexane"),
    ("cicloalcanos", "CC1CCCCC1", "methylcyclohexane"),
    ("cicloalcanos", "C1=CCCCC1", "cyclohex-1-ene"),
    ("cicloalcanos", "C=C1CCCCC1", "methylidenecyclohexane"),
    ("aromáticos", "c1ccccc1", "benzene"),
    ("aromáticos", "Cc1ccccc1", "methylbenzene"),
    ("aromáticos", "Cc1ccccc1C", "1,2-dimethylbenzene"),
    ("aromáticos", "Cc1cccc(C)c1", "1,3-dimethylbenzene"),
    ("aromáticos", "C=Cc1ccccc1", "ethenylbenzene"),
    ("aromáticos", "c1ccc2ccccc2c1", "naphthalene"),
    ("aromáticos", "c1ccc2cc3ccccc3cc2c1", "anthracene"),
    ("aromáticos", "c1ccc2c(c1)ccc1ccccc12", "phenanthrene"),
    ("aromáticos", "c1cc2ccc3cccc4ccc(c1)c2c34", "pyrene"),
    ("aromáticos", "c1ccc2c(c1)ccc1cc3ccccc3cc12", "chrysene"),
    ("aromáticos", "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "coronene"),
    ("aromáticos", "c1ccc(-c2ccccc2)cc1", "1,1'-biphenyl"),
    ("aromáticos", "C1c2ccccc2-c2ccccc21", "9H-fluorene"),
    ("heterociclos", "c1ccncc1", "pyridine"),
    ("heterociclos", "c1cncnc1", "pyrimidine"),
    ("heterociclos", "c1cnccn1", "pyrazine"),
    ("heterociclos", "c1cnncc1", "pyridazine"),
    ("heterociclos", "c1ncncn1", "1,3,5-triazine"),
    ("heterociclos", "c1cc[nH]c1", "1H-pyrrole"),
    ("heterociclos", "c1ccoc1", "furan"),
    ("heterociclos", "c1ccsc1", "thiophene"),
    ("heterociclos", "c1cnc[nH]1", "1H-imidazole"),
    ("heterociclos", "c1cc[nH]n1", "1H-pyrazole"),
    ("heterociclos", "c1cnco1", "1,3-oxazole"),
    ("heterociclos", "c1cncs1", "1,3-thiazole"),
    ("heterociclos", "c1ccc2[nH]ccc2c1", "1H-indole"),
    ("heterociclos", "c1cnc2ccccc2c1", "quinoline"),
    ("heterociclos", "c1ccc2cnccc2c1", "isoquinoline"),
    ("heterociclos", "c1ccc2[nH]c3ccccc3c2c1", "9H-carbazole"),
    ("heterociclos", "c1ncc2nc[nH]c2n1", "9H-purine"),
    ("heterociclos", "C1CCOC1", "oxolane"),
    ("heterociclos", "C1CCOCC1", "oxane"),
    ("heterociclos", "C1CCNC1", "pyrrolidine"),
    ("heterociclos", "C1CCNCC1", "piperidine"),
    ("heterociclos", "C1COCCO1", "1,4-dioxane"),
    ("heterociclos", "C1COCCN1", "morpholine"),
    ("halogenados", "CCCl", "chloroethane"),
    ("halogenados", "ClCCl", "dichloromethane"),
    ("halogenados", "ClC(Cl)Cl", "trichloromethane"),
    ("halogenados", "ClCBr", "bromochloromethane"),
    ("halogenados", "CC(F)(F)F", "1,1,1-trifluoroethane"),
    ("halogenados", "Clc1ccccc1", "chlorobenzene"),
    ("halogenados", "ClCCCl", "1,2-dichloroethane"),
    ("alcoholes", "CO", "methanol"),
    ("alcoholes", "CCO", "ethanol"),
    ("alcoholes", "CC(C)O", "propan-2-ol"),
    ("alcoholes", "CC(C)(C)O", "2-methylpropan-2-ol"),
    ("alcoholes", "OCCO", "ethane-1,2-diol"),
    ("alcoholes", "OCC(O)CO", "propane-1,2,3-triol"),
    ("alcoholes", "OC1CCCCC1", "cyclohexan-1-ol"),
    ("alcoholes", "OCc1ccccc1", "phenylmethanol"),
    ("fenoles", "Oc1ccccc1", "phenol"),
    ("fenoles", "Cc1ccccc1O", "2-methylphenol"),
    ("fenoles", "Oc1ccc(O)cc1", "benzene-1,4-diol"),
    ("éteres", "COC", "methoxymethane"),
    ("éteres", "CCOCC", "ethoxyethane"),
    ("éteres", "COc1ccccc1", "methoxybenzene"),
    ("aldehídos", "C=O", "methanal"),
    ("aldehídos", "CC=O", "ethanal"),
    ("aldehídos", "CCC=O", "propanal"),
    ("aldehídos", "O=Cc1ccccc1", "benzaldehyde"),
    ("cetonas", "CC(C)=O", "propan-2-one"),
    ("cetonas", "CCC(C)=O", "butan-2-one"),
    ("cetonas", "O=C1CCCCC1", "cyclohexan-1-one"),
    ("cetonas", "CC(=O)c1ccccc1", "1-phenylethan-1-one"),
    ("cetonas", "CC(=O)C(C)=O", "butane-2,3-dione"),
    ("ácidos", "C(=O)O", "methanoic acid"),
    ("ácidos", "CC(=O)O", "ethanoic acid"),
    ("ácidos", "OC(=O)CC(=O)O", "propanedioic acid"),
    ("ácidos", "OC(=O)CCC(=O)O", "butanedioic acid"),
    ("ácidos", "OC(=O)CCCC(=O)O", "pentanedioic acid"),
    ("ácidos", "c1ccc(cc1)C(=O)O", "benzoic acid"),
    ("ácidos", "CC(=C)C(=O)O", "2-methylprop-2-enoic acid"),
    ("ésteres", "CC(=O)OC", "methyl ethanoate"),
    ("ésteres", "CCOC(C)=O", "ethyl ethanoate"),
    ("ésteres", "COC(=O)c1ccccc1", "methyl benzoate"),
    ("amidas", "CC(N)=O", "ethanamide"),
    ("amidas", "CCC(N)=O", "propanamide"),
    ("amidas", "CC(=O)NC", "N-methylethanamide"),
    ("amidas", "CC(=O)N(C)C", "N,N-dimethylethanamide"),
    ("amidas", "NC(=O)CC(N)=O", "propanediamide"),
    ("nitrilos", "CC#N", "ethanenitrile"),
    ("nitrilos", "N#Cc1ccccc1", "benzonitrile"),
    ("aminas", "CN", "methanamine"),
    ("aminas", "CCN", "ethanamine"),
    ("aminas", "CNC", "N-methylmethanamine"),
    ("aminas", "CN(C)C", "N,N-dimethylmethanamine"),
    ("aminas", "NCCN", "ethane-1,2-diamine"),
    ("aminas", "Nc1ccccc1", "aniline"),
    ("nitro", "C[N+](=O)[O-]", "nitromethane"),
    ("nitro", "O=[N+]([O-])c1ccccc1", "nitrobenzene"),
    ("azufre", "CS", "methanethiol"),
    ("azufre", "CSC", "(methylsulfanyl)methane"),
    ("azufre", "CS(=O)(=O)O", "methanesulfonic acid"),
    ("azufre", "CS(C)=O", "(methanesulfinyl)methane"),
    ("ureas", "NC(N)=O", "urea"),
    ("ureas", "NC(N)=S", "thiourea"),
    ("ureas", "CNC(=O)N", "N-methylurea"),
    ("ureas", "O=C(Nc1ccccc1)Nc1ccccc1", "N,N'-diphenylurea"),
    ("ureas", "S=C(Nc1ccccc1)Nc1ccccc1", "N,N'-diphenylthiourea"),
    ("triazinas", "Nc1nc(N)nc(N)n1", "1,3,5-triazine-2,4,6-triamine"),
    ("iones", "CC(=O)[O-]", "acetate"),
    ("iones", "CC[NH3+]", "ethanaminium"),
];

fn main() {
    if std::env::args_os().nth(1).is_some_and(|first| first == worker::ARGUMENT) {
        return worker::serve();
    }
    let service = Service::of_this_program().expect("el servicio");
    let cancel = Cancel::default();
    let mut lines = vec!["familia\testructura\treferencia\tcorregido\tantiguo\tveredicto".to_owned()];
    let (mut same, mut different, mut missing) = (0, 0, 0);
    for (family, smiles, reference) in CASES {
        let Ok(graph) = formats::from_smiles(&service, smiles) else {
            lines.push(format!("{family}\t{smiles}\t{reference}\t—\t—\tno se pudo leer"));
            continue;
        };
        let corrected = naming::name(&service, &graph, &cancel).ok().flatten().map(|name| {
            if name.omits.is_empty() {
                name.text
            } else {
                format!("{} (*)", name.text)
            }
        });
        let old = naming::legacy_name(&service, &graph, &cancel);
        let verdict = match corrected.as_deref() {
            None => {
                missing += 1;
                "sin nombre"
            }
            Some(text) if text.trim_end_matches(" (*)") == reference => {
                same += 1;
                "igual"
            }
            Some(_) => {
                different += 1;
                "distinto"
            }
        };
        lines.push(format!(
            "{family}\t{smiles}\t{reference}\t{}\t{}\t{verdict}",
            corrected.unwrap_or_else(|| "—".into()),
            old.unwrap_or_else(|| "—".into())
        ));
    }
    let total = CASES.len();
    lines.push(format!(
        "# {total} casos: {same} iguales a la referencia, {different} distintos, {missing} sin nombre"
    ));
    let text = lines.join("\n") + "\n";
    match std::env::args().nth(1) {
        Some(path) => std::fs::write(&path, &text).expect("no se pudo escribir"),
        None => print!("{text}"),
    }
    eprintln!("{total} casos: {same} iguales, {different} distintos, {missing} sin nombre");
}
