//! Lo que el panel de espectros dice, y lo que no dice.
#![cfg(feature = "rdkit")]

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use chemuson_chemistry::spectra::{self, Spectra};
use chemuson_chemistry::{formats, worker, Service};
use chemuson_desktop::app::App;
use chemuson_desktop::files::Folders;
use chemuson_desktop::harness::Harness;
use chemuson_desktop::prefs::Panel;
use chemuson_desktop::spectra::Which;

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

fn of(smiles: &str, mass: Option<f64>) -> Spectra {
    let graph = formats::from_smiles(&service(), smiles).expect("se pudo leer");
    spectra::estimate(&graph, mass)
}

/// Los valores de cada entorno son los de la versión histórica en Python.
#[test]
fn every_environment_keeps_the_value_it_had_in_python() {
    // Tolueno: cinco aromáticos a 7,2 y un metilo a 0,9.
    let toluene = of("Cc1ccccc1", None);
    let groups = spectra::grouped(&toluene.proton);
    assert_eq!(groups.len(), 2, "{groups:?}");
    assert_eq!((groups[0].0, groups[0].1, groups[0].2), (7.2, 5, "aromático"));
    assert_eq!((groups[1].0, groups[1].1, groups[1].2), (0.9, 3, "metilo alifático"));

    // Ácido acético: el O–H del ácido, y el metilo que está junto al carbonilo.
    let acid = of("CC(=O)O", None);
    let groups = spectra::grouped(&acid.proton);
    assert_eq!(groups[0].2, "ácido carboxílico O–H");
    assert_eq!(groups[0].0, 10.5);
    assert_eq!((groups[1].0, groups[1].1, groups[1].2), (2.2, 3, "alfa carbonilo"));
    assert!(acid.carbon.iter().any(|peak| peak.shift == 175.0 && peak.environment == "carbonilo"));

    // Benzaldehído: el hidrógeno aldehídico a 9,8.
    let aldehyde = of("O=Cc1ccccc1", None);
    assert!(aldehyde.proton.iter().any(|peak| peak.shift == 9.8 && peak.environment == "aldehídico"));

    // Etanol: el metileno unido al oxígeno a 3,5, el metilo a 0,9, el O–H a 2,5.
    let ethanol = of("CCO", None);
    let shifts: Vec<f64> = spectra::grouped(&ethanol.proton).iter().map(|group| group.0).collect();
    assert_eq!(shifts, [3.5, 2.5, 0.9]);

    // Y un alqueno, que no es ninguno de los anteriores.
    let alkene = of("CC=CC", None);
    assert!(alkene.proton.iter().any(|peak| peak.shift == 5.4 && peak.environment == "vinílico"));
    assert!(alkene.carbon.iter().any(|peak| peak.shift == 115.0 && peak.environment == "alqueno"));
}

/// Un carbono aromático unido a un oxígeno no es un carbonilo, por mucho que
/// tenga un doble enlace dentro del anillo y un oxígeno al lado. La versión
/// en Python los contaba como carbonilos; ésta exige que el doble enlace vaya
/// al heteroátomo.
#[test]
fn an_aromatic_carbon_next_to_an_oxygen_is_not_a_carbonyl() {
    // Aspirina: nueve carbonos, dos carbonilos, seis aromáticos y el metilo.
    let aspirin = of("CC(=O)Oc1ccccc1C(=O)O", None);
    let carbonyls = aspirin.carbon.iter().filter(|peak| peak.environment == "carbonilo").count();
    assert_eq!(carbonyls, 2, "{:?}", spectra::grouped(&aspirin.carbon));
    let aromatics = aspirin.carbon.iter().filter(|peak| peak.environment == "aromático").count();
    assert_eq!(aromatics, 6);
    assert_eq!(aspirin.carbon.len(), 9);

    // Y el fenol tampoco tiene ningún carbonilo.
    let phenol = of("Oc1ccccc1", None);
    assert!(phenol.carbon.iter().all(|peak| peak.environment == "aromático"));
}

/// Un carbono, una señal de carbono-13. Ni una más.
#[test]
fn there_is_one_carbon_signal_for_every_carbon() {
    for smiles in ["Cc1ccccc1", "CC(=O)O", "CCO", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"] {
        let graph = formats::from_smiles(&service(), smiles).expect("se pudo leer");
        let carbons = graph.atoms().filter(|atom| atom.element == "C").count();
        let spectra = spectra::estimate(&graph, None);
        assert_eq!(spectra.carbon.len(), carbons, "{smiles}");
        // Y cada señal apunta a un átomo que existe en el dibujo.
        for peak in &spectra.carbon {
            assert!(graph.atom(peak.atom).is_some(), "{smiles}: la señal {peak:?} no tiene átomo");
        }
    }
}

/// Sin masa monoisotópica no se inventa ningún pico de masas, y con ella sólo
/// salen el ion molecular y su protonado.
#[test]
fn no_mass_peaks_are_invented() {
    assert!(of("CCO", None).mass.is_empty());
    let with = of("CCO", Some(46.041865));
    assert_eq!(with.mass.len(), 2);
    // 46,04186 de los átomos menos los 0,00055 del electrón que falta. Antes decía 46,0419, que
    // es la masa de la molécula neutra, no el m/z de su catión.
    assert_eq!(with.mass[0].mz, 46.0413);
    assert_eq!(with.mass[0].label, "[M]⁺•");
    assert!((with.mass[1].mz - 47.0491).abs() < 0.00015, "{:?}", with.mass[1]);
    assert_eq!(with.mass[1].label, "[M+H]⁺");

    // Las confianzas son bajas a propósito: es una estimación.
    let spectra = of("Cc1ccccc1", Some(92.0626));
    assert!(spectra.confidence > 0.0 && spectra.confidence < 0.75, "{}", spectra.confidence);
    assert!(spectra.proton.iter().all(|peak| peak.confidence <= 0.6));
}

struct Bench {
    h: Harness,
    folder: PathBuf,
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.folder);
    }
}

fn bench() -> Bench {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let folder = std::env::temp_dir().join(format!("chemuson-espectros-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&folder).expect("carpeta");
    let mut app = App::new(Folders { config: folder.join("config"), state: folder.join("estado") });
    app.jobs.service = service();
    Bench { h: Harness::new(app, 1366.0, 768.0, 1.0), folder }
}

/// El panel se abre, dice lo que es, y al pulsar una señal selecciona en el
/// dibujo los átomos que la producen.
#[test]
fn the_panel_says_what_it_is_and_points_at_the_atoms() {
    let mut b = bench();
    b.h.app.insert_structure(b"Cc1ccccc1".to_vec(), |_, error| panic!("{error}"));
    for _ in 0..4 {
        b.h.frame();
        b.h.app.wait_for_jobs();
    }
    b.h.settle();
    b.h.app.run(chemuson_desktop::commands::find("panel.spectra"));
    b.h.settle();
    assert_eq!(b.h.app.prefs.panel, Panel::Spectra);
    let text = b.h.labels().join("\n");
    assert!(text.contains("aromático"), "falta la señal aromática: {text}");
    assert!(text.contains("Copiar tabla"), "{text}");

    // Pulsar la señal aromática selecciona sus cinco carbonos.
    assert_eq!(b.h.app.prefs.spectra, Which::Proton);
    // Lo insertado llega seleccionado; se deselecciona para ver qué elige la
    // señal y no lo que ya había.
    b.h.app.editor(|editor| editor.select(Default::default()));
    b.h.settle();
    assert_eq!(b.h.app.tab().expect("documento").editor.selection.atoms.len(), 0);
    assert!(b.h.press_button("7.20  5 H  aromático"), "no se encontró la señal");
    b.h.settle();
    let chosen = b.h.app.tab().expect("documento").editor.selection.atoms.len();
    assert_eq!(chosen, 5, "la señal no seleccionó sus cinco átomos");

    // Y la tabla que se copia lleva la advertencia delante.
    let graph = formats::from_smiles(&service(), "Cc1ccccc1").expect("se pudo leer");
    let table = chemuson_desktop::spectra::table_text(&spectra::estimate(&graph, None), Which::Proton);
    assert!(table.starts_with(chemuson_desktop::spectra::CAVEAT), "{table}");
    assert!(
        chemuson_desktop::spectra::CAVEAT.contains("No son datos experimentales"),
        "la advertencia dejó de decir lo que tiene que decir"
    );
    assert!(table.contains("7.20\t5\taromático"), "{table}");
}

/// Un ion se ve como está dibujado: ni se protona otra vez ni se le cambia la carga.
#[test]
fn an_ion_is_not_protonated_again() {
    let ammonium = of("[NH4+]", Some(18.033_826));
    let labels: Vec<_> = ammonium.mass.iter().map(|peak| (peak.mz, peak.label)).collect();
    assert_eq!(labels, [(18.0338, "ion dibujado")]);
    let acetate = of("CC(=O)[O-]", Some(59.013_853));
    assert_eq!(acetate.mass[0].mz, 59.0139, "a un anión le sobra un electrón");
    let double = of("[NH3+]CC[NH3+]", Some(62.083_301));
    assert_eq!(double.mass[0].mz, 31.0417, "con dos cargas, la mitad");
    assert_eq!(double.mass[0].charge, 2);
    let methyl = of("[CH3]", Some(15.023_475));
    assert_eq!((methyl.mass[0].label, methyl.mass[0].mz), ("[M]⁺", 15.0229), "un radical pierde el suelto");
    assert!(of("[Na+].[Cl-]", Some(57.95862)).mass.is_empty(), "una sal no tiene un pico molecular");
}
