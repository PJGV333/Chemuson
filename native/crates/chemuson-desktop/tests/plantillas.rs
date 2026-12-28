//! Las plantillas incluidas: la molécula que prometen y cómo están trazadas.
//!
//! La referencia está escrita aquí. Un retoque gráfico puede cambiar el
//! dibujo, pero no la molécula; si cambia la molécula, esta prueba lo dice.
#![cfg(feature = "rdkit")]

use chemuson_chemistry::{formats, worker, Service};
use chemuson_document::{Atom, Bond};

fn service() -> Service {
    Service::new(env!("CARGO_BIN_EXE_chemuson-desktop").into(), vec![worker::ARGUMENT.to_owned()])
}

/// Nombre, fórmula e InChIKey de cada plantilla, en el orden en que salen.
const EXPECTED: [(&str, &str, &str); 90] = [
    ("Benceno", "C6H6", "UHOVQNZJYSORNB-UHFFFAOYSA-N"),
    ("Naftaleno", "C10H8", "UFWIBTONFRDIAS-UHFFFAOYSA-N"),
    ("Antraceno", "C14H10", "MWPLVEDNUUSJAV-UHFFFAOYSA-N"),
    ("Fenantreno", "C14H10", "YNPNZTXNASCQKK-UHFFFAOYSA-N"),
    ("Pireno", "C16H10", "BBEAQIROQSPTKN-UHFFFAOYSA-N"),
    ("Bifenilo", "C12H10", "ZUOUZKKEUPVFJK-UHFFFAOYSA-N"),
    ("Fluoreno", "C13H10", "NIHNNTQXNPWCJQ-UHFFFAOYSA-N"),
    ("Azuleno", "C10H8", "CUFNKYGDVFVPHO-UHFFFAOYSA-N"),
    ("Piridina", "C5H5N", "JUJWROOIHBZHMG-UHFFFAOYSA-N"),
    ("Pirimidina", "C4H4N2", "CZPWVGJYEJSRLH-UHFFFAOYSA-N"),
    ("Pirazina", "C4H4N2", "KYQCOXFCLRTKLS-UHFFFAOYSA-N"),
    ("Piridazina", "C4H4N2", "PBMFSQRYOILNGV-UHFFFAOYSA-N"),
    ("Pirrol", "C4H5N", "KAESVJOAVNADME-UHFFFAOYSA-N"),
    ("Furano", "C4H4O", "YLQBMQCUIZJEEH-UHFFFAOYSA-N"),
    ("Tiofeno", "C4H4S", "YTPLMLYBLZKORZ-UHFFFAOYSA-N"),
    ("Imidazol", "C3H4N2", "RAXXELZNTBOGNW-UHFFFAOYSA-N"),
    ("Pirazol", "C3H4N2", "WTKZEGDFNFYCGP-UHFFFAOYSA-N"),
    ("Oxazol", "C3H3NO", "ZCQWOFVYLHDMMC-UHFFFAOYSA-N"),
    ("Isoxazol", "C3H3NO", "CTAPFRYPJLPFDF-UHFFFAOYSA-N"),
    ("Tiazol", "C3H3NS", "FZWLAAWBMGSTSO-UHFFFAOYSA-N"),
    ("1,2,3-Triazol", "C2H3N3", "QWENRTYMTSOGBR-UHFFFAOYSA-N"),
    ("Tetrazol", "CH2N4", "KJUGUADJHNHALS-UHFFFAOYSA-N"),
    ("Indol", "C8H7N", "SIKJAQJRHWYJAI-UHFFFAOYSA-N"),
    ("Benzimidazol", "C7H6N2", "HYZJCKYKOHLVJF-UHFFFAOYSA-N"),
    ("Benzofurano", "C8H6O", "IANQTJSKSUMEQM-UHFFFAOYSA-N"),
    ("Benzotiofeno", "C8H6S", "FCEHBMOGCRZNNI-UHFFFAOYSA-N"),
    ("Quinolina", "C9H7N", "SMWDFEZZVXVKRB-UHFFFAOYSA-N"),
    ("Isoquinolina", "C9H7N", "AWJUIBRHMBBTKR-UHFFFAOYSA-N"),
    ("Carbazol", "C12H9N", "UJOBWOGCFQCDNV-UHFFFAOYSA-N"),
    ("Acridina", "C13H9N", "DZBUGLKDJFMEHC-UHFFFAOYSA-N"),
    ("Cumarina", "C9H6O2", "ZYGHJZDHTFUPRJ-UHFFFAOYSA-N"),
    ("Pirrolidina", "C4H9N", "RWRDLPDLKQPQOW-UHFFFAOYSA-N"),
    ("Piperidina", "C5H11N", "NQRYJNQNLNOLGT-UHFFFAOYSA-N"),
    ("Piperazina", "C4H10N2", "GLUUGHFHXGJENI-UHFFFAOYSA-N"),
    ("Morfolina", "C4H9NO", "YNAVUWVOSKDBBP-UHFFFAOYSA-N"),
    ("Glicina", "C2H5NO2", "DHMQDGOQFOQNFH-UHFFFAOYSA-N"),
    ("L-Alanina", "C3H7NO2", "QNAYBMKLOCPYGJ-REOHCLBHSA-N"),
    ("L-Valina", "C5H11NO2", "KZSNJWFQEVHDMF-BYPYZUCNSA-N"),
    ("L-Leucina", "C6H13NO2", "ROHFNLRQFUQHCH-YFKPBYRVSA-N"),
    ("L-Isoleucina", "C6H13NO2", "AGPKZVBTJJNPAG-WHFBIAKZSA-N"),
    ("L-Prolina", "C5H9NO2", "ONIBWKKTOPOVIA-BYPYZUCNSA-N"),
    ("L-Fenilalanina", "C9H11NO2", "COLNVLDHVKWLRT-QMMMGPOBSA-N"),
    ("L-Tirosina", "C9H11NO3", "OUYCCCASQSFEME-QMMMGPOBSA-N"),
    ("L-Triptófano", "C11H12N2O2", "QIVBCDIJIAJPQS-VIFPVBQESA-N"),
    ("L-Serina", "C3H7NO3", "MTCFGRXMJLQNBG-REOHCLBHSA-N"),
    ("L-Treonina", "C4H9NO3", "AYFVYJQAPQTCCC-GBXIJSLDSA-N"),
    ("L-Cisteína", "C3H7NO2S", "XUJNEKJLAYXESH-REOHCLBHSA-N"),
    ("L-Metionina", "C5H11NO2S", "FFEARJCKVFRZRR-BYPYZUCNSA-N"),
    ("L-Asparagina", "C4H8N2O3", "DCXYFEDJOCDNAF-REOHCLBHSA-N"),
    ("L-Glutamina", "C5H10N2O3", "ZDXPYRJPNDTMRX-VKHMYHEASA-N"),
    ("Ácido L-aspártico", "C4H7NO4", "CKLJMWTZIZZHCS-REOHCLBHSA-N"),
    ("Ácido L-glutámico", "C5H9NO4", "WHUUTDBJXJRKMK-VKHMYHEASA-N"),
    ("L-Lisina", "C6H14N2O2", "KDXKERNSBIXSRK-YFKPBYRVSA-N"),
    ("L-Arginina", "C6H14N4O2", "ODKSFYDXXFIFQN-BYPYZUCNSA-N"),
    ("L-Histidina", "C6H9N3O2", "HNDVDQJCIGZPNO-YFKPBYRVSA-N"),
    ("Adenina", "C5H5N5", "GFFGJBXGBJISGV-UHFFFAOYSA-N"),
    ("Guanina", "C5H5N5O", "UYTPUPDQBNUYGX-UHFFFAOYSA-N"),
    ("Citosina", "C4H5N3O", "OPTASPLRGRRNAP-UHFFFAOYSA-N"),
    ("Timina", "C5H6N2O2", "RWQNBRDOKXIBIV-UHFFFAOYSA-N"),
    ("Uracilo", "C4H4N2O2", "ISAKRJDGNUQOIC-UHFFFAOYSA-N"),
    ("Adenosina", "C10H13N5O4", "OIRDTQYFTABQOQ-KQYNXXCUSA-N"),
    ("Timidina", "C10H14N2O5", "IQFYYKKMVGJFEH-XLPZGREQSA-N"),
    ("β-D-Glucopiranosa", "C6H12O6", "WQZGKKKJIJFFOK-VFUOTHLCSA-N"),
    ("Decalina", "C10H18", "NNBZCPXTIHJBJL-UHFFFAOYSA-N"),
    ("Norbornano", "C7H12", "UMRZSTCPUPJPOJ-UHFFFAOYSA-N"),
    ("Biciclo[2.2.2]octano", "C8H14", "GPRLTFBKWDERLU-UHFFFAOYSA-N"),
    ("Adamantano", "C10H16", "ORILYTVJVMAKLC-UHFFFAOYSA-N"),
    ("Cubano", "C8H8", "TXWRERCHRDBNLG-UHFFFAOYSA-N"),
    ("Esterano", "C17H28", "UACIBCPNAKBWHX-UHFFFAOYSA-N"),
    ("Colesterol", "C27H46O", "HVYWMOMLDIMFJA-DPAQBDIFSA-N"),
    ("Bencilpenicilina", "C16H18N2O4S", "JGSARLDLIJGVTE-MBNYWOFBSA-N"),
    ("2,2'-Bipiridina", "C10H8N2", "ROFVEXUMMXZLPA-UHFFFAOYSA-N"),
    ("1,10-Fenantrolina", "C12H8N2", "DGEZNRSVGBDHLK-UHFFFAOYSA-N"),
    ("Etilendiamina", "C2H8N2", "PIICEJLVQHRZGT-UHFFFAOYSA-N"),
    ("Acetilacetona", "C5H8O2", "YRKCREAYFQTBPV-UHFFFAOYSA-N"),
    ("EDTA", "C10H16N2O8", "KCXVZYZYPLLWCC-UHFFFAOYSA-N"),
    ("Trifenilfosfina", "C18H15P", "RIOQSEWOXXDEQQ-UHFFFAOYSA-N"),
    ("18-Corona-6", "C12H24O6", "XEZNGIUYQVAUSS-UHFFFAOYSA-N"),
    ("Porfina", "C20H14N4", "RKCAIXNGYQCCAL-YYOYBPFYSA-N"),
    ("α-D-Glucosa, Haworth", "C6H12O6", "WQZGKKKJIJFFOK-DVKNGEFBSA-N"),
    ("β-D-Glucosa, Haworth", "C6H12O6", "WQZGKKKJIJFFOK-VFUOTHLCSA-N"),
    ("β-D-Ribosa, Haworth", "C5H10O5", "HMFHBZSHGGEWLO-TXICZTDVSA-N"),
    ("D-Glucosa, Fischer", "C6H12O6", "GZCGUPFRVQAUEE-SLPGGIOYSA-N"),
    ("Anillo de furanosa", "C4H8O", "WYURNTSHIVDZCO-UHFFFAOYSA-N"),
    ("Ciclohexano en silla", "C6H12", "XDTMQSROBMDMFD-UHFFFAOYSA-N"),
    ("La otra silla", "C6H12", "XDTMQSROBMDMFD-UHFFFAOYSA-N"),
    ("Ciclohexano en bote", "C6H12", "XDTMQSROBMDMFD-UHFFFAOYSA-N"),
    ("Caballete alternado", "C2H6", "OTMSDBZUPAUEDD-UHFFFAOYSA-N"),
    ("Caballete eclipsado", "C2H6", "OTMSDBZUPAUEDD-UHFFFAOYSA-N"),
    ("Caballete del butano", "C4H10", "IJDNQMDRQITEOD-UHFFFAOYSA-N"),
];

#[test]
fn every_template_keeps_the_molecule_it_promises() {
    let service = service();
    let templates = chemuson_desktop::templates::included();
    assert_eq!(templates.len(), EXPECTED.len(), "cambió el número de plantillas");
    for (template, (name, formula, key)) in templates.iter().zip(EXPECTED) {
        assert_eq!(template.name, name, "cambió el orden de las plantillas");
        let graph = template.fragment.document().graph();
        let (inchi, got) = formats::to_inchi(&service, graph).expect("el InChI");
        assert_eq!(got, key, "{name} ya no es la misma molécula");
        assert_eq!(inchi.split('/').nth(1), Some(formula), "{name} cambió de fórmula");
        assert!(graph.valence_issues().is_empty(), "{name} levanta un aviso de valencia");
    }
}

#[test]
fn every_template_is_drawn_to_the_same_scale() {
    // Una plantilla se pega en un dibujo que ya existe: si viene con otra
    // escala, el resultado no se puede mirar. Y ningún enlace puede pasar
    // por encima de un átomo ajeno, que era lo que hacía que el cubano
    // pareciera tres cuadrados en fila.
    for template in chemuson_desktop::templates::included() {
        let name = &template.name;
        let graph = template.fragment.document().graph();
        let mut lengths = Vec::new();
        for bond in graph.bonds() {
            let (Some(a), Some(b)) = (graph.atom(bond.a1_id), graph.atom(bond.a2_id)) else {
                continue;
            };
            let length = (a.x - b.x).hypot(a.y - b.y);
            // El eje de un caballete se dibuja largo a propósito: es lo que
            // da la profundidad y lo que deja ver los seis sustituyentes.
            let axis = graph.bonds_of(a.id).count() == 4 && graph.bonds_of(b.id).count() == 4;
            let most = if axis { 110.0 } else { 66.0 };
            assert!((24.0..=most).contains(&length), "{name}: un enlace de {length:.1}");
            lengths.push(length);
            for other in graph.atoms().filter(|o| o.id != bond.a1_id && o.id != bond.a2_id) {
                let (vx, vy) = (b.x - a.x, b.y - a.y);
                let t = (((other.x - a.x) * vx + (other.y - a.y) * vy) / (vx * vx + vy * vy)).clamp(0.0, 1.0);
                let away = (a.x + vx * t - other.x).hypot(a.y + vy * t - other.y);
                assert!(away > 6.0, "{name}: un enlace pasa a {away:.1} de otro átomo");
            }
        }
        let mean = lengths.iter().sum::<f64>() / lengths.len() as f64;
        assert!((34.0..=50.0).contains(&mean), "{name}: lado medio de {mean:.1}");
        for one in graph.atoms() {
            for other in graph.atoms().filter(|o| o.id > one.id) {
                let apart = (one.x - other.x).hypot(one.y - other.y);
                assert!(apart > 14.0, "{name}: dos átomos a {apart:.1}");
            }
        }
    }
}

#[test]
fn no_template_loses_a_bond_wherever_it_is_drawn() {
    // Las noventa plantillas, dibujadas donde están y otra vez lejos del
    // origen. Lo que se dibuja de cada enlace tiene que ser lo que mide,
    // menos lo que le quiten los rótulos de sus propios extremos.
    for (dx, dy) in [(0.0, 0.0), (640.0, 480.0)] {
        for template in chemuson_desktop::templates::included() {
            let name = &template.name;
            let mut document = template.fragment.document().clone();
            if dx != 0.0 || dy != 0.0 {
                let places: Vec<_> = document.graph().atoms().map(|a| (a.id, a.x + dx, a.y + dy)).collect();
                for (id, x, y) in places {
                    document.move_atom(id, x, y);
                }
            }
            let graph = document.graph();
            let scene = chemuson_render::build(&document);
            // Un átomo lleva rótulo si el dibujo le pone algo encima; se le
            // pregunta al dibujo en vez de adivinarlo por el elemento.
            let writes = |id| scene.node(chemuson_render::ObjectRef::Atom(id)).is_some();
            let labelled: Vec<(f64, f64)> =
                graph.atoms().filter(|a| writes(a.id)).map(|a| (a.x, a.y)).collect();
            for bond in graph.bonds() {
                let (Some(a), Some(b)) = (graph.atom(bond.a1_id), graph.atom(bond.a2_id)) else {
                    continue;
                };
                let whole = (a.x - b.x).hypot(a.y - b.y);
                let Some(node) = scene.node(chemuson_render::ObjectRef::Bond(bond.id)) else {
                    panic!("{name}: el enlace {} no se dibuja", bond.id);
                };
                let drawn = node
                    .prims
                    .iter()
                    .map(|prim| prim.segments().iter().map(|(p, q)| p.distance(*q)).sum::<f64>())
                    .fold(0.0, f64::max);
                // Un rótulo ajeno encima del enlace sí puede cortarlo; se
                // mira aquí, con geometría de la prueba, no con la del
                // dibujo.
                let crossed = labelled.iter().any(|(x, y)| {
                    if (*x == a.x && *y == a.y) || (*x == b.x && *y == b.y) {
                        return false;
                    }
                    let (vx, vy) = (b.x - a.x, b.y - a.y);
                    let t = (((x - a.x) * vx + (y - a.y) * vy) / (vx * vx + vy * vy)).clamp(0.0, 1.0);
                    (a.x + vx * t - x).hypot(a.y + vy * t - y) < 22.0
                });
                if crossed {
                    continue;
                }
                let mine = usize::from(writes(a.id)) + usize::from(writes(b.id));
                let least = [0.85, 0.62, 0.40][mine.min(2)] * whole;
                assert!(
                    drawn >= least,
                    "{name} en ({dx},{dy}): del enlace {} se dibujan {drawn:.1} de {whole:.1}",
                    bond.id
                );
            }
        }
    }
}

#[test]
fn a_template_does_not_rub_out_what_is_around_it() {
    // Cada plantilla, puesta en medio de una rejilla de enlaces pelados que
    // no tienen nada que ver con ella. Ninguno puede perder tinta.
    //
    // La rejilla cubre bastante más terreno que la plantilla a propósito: la
    // caja de tinta de un rótulo llegó a calcularse al doble de distancia
    // del origen y borraba enlaces de otra molécula; con la plantilla en
    // (320,240), ese doble cae dentro de la rejilla.
    for template in chemuson_desktop::templates::included() {
        let name = &template.name;
        let mut document = template.fragment.document().clone();
        let places: Vec<_> = document.graph().atoms().map(|a| (a.id, a.x + 320.0, a.y + 240.0)).collect();
        for (id, x, y) in places {
            document.move_atom(id, x, y);
        }
        let mut witnesses = Vec::new();
        for row in 0..7 {
            for column in 0..9 {
                let (x, y) = (f64::from(column) * 160.0, f64::from(row) * 160.0);
                // Lejos de la plantilla, que ocupa el centro.
                if (x - 360.0).abs() < 200.0 && (y - 280.0).abs() < 200.0 {
                    continue;
                }
                let left = document.add_atom(Atom::new("C", x, y));
                let right = document.add_atom(Atom::new("C", x + 40.0, y));
                let bond = document.add_bond(Bond::new(left, right)).expect("el testigo");
                witnesses.push(bond);
            }
        }
        let scene = chemuson_render::build(&document);
        for id in witnesses {
            let node = scene
                .node(chemuson_render::ObjectRef::Bond(id))
                .unwrap_or_else(|| panic!("{name}: el testigo {id} no se dibuja"));
            let drawn: f64 =
                node.prims.iter().flat_map(chemuson_render::Prim::segments).map(|(p, q)| p.distance(q)).sum();
            assert!(drawn > 39.0, "{name}: de un testigo de 40 se dibujan {drawn:.1}");
        }
    }
}
