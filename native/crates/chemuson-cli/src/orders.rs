//! Las órdenes. Cada una lee lo que necesita, pregunta a la química y
//! devuelve un objeto JSON; ninguna escribe nada sin que se lo pidan.

use std::path::{Path, PathBuf};

use chemuson_chemistry::client::{Cancel, Service};
use chemuson_chemistry::elemental::{Pattern, Species};
use chemuson_chemistry::formats::{self, Format};
use chemuson_chemistry::{cml, elemental, molfile, naming, redraw};
use chemuson_document::stereo::legacy_reviews;
use chemuson_document::{persistence, Document, MolGraph, Point, Rect, Selection};
use serde_json::{json, Value};

use crate::args::Args;
use crate::salida::{failed, failed_with, Answer, Code, Failure, API};

pub fn run(args: &Args) -> Answer {
    match args.order.as_str() {
        "capabilities" => capabilities(args),
        "draw" => draw(args),
        "analyze" => analyze(args),
        "validate" => validate(args),
        "name" => name(args),
        "clean2d" => clean2d(args),
        "export" => export(args),
        "elemental" => elemental_analysis(args),
        "perceive" => perceive(args),
        other => Err(failed(Code::Usage, "unknown_command", format!("No conozco la orden «{other}»."))),
    }
}

// --- lo que entra y lo que sale -------------------------------------------

fn only(args: &Args, known: &[&str]) -> Result<(), Failure> {
    args.only(known).map_err(|trouble| failed(Code::Usage, "unknown_option", trouble.message()))
}

/// El documento que se va a trabajar: de un archivo o de un SMILES.
fn source(args: &Args, service: &Service) -> Result<(Document, String), Failure> {
    match (args.text("--in"), args.text("--smiles")) {
        (Some(_), Some(_)) => Err(failed(Code::Usage, "two_sources", "Elige una cosa: «--in» o «--smiles».")),
        (Some(path), None) => {
            Ok((read_file(service, Path::new(path), args.text("--record"))?, path.to_owned()))
        }
        (None, Some(smiles)) => {
            let graph = from_smiles(service, smiles)?;
            Ok((document_of(&graph), smiles.to_owned()))
        }
        (None, None) => Err(failed(Code::Usage, "no_source", "Dime qué molécula: «--in» o «--smiles».")),
    }
}

/// Los formatos de estructura que se leen, por su extensión. Son los que también se escriben.
const MOL: [&str; 2] = ["mol", "mdl"];
const SDF: [&str; 2] = ["sdf", "sd"];

/// Un documento, o una estructura de otro programa leída como la lee el escritorio.
///
/// Manda la extensión, salvo que dentro haya un documento: uno llamado «.mol» ya se podía leer.
fn read_file(service: &Service, path: &Path, record: Option<&str>) -> Result<Document, Failure> {
    let extension = path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_lowercase();
    let (mol, sdf) = (MOL.contains(&&*extension), SDF.contains(&&*extension));
    if record.is_some() && !sdf {
        return Err(failed(Code::Usage, "no_records", "«--record» elige una estructura de un «.sdf»."));
    }
    if !mol && !sdf && extension != "cml" {
        return read_document(path);
    }
    let bytes = std::fs::read(path).map_err(|error| {
        failed(Code::Input, "cannot_read", format!("No se pudo leer «{}»: {error}", path.display()))
    })?;
    let text = String::from_utf8_lossy(&bytes);
    let text = text.trim_start_matches('\u{feff}');
    if text.trim_start().starts_with('{') {
        return read_document(path);
    }
    let bad = |why: String| {
        failed(
            Code::Invalid,
            "bad_structure",
            format!("No se pudo leer la estructura de «{}»: {why}", path.display()),
        )
    };
    if extension == "cml" {
        let reading = cml::read(service, text).map_err(bad)?;
        if reading.unread_stereo > 0 {
            let n = reading.unread_stereo;
            crate::salida::warn(format!(
                "El CML trae {n} indicaciones de estereoquímica que no se entendieron."
            ));
        }
        let mut document = document_of(&reading.graph);
        // Lo que el archivo no aclara queda pendiente en el documento, igual que al abrirlo en el escritorio.
        let mut state = document.stereo().clone();
        if reading.legacy {
            state.pending_reviews = legacy_reviews(document.graph());
            state.convention_current = state.pending_reviews.is_empty();
            if !state.convention_current {
                crate::salida::warn(
                    "El CML es de una versión anterior y sus cuñas admiten dos lecturas.".into(),
                );
            }
        }
        if reading.undeclared_double_bonds {
            state.pending_ez = chemuson_chemistry::stereo::undeclared_double_bonds(document.graph());
        }
        document.set_review(state);
        on_the_page(&mut document);
        return Ok(document);
    }
    let blocks = molfile::split_sdf(text);
    let block = match (record, blocks.len()) {
        (_, 0) => return Err(bad("está vacío.".into())),
        (None, 1) => &blocks[0],
        (None, many) => {
            let say = format!("«{}» trae {many} estructuras.", path.display());
            let how = if sdf { " Elige una con «--record», contando desde 1." } else { "" };
            let count = json!({"records": many});
            return Err(failed_with(Code::Usage, "several_structures", format!("{say}{how}"), count));
        }
        (Some(which), many) => {
            let at =
                which.parse::<usize>().ok().and_then(|at| at.checked_sub(1)).and_then(|at| blocks.get(at));
            at.ok_or_else(|| {
                let say = format!("No hay estructura «{which}»: el archivo trae {many}, contadas desde 1.");
                failed_with(Code::Usage, "no_such_record", say, json!({"records": many}))
            })?
        }
    };
    let graph = formats::from_mol(service, block).map_err(bad)?;
    if graph.is_empty() {
        return Err(bad("no tiene ningún átomo.".into()));
    }
    molfile::unread(block).into_iter().for_each(crate::salida::warn);
    let mut document = document_of(&graph);
    on_the_page(&mut document);
    Ok(document)
}

fn read_document(path: &Path) -> Result<Document, Failure> {
    persistence::load_file(path).map_err(|error| match error {
        persistence::LoadError::Io(io) => {
            failed(Code::Input, "cannot_read", format!("No se pudo leer «{}»: {io}", path.display()))
        }
        other => failed(
            Code::Invalid,
            "not_a_document",
            format!("«{}» no es un documento de ChemUSON: {other}", path.display()),
        ),
    })
}

fn from_smiles(service: &Service, smiles: &str) -> Result<MolGraph, Failure> {
    let (graph, warning) = formats::from_smiles_telling(service, smiles.trim())
        .map_err(|error| failed(Code::Invalid, "bad_smiles", error))?;
    warning.into_iter().for_each(crate::salida::warn);
    Ok(graph)
}

fn document_of(graph: &MolGraph) -> Document {
    let mut document = Document::new();
    document.amend(|document| {
        for atom in graph.atoms() {
            document.add_atom(atom.clone());
        }
        for bond in graph.bonds() {
            document.add_bond(bond.clone());
        }
    });
    document
}

fn service() -> Result<Service, Failure> {
    Service::of_this_program().map_err(|error| {
        failed(Code::Chemistry, "no_engine", format!("No se pudo arrancar el motor químico: {error}"))
    })
}

fn chemistry<T>(result: Result<T, impl std::fmt::Display>) -> Result<T, Failure> {
    result.map_err(|error| failed(Code::Chemistry, "chemistry_failed", error.to_string()))
}

/// Escribe sin pisar nada que no se haya autorizado pisar, y de una vez: un
/// corte de luz a media escritura no deja el archivo anterior a medias.
fn put(args: &Args, path: &Path, bytes: &[u8]) -> Result<Value, Failure> {
    if path.exists() && !args.has("--force") {
        return Err(failed(
            Code::Exists,
            "already_exists",
            format!("«{}» ya existe. Añade «--force» si quieres sustituirlo.", path.display()),
        ));
    }
    persistence::write_atomic(path, bytes).map_err(|error| {
        failed(Code::Output, "cannot_write", format!("No se pudo escribir «{}»: {error}", path.display()))
    })?;
    Ok(json!({"path": path.display().to_string(), "bytes": bytes.len(),
              "replaced": args.has("--force")}))
}

// --- las órdenes ----------------------------------------------------------

const FILE: &str = "archivo de partida: .cmsn, .mol, .sdf o .cml";

/// El catálogo: qué órdenes hay, qué pide cada una y qué devuelve. Está
/// pensado para que un programa lo lea —un servidor MCP, por ejemplo— sin
/// tener que entender la ayuda escrita para personas.
fn capabilities(args: &Args) -> Answer {
    only(args, &[])?;
    let order = |name: &str, about: &str, takes: Value, gives: Value| json!({"name": name, "summary": about, "arguments": takes, "result": gives});
    let arg = |name: &str, about: &str, needed: bool| json!({"name": name, "summary": about, "required": needed, "takes_value": true});
    let source = json!([
        arg("--in", FILE, false),
        arg("--record", "cuál de las estructuras de un .sdf, desde 1", false),
        arg("--smiles", "estructura escrita como SMILES", false),
    ]);
    Ok(json!({
        "api": API,
        "program": "chemuson-cli",
        "version": env!("CARGO_PKG_VERSION"),
        "offline": true,
        "uses_python": false,
        "asks_a_language_model": false,
        "opens_a_port": false,
        "overwrites_without_asking": false,
        "commands": [
            order("capabilities", "Este catálogo.", json!([]), json!(["api", "commands", "exit_codes"])),
            order("draw", "Construye la estructura de un SMILES, con sus coordenadas.",
                  json!([arg("--smiles", "estructura", true), arg("--out", "dónde guardar el .cmsn", false)]),
                  json!(["atoms", "bonds", "formula", "written"])),
            order("analyze", "Fórmula, masas, SMILES canónico, InChI y anillos.",
                  source.clone(), json!(["formula", "weight", "monoisotopic",
                                         "monoisotopic_missing", "smiles", "inchi",
                                         "inchikey", "atoms", "bonds", "rings", "composition",
                                         "charge", "electrons", "ion", "components",
                                         "undefined_because", "coherence", "relations"])),
            order("validate", "Comprueba valencias y aromáticos del documento.",
                  source.clone(), json!(["valid", "issues"])),
            order("name", "Nombre IUPAC de la estructura.",
                  json!([arg("--in", FILE, false),
                         arg("--record", "cuál de las estructuras de un .sdf, desde 1", false),
                         arg("--smiles", "estructura escrita como SMILES", false),
                         json!({"name": "--adduct",
                                "summary": "las moléculas neutras que hay juntas forman un aducto",
                                "required": false, "takes_value": false}),
                         json!({"name": "--explain",
                                "summary": "añade las decisiones: candidatos, descartados y regla de cada una",
                                "required": false, "takes_value": false})]),
                  json!(["name", "omits", "status", "why", "partial", "alternative", "preference",
                         "relations", "explanation"])),
            order("clean2d", "Vuelve a dibujar las coordenadas; dice qué moléculas no pudo.",
                  json!([arg("--in", FILE, true), arg("--record", "cuál de las estructuras de un .sdf, desde 1", false),
                         arg("--out", "destino", true),
                         arg("--aim", "clean o tidy", false)]),
                  json!(["status", "moved", "attempted", "redrawn", "could_not", "quality", "written"])),
            order("export", "Escribe el dibujo o la estructura en otro formato.",
                  json!([arg("--in", FILE, false), arg("--record", "cuál de las estructuras de un .sdf, desde 1", false),
                         arg("--smiles", "estructura", false),
                         arg("--out", "destino; el formato sale de su extensión", true),
                         arg("--format", "forzar el formato", false),
                         json!({"name": "--strict", "summary": "no escribir si se pierde química",
                                "required": false, "takes_value": false})]),
                  json!(["format", "written", "losses"])),
            order("perceive", "Lo que el motor de percepción ve: anillos, electrones, simetría y grupos.",
                  json!([arg("--in", FILE, false), arg("--record", "cuál de las estructuras de un .sdf, desde 1", false),
                         arg("--smiles", "estructura", false),
                         arg("--policy", "covalent, coordination o everything", false),
                         json!({"name": "--explain-cip",
                                "summary": "por qué cada centro y cada doble enlace lleva su descriptor",
                                "required": false, "takes_value": false})]),
                  json!(["atoms", "bonds", "rings", "ring_systems", "ring_set_is_ambiguous",
                         "symmetry_classes", "atom_details", "functional_groups", "unsaturation",
                         "possible_stereo", "stereo_not_covered", "unread_projections", "descriptors",
                         "coordination"])),
            order("elemental", "Análisis elemental de una fórmula.",
                  json!([arg("--formula", "por ejemplo C6H6", true),
                         arg("--found", "lo medido, «C:92.3,H:7.7»", false)]),
                  json!(["formula", "weight", "monoisotopic", "monoisotopic_missing",
                         "percentages", "deviations"])),
        ],
        "general_options": [
            arg("--force", "sustituye el destino si ya existe", false),
            arg("--pretty", "JSON con sangrado", false),
            arg("--quiet", "sin explicaciones por el error estándar", false),
        ],
        "exit_codes": [
            {"code": 0, "name": "fine", "meaning": "hecho"},
            {"code": 1, "name": "usage", "meaning": "la orden o sus opciones no se entienden"},
            {"code": 2, "name": "input", "meaning": "no se pudo leer lo pedido"},
            {"code": 3, "name": "invalid", "meaning": "no es un documento o una estructura válida"},
            {"code": 4, "name": "chemistry", "meaning": "el motor químico no pudo, o lo hizo sólo en parte"},
            {"code": 5, "name": "exists", "meaning": "el destino ya existe y no se autorizó sustituirlo"},
            {"code": 6, "name": "output", "meaning": "no se pudo escribir"},
        ],
        "formats": {
            "read": ["cmsn", "smiles", "mol", "sdf", "cml"],
            "read_details": {"mol": ["V2000", "V3000"], "extensions": ["cmsn", "mol", "mdl", "sdf", "sd", "cml"]},
            "write": ["cmsn", "svg", "png", "mol", "smi", "inchi", "cml"],
        },
    }))
}

/// Cuántos descriptores auxiliares se cuentan por sitio. Los demás se dicen en número.
const MARKS: usize = 200;

/// Las decisiones que dieron un descriptor, tal como las tomó el motor.
fn explained(
    m: &chemuson_cpe::Molecule,
    layout: &chemuson_cpe::stereo::Layout,
    found: &chemuson_cpe::stereo::Assignment,
) -> Value {
    use chemuson_cpe::cip::auxiliary::Mark;
    use chemuson_cpe::stereo::{Hand, Ligand, Side};
    let ligand = |ligand: &Ligand| match ligand {
        Ligand::Atom(atom) => json!(m.atom_id(*atom)),
        Ligand::Hydrogen => json!("H"),
        Ligand::LonePair => json!("lone-pair"),
    };
    let ends: Vec<usize> = match found.site.ends(m, layout)[..] {
        [(a, _), (b, _)] => vec![a, b],
        _ => vec![found.site.atom],
    };
    let ranked: Vec<Value> = found
        .judged
        .iter()
        .zip(&ends)
        .map(|(judged, end)| {
            let decisions: Vec<Value> = judged
                .reasons
                .iter()
                .zip(judged.order.windows(2))
                .map(|(reason, pair)| {
                    let node = |atom: Option<u32>, copy: bool| {
                        json!({"atom": atom.map(|atom| m.atom_id(atom as usize)), "duplicate": copy})
                    };
                    json!({
                        "between": [ligand(&pair[0]), ligand(&pair[1])],
                        "rule": reason.rule.map(|rule| rule.name()),
                        "sphere": reason.rule.map(|_| reason.sphere),
                        "nodes": reason.rule.map(|_| {
                            [node(reason.atoms.0, reason.copies.0), node(reason.atoms.1, reason.copies.1)]
                        }),
                        "told": reason.told(),
                    })
                })
                .collect();
            let marks: Vec<Value> = judged
                .marks
                .iter()
                .map(|seen| {
                    let (class, letter) = match seen.mark {
                        Mark::Flat => ("none", None),
                        Mark::Chiral(hand) if seen.axis => {
                            ("chiral-axis", hand.map(|h| if h == Hand::R { "M" } else { "P" }))
                        }
                        Mark::Pseudo(hand) if seen.axis => {
                            ("pseudoasymmetric-axis", hand.map(|h| if h == Hand::R { "m" } else { "p" }))
                        }
                        Mark::Plain(side) => ("double-bond", side.map(Side::letter)),
                        Mark::Chiral(hand) => ("chiral", hand.map(Hand::letter)),
                        Mark::Pseudo(hand) => {
                            ("pseudoasymmetric", hand.map(|h| if h == Hand::R { "r" } else { "s" }))
                        }
                        Mark::Blind => ("unknown", None),
                    };
                    json!({
                        "atom": m.atom_id(seen.atom),
                        "path": seen.path.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>(),
                        "class": class,
                        "descriptor": letter,
                    })
                })
                .collect();
            json!({
                "at": m.atom_id(*end),
                "priority": judged.order.iter().map(ligand).collect::<Vec<_>>(),
                "decisions": decisions,
                "auxiliary": marks,
                "auxiliary_found": judged.marks_found,
                "auxiliary_truncated": judged.marks_found > judged.marks.len(),
                "nodes": judged.nodes,
                "spheres": judged.spheres,
                "work": judged.work,
            })
        })
        .collect();
    let chain = found.site.chain.and_then(|chain| layout.chains.get(chain));
    let geometry = match (found.site.bond, chain) {
        (None, Some(chain)) => chain.seen.map(|seen| {
            let ligands: Vec<_> = seen.ligands.iter().map(ligand).collect();
            if chain.twisted() {
                json!({"ligands": ligands, "turn": if seen.together { "clockwise" } else { "counterclockwise" }})
            } else {
                json!({"ligands": ligands, "same_side": seen.together})
            }
        }),
        (None, None) => layout.centres[found.site.atom].map(|centre| {
            json!({
                "seen_from": ligand(&centre.ligands[0]),
                "others": centre.ligands[1..].iter().map(ligand).collect::<Vec<_>>(),
                "turn": if centre.counterclockwise { "counterclockwise" } else { "clockwise" },
            })
        }),
        (Some(bond), _) => layout.bonds[bond].map(|planar| {
            json!({
                "ligands": planar.ligands.iter().map(ligand).collect::<Vec<_>>(),
                "same_side": planar.together,
            })
        }),
    };
    json!({
        "ranking": ranked,
        "geometry": geometry.as_ref().ok(),
        "geometry_missing_because": geometry.as_ref().err(),
    })
}

/// Lo que el motor de percepción ve en una molécula, sin preguntar a nadie
/// más: topología, anillos, electrones, simetría y grupos funcionales.
fn perceive(args: &Args) -> Answer {
    only(args, &["--in", "--record", "--smiles", "--policy", "--explain-cip"])?;
    let service = service()?;
    let (document, from) = source(args, &service)?;
    let graph = document.graph();
    if graph.atoms().len() == 0 {
        return Err(failed(Code::Invalid, "nothing_to_perceive", "No hay ningún átomo que mirar."));
    }
    let policy = match args.text("--policy").unwrap_or("covalent") {
        "covalent" => chemuson_cpe::Policy::Covalent,
        "coordination" => chemuson_cpe::Policy::WithCoordination,
        "everything" => chemuson_cpe::Policy::Everything,
        other => {
            return Err(failed(
                Code::Usage,
                "unknown_policy",
                format!("No conozco la política «{other}»: covalent, coordination o everything."),
            ))
        }
    };
    let m = chemuson_document::perception::photo(graph, policy);
    let rings = chemuson_cpe::cycles::perceive(&m);
    let descriptors = chemuson_cpe::descriptors::of(&m, true);
    let classes = chemuson_cpe::symmetry::classes(&m);
    let unsaturation = chemuson_cpe::chemistry::unsaturation(&m);
    let ring_systems: Vec<Value> = rings
        .systems
        .iter()
        .map(|system| {
            json!({
                "rings": system.rings.len(),
                "atoms": system.atoms.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>(),
                "kind": system.kind.name(),
            })
        })
        .collect();
    let aromaticity = chemuson_cpe::chemistry::aromaticity(&m, &rings);
    let ring_list: Vec<Value> = rings
        .rings
        .iter()
        .enumerate()
        .map(|(index, ring)| {
            let (answer, why) = aromaticity[index];
            json!({
                "size": ring.size(),
                "atoms": ring.atoms.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>(),
                "aromatic": match answer {
                    chemuson_cpe::chemistry::Aromatic::Yes => Some(true),
                    chemuson_cpe::chemistry::Aromatic::No => Some(false),
                    chemuson_cpe::chemistry::Aromatic::Unknown => None,
                },
                "why": why,
                "pi_electrons": chemuson_cpe::chemistry::ring_electrons(&m, &rings, index),
            })
        })
        .collect();
    let groups: Vec<Value> = chemuson_cpe::groups::find(&m)
        .iter()
        .map(|group| {
            json!({
                "kind": group.kind.key(),
                "name": group.kind.name(),
                "atoms": group.atoms.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>(),
            })
        })
        .collect();
    let hybrids: Vec<Value> = (0..m.atom_count())
        .map(|atom| {
            let (hybrid, origin) = chemuson_cpe::chemistry::hybridization(&m, atom);
            json!({
                "atom": m.atom_id(atom),
                "element": m.atoms()[atom].element,
                "hybridisation": hybrid.name(),
                "origin": origin.name(),
                "class": classes.of_atom[atom],
            })
        })
        .collect();
    // Lo que el dibujo declara en cada sitio, o por qué no se puede decir. Es el motor
    // propio quien lo decide, sin preguntar fuera.
    let explain = args.has("--explain-cip");
    let layout = chemuson_document::perception::layout(graph, &m);
    let marks = if explain { MARKS } else { 0 };
    let stereo: Vec<Value> = chemuson_cpe::stereo::assign(&m, &layout, marks)
        .iter()
        .map(|found| {
            let site = &found.site;
            let mut told = json!({
                "kind": match site.kind {
                    chemuson_cpe::stereo::Kind::Tetrahedral => "tetrahedral",
                    chemuson_cpe::stereo::Kind::DoubleBond => "double-bond",
                    chemuson_cpe::stereo::Kind::Cumulene => "cumulene",
                    chemuson_cpe::stereo::Kind::Axis => "axis",
                    chemuson_cpe::stereo::Kind::Dependent => "dependent",
                },
                "atom": m.atom_id(site.atom),
                "bond": site.bond.map(|bond| m.bond_id(bond)),
                "chain": site.chain.map(|chain| {
                    layout.chains[chain].atoms.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>()
                }),
                "why": site.why,
                "status": found.status.name(),
                "verdict": found.verdict().name(),
                "configuration": found.letter(),
                "undecided_because": found.why,
                "depends_on": found.depends_on.map(|atom| m.atom_id(atom)),
            });
            if explain {
                told["cip"] = explained(&m, &layout, found);
            }
            told
        })
        .collect();
    let uncovered: Vec<Value> = chemuson_cpe::coverage::uncovered(&m)
        .iter()
        .map(|zone| {
            json!({
                "family": zone.family.key(),
                "atoms": zone.atoms.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>(),
                "ortho_substituents": zone.crowded,
                "why": zone.family.why(),
            })
        })
        .collect();
    // Las esferas se miran siempre con sus flechas: sin ellas, a un metal le faltarían ligandos.
    let bound = chemuson_document::perception::structural(graph);
    let ids = |atoms: &[usize]| atoms.iter().map(|atom| bound.atom_id(*atom)).collect::<Vec<_>>();
    let coordination: Vec<Value> = chemuson_cpe::coordination::spheres(&bound)
        .iter()
        .map(|one| {
            let ligands: Vec<Value> = one
                .ligands
                .iter()
                .map(|ligand| {
                    json!({
                        "atoms": ids(&ligand.atoms),
                        "donors": ligand.sites.iter().map(|site| ids(site)).collect::<Vec<_>>(),
                        "denticity": ligand.denticity(),
                        "hapticity": ligand.hapticity(),
                        "charge": ligand.charge.ok(),
                        "charge_undetermined_because": ligand.charge.err().map(|why| why.why()),
                        "bridges_to": ids(&ligand.bridges),
                    })
                })
                .collect();
            json!({
                "metal": bound.atom_id(one.metal),
                "element": bound.atom(one.metal).element,
                "sites": one.sites(),
                "metal_bonds": ids(&one.metals),
                "oxidation_state": one.oxidation.ok(),
                "oxidation_undetermined_because": one.oxidation.err().map(|why| why.why()),
                "ligands": ligands,
            })
        })
        .collect();
    Ok(json!({
        "source": from,
        "policy": policy.name(),
        "coordination": coordination,
        "possible_stereo": stereo,
        "stereo_not_covered": uncovered,
        "unread_projections": chemuson_document::fischer::unread(graph, None),
        "skipped_bonds": m.skipped().len(),
        "atoms": m.atom_count(),
        "bonds": m.bond_count(),
        "fragments": descriptors.fragments,
        "cyclomatic": descriptors.cyclomatic,
        "rings": ring_list,
        "ring_systems": ring_systems,
        "ring_set_is_ambiguous": rings.ambiguous,
        "spiro_atoms": rings.spiro.iter().map(|atom| m.atom_id(*atom)).collect::<Vec<_>>(),
        "symmetry_classes": classes.count,
        "atom_details": hybrids,
        "functional_groups": groups,
        "unsaturation": {
            "from_formula": unsaturation.from_formula,
            "from_graph": unsaturation.from_graph,
            "agree": unsaturation.agree,
            "notes": unsaturation.notes,
        },
        "descriptors": {
            "heavy_atoms": descriptors.heavy_atoms,
            "wiener": descriptors.wiener,
            "zagreb_first": descriptors.zagreb_first,
            "zagreb_second": descriptors.zagreb_second,
            "randic": descriptors.randic,
            "rotatable_bonds": descriptors.rotatable,
            "diameter": descriptors.diameter,
            "notes": descriptors.notes,
        },
    }))
}

/// Las órdenes que guardan un documento no lo guardan con la extensión de otra cosa: un `.png` que
/// por dentro es un `.cmsn` no lo abre nadie, y la respuesta decía que había ido bien.
fn writes_a_document(out: &str) -> Result<(), Failure> {
    let extension = Path::new(out).extension().and_then(|e| e.to_str()).unwrap_or_default().to_lowercase();
    let others = ["svg", "png", "pdf", "emf", "mol", "sdf", "smi", "smiles", "inchi", "inchikey", "cml"];
    if !others.contains(&&*extension) {
        return Ok(());
    }
    let say = format!("Esta orden guarda un «.cmsn», no un «.{extension}». Para eso está «export».");
    Err(failed(Code::Usage, "bad_format", say))
}

/// En medio de la hoja, que es donde lo deja la ventana. El motor dibuja alrededor del origen, y al
/// abrir el documento tres cuartas partes quedaban fuera del papel.
fn on_the_page(document: &mut Document) {
    let points = document.graph().atoms().map(|atom| Point::new(atom.x, atom.y));
    let Some(bounds) = Rect::from_points(points) else { return };
    let (center, page) = (bounds.center(), document.settings());
    let (dx, dy) = (page.paper_width / 2.0 - center.x, page.paper_height / 2.0 - center.y);
    let atoms = document.graph().atoms().map(|atom| atom.id).collect();
    document.amend(|document| document.translate(&Selection { atoms, ..Selection::default() }, dx, dy));
}

fn draw(args: &Args) -> Answer {
    only(args, &["--smiles", "--out"])?;
    let smiles = args
        .text("--smiles")
        .ok_or_else(|| failed(Code::Usage, "no_source", "Dime qué dibujar con «--smiles»."))?;
    let destination = args.text("--out");
    destination.map_or(Ok(()), writes_a_document)?;
    let service = service()?;
    let graph = from_smiles(&service, smiles)?;
    let mut document = document_of(&graph);
    on_the_page(&mut document);
    let summary = chemistry(formats::summary(&service, &graph, &Cancel::new()))?;
    let species = Species::of_summary(&summary);
    let mut result = json!({
        "atoms": graph.atoms().len(),
        "bonds": graph.bonds().len(),
        "formula": species.as_ref().map(Species::formula),
    });
    if let Some(out) = destination {
        result["written"] = put(args, Path::new(out), persistence::to_string(&document).as_bytes())?;
    }
    Ok(result)
}

/// La masa monoisotópica, y los elementos por los que no se puede dar.
///
/// Un número al que le falta la contribución de un elemento es **peor que
/// ningún número**: tiene la pinta de una masa, se compara con un espectro y
/// no cuadra, y nada dice por qué. Cuando falta algo, aquí no sale masa: sale
/// qué falta.
///
/// Hay dos motivos para no darla. Que la composición no sea de una especie
/// discreta —un hemihidrato tiene masa molar, que es lo que se pesa, pero
/// ningún espectro ve medio oxígeno— o que de algún elemento no se tenga
/// tabulada la masa de su isótopo más abundante, que es lo que pasa con los
/// quince superpesados.
fn monoisotopic_of(composition: &elemental::Composition) -> (Option<f64>, Vec<String>) {
    if !composition.is_discrete() {
        return (None, Vec::new());
    }
    let (mass, missing) = composition.monoisotopic_weight();
    if missing.is_empty() {
        (Some(mass), Vec::new())
    } else {
        (None, missing)
    }
}

fn analyze(args: &Args) -> Answer {
    only(args, &["--in", "--record", "--smiles"])?;
    let service = service()?;
    let (document, from) = source(args, &service)?;
    let graph = document.graph().clone();
    if graph.atoms().len() == 0 {
        return Err(failed(Code::Invalid, "nothing_to_analyze", "No hay ningún átomo que analizar."));
    }
    let summary = chemistry(formats::summary(&service, &graph, &Cancel::new()))?;
    let whole = Species::of_summary(&summary);
    let composition = whole.as_ref().map(|species| &species.composition);
    // Con los electrones de la carga: la misma especie que la fórmula y que `summary.exact_mass`.
    let monoisotopic = whole.as_ref().and_then(Species::monoisotopic);
    let missing = composition.map_or(Vec::new(), |composition| monoisotopic_of(composition).1);
    // Lo que cuenta el documento por su lado. Si no cuadra con RDKit es que falta decir algo
    // en el dibujo, casi siempre unos hidrógenos, y la fórmula de arriba los supone.
    let parts = Species::of_drawing(&graph, &summary);
    let drawn = parts.as_deref().map(Species::together);
    let agree = whole.as_ref().zip(drawn.as_ref()).map(|(engine, drawn)| engine.formula() == drawn.formula());
    // Un m/z sin decir de qué ion es no dice nada: va con su fórmula y su carga. Es el ion tal como está
    // dibujado, sin protones ni metales añadidos.
    let ion = |species: &Species| {
        species.ion().map(|(mass, mz)| {
            json!({"species": species.formula(), "charge": species.charge, "adduct": null,
                   "mass": mass, "mz": mz})
        })
    };
    let components: Option<Vec<Value>> = parts.as_ref().map(|parts| {
        let tell = |species: &Species| {
            json!({"formula": species.formula(), "charge": species.charge,
                   "weight": species.composition.weight(),
                   "monoisotopic": species.monoisotopic(), "ion": ion(species)})
        };
        parts.iter().map(tell).collect()
    });
    // Con piezas declaradas, la fórmula de cada sustancia; de una mezcla no hay una del conjunto.
    let related = (!document.relations().is_empty()).then(|| {
        let (groups, stale) = elemental::related(&graph, document.relations(), &summary);
        let tell = |one: &elemental::Substance| {
            let sum = one.species.as_deref().map(Species::together);
            json!({"relation": one.kind.map(|kind| kind.name()), "pieces": one.pieces,
                   "formula": one.formula(), "charge": sum.as_ref().map(|sum| sum.charge),
                   "weight": sum.as_ref().map(|sum| sum.composition.weight()),
                   "monoisotopic": sum.as_ref().and_then(Species::monoisotopic)})
        };
        json!({"groups": groups.iter().map(tell).collect::<Vec<_>>(), "stale": stale})
    });
    let mut out = json!({
        "source": from,
        "atoms": graph.atoms().len(),
        "bonds": graph.bonds().len(),
        "formula": summary["formula"].as_str().unwrap_or_default(),
        "weight": composition.map(elemental::Composition::weight),
        "monoisotopic": monoisotopic,
        "monoisotopic_missing": missing,
        "charge": whole.as_ref().map(|species| species.charge),
        "electrons": whole.as_ref().and_then(Species::electrons),
        // De varias piezas sueltas no hay un ion: cada una lleva el suyo en `components`.
        "ion": whole.as_ref().filter(|_| parts.as_ref().is_none_or(|parts| parts.len() == 1)).and_then(ion),
        "isotopic_pattern": Pattern::of_summary(&summary).map(|pattern| {
            let peaks = pattern.peaks.iter().map(|(at, percent)| json!({"at": at, "percent": percent}));
            json!({"quantity": if pattern.mz { "m/z" } else { "mass" },
                   "unit": if pattern.mz { Value::Null } else { json!("Da") },
                   "species": pattern.species, "charge": pattern.charge, "adduct": null,
                   "peaks": peaks.collect::<Vec<_>>()})
        }),
        "components": components,
        "undefined_because": whole.is_none().then(|| summary["descriptors_error"].clone()),
        "coherence": {
            "agree": agree,
            "document_formula": drawn.as_ref().map(Species::formula),
            "engine_formula": whole.as_ref().map(Species::formula),
        },
        "composition": composition.map(|c| {
            c.percentages().into_iter().map(|(e, p)| json!({"element": e, "percent": p})).collect::<Vec<_>>()
        }),
        "summary": summary,
    });
    if let Some(related) = related {
        out["relations"] = related;
    }
    Ok(out)
}

fn validate(args: &Args) -> Answer {
    only(args, &["--in", "--record", "--smiles"])?;
    let service = service()?;
    let (document, from) = source(args, &service)?;
    let issues: Vec<Value> = document
        .graph()
        .valence_issues()
        .iter()
        .map(|issue| {
            json!({"atom": issue.atom.to_string(), "element": issue.element, "problem": problem_name(issue.problem),
                   "allowed": issue.allowed, "observed": issue.observed})
        })
        .collect();
    Ok(json!({"source": from, "valid": issues.is_empty(), "issues": issues,
              "atoms": document.graph().atoms().len()}))
}

fn problem_name(problem: chemuson_document::graph::ValenceProblem) -> &'static str {
    use chemuson_document::graph::ValenceProblem as P;
    match problem {
        P::Exceeded => "exceeded",
        P::Underfilled => "underfilled",
        P::Mismatch => "mismatch",
        P::Ambiguous => "ambiguous",
        P::Unkekulizable => "unkekulizable",
    }
}

fn name(args: &Args) -> Answer {
    only(args, &["--in", "--record", "--smiles", "--adduct", "--explain"])?;
    let service = service()?;
    let (document, from) = source(args, &service)?;
    // Que dos moléculas neutras formen un aducto lo dice quien pregunta, no el dibujo.
    let how = if args.has("--adduct") { naming::Together::Adduct } else { naming::Together::AsDrawn };
    let graph = document.graph();
    let (groups, stale) = if args.has("--adduct") {
        (Vec::new(), 0)
    } else {
        chemistry(naming::describe_related(&service, graph, document.relations(), &Cancel::new()))?
    };
    let report = match groups.is_empty() {
        true => chemistry(naming::describe_as(&service, graph, how, &Cancel::new()))?,
        false => naming::overall(&groups),
    };
    // Lo que el documento declara de sus piezas sueltas, si declara algo.
    let parts: Vec<Value> = groups
        .iter()
        .filter(|_| !document.relations().is_empty())
        .map(|one| {
            json!({"relation": one.kind.map(|kind| kind.name()), "pieces": one.pieces,
                   "name": one.report.name.as_ref().map(|name| &name.text), "note": one.note(graph)})
        })
        .collect();
    let related = (!parts.is_empty()).then(|| json!({"groups": parts, "stale": stale}));
    let status = report.status.name();
    // `name` sólo lleva un nombre que diga la molécula entera. Lo que se quedó a medias va en
    // `partial`, con su lista, para que nadie que lea sólo `name` lo tome por bueno.
    let mut out = match report.name {
        Some(name) => json!({"source": from, "name": name.text, "omits": name.omits, "status": status,
                             "alternative": report.preference == naming::Preference::General,
                             "preference": report.preference.name()}),
        None => json!({"source": from, "name": Value::Null, "status": status,
                       "why": format!("{}: {}.", naming::NO_NAME, report.why.unwrap_or_default()),
                       "partial": report.partial.map(|name| json!({"text": name.text, "omits": name.omits}))}),
    };
    if let Some(related) = related {
        out["relations"] = related;
    }
    if args.has("--explain") {
        let all = chemistry(naming::explain::explain(&service, graph, &Cancel::new()))?;
        out["explanation"] = all.iter().map(decisions).collect();
    }
    Ok(out)
}

/// Las decisiones de un nombre, para quien quiera comprobarlas contra la norma.
fn decisions(one: &naming::explain::Explanation) -> Value {
    let atoms = |all: &[chemuson_document::AtomId]| all.iter().map(ToString::to_string).collect::<Vec<_>>();
    let groups = one.groups.iter().map(|group| {
        json!({"function": group.function, "class": group.class, "order_in_class": group.within,
               "atom": group.center.to_string(), "principal": group.principal})
    });
    let sieves = one.parents.iter().map(|sieve| {
        json!({"rule": sieve.reference, "reason": sieve.reason, "considered": sieve.considered,
               "kept": sieve.kept, "discarded": sieve.discarded.iter().map(|one| atoms(one)).collect::<Vec<_>>()})
    });
    let rivals = one.rivals.iter().map(|rival| {
        json!({"name": rival.name, "parent": atoms(&rival.parent), "rule": rival.reference, "reason": rival.reason})
    });
    json!({
        "name": one.name,
        "method": {"kind": one.method.0, "rule": one.method.1},
        "groups": {"rule": "P-41", "found": groups.collect::<Vec<_>>()},
        "parent": {"atoms": atoms(&one.parent), "stages": sieves.collect::<Vec<_>>()},
        "discarded_names": rivals.collect::<Vec<_>>(),
        "note": one.note,
    })
}

fn clean2d(args: &Args) -> Answer {
    only(args, &["--in", "--record", "--out", "--aim"])?;
    let into = args
        .text("--out")
        .ok_or_else(|| failed(Code::Usage, "no_destination", "Dime dónde guardar con «--out»."))?;
    writes_a_document(into)?;
    let aim = match args.text("--aim").unwrap_or("clean") {
        "tidy" => redraw::Aim::Tidy,
        "clean" => redraw::Aim::Clean,
        other => return Err(failed(Code::Usage, "bad_aim", format!("«{other}» no es «clean» ni «tidy»."))),
    };
    let service = service()?;
    let (mut document, from) = source(args, &service)?;
    let graph = document.graph().clone();
    let length = document.settings().bond_length;
    let everyone = graph.atoms().map(|atom| atom.id);
    let molecules: Vec<_> = chemuson_chemistry::stereo::molecules_of(&graph, everyone)
        .into_iter()
        .filter(|molecule| molecule.len() > 1)
        .collect();
    let mut moved = 0;
    let mut quality = Vec::new();
    let mut projections = 0;
    let mut redrawn = 0;
    // Una molécula que no se pudo volver a dibujar **no se calla**: se
    // apunta con su motivo y cuenta para el estado final.
    let mut unable: Vec<Value> = Vec::new();
    document.amend(|document| {
        for (index, molecule) in molecules.iter().enumerate() {
            // Las proyecciones —Haworth, silla, Fischer— se dejan como están:
            // volver a dibujarlas les quitaría lo que dicen.
            if redraw::is_projection(&graph, molecule) {
                projections += 1;
                continue;
            }
            let mut cannot = |why: String| {
                unable.push(json!({"molecule": index + 1, "atoms": molecule.len(), "why": why}));
            };
            let layouts = redraw::layouts(&service, &graph, molecule, length, aim, &Cancel::new());
            let best = match layouts {
                Err(error) => {
                    cannot(error.to_string());
                    continue;
                }
                Ok(layouts) if layouts.is_empty() => {
                    cannot("el motor no devolvió ninguna disposición".to_owned());
                    continue;
                }
                Ok(layouts) => layouts.into_iter().next().expect("hay al menos una"),
            };
            quality.push(best.quality);
            redrawn += 1;
            for (id, (x, y)) in &best.positions {
                document.move_atom(*id, *x, *y);
                moved += 1;
            }
            for (id, wedge) in &best.wedges {
                document.edit_bond(*id, |bond| redraw::set_wedge(bond, *wedge));
            }
        }
    });
    let attempted = molecules.len() - projections;
    let status = match (redrawn, unable.len()) {
        (_, 0) => "done",
        (0, _) => "failed",
        _ => "partial",
    };
    let mut result = json!({"source": from, "status": status, "moved": moved,
                            "molecules": molecules.len(), "attempted": attempted,
                            "redrawn": redrawn, "projections_left_alone": projections,
                            "could_not": unable, "quality": quality});
    if status == "failed" {
        // Nada que guardar: escribir una copia idéntica haría pensar que se
        // volvió a dibujar algo.
        return Err(failed_with(
            Code::Chemistry,
            "nothing_was_redrawn",
            format!("No se pudo volver a dibujar ninguna de las {attempted} moléculas."),
            result,
        ));
    }
    result["written"] = put(args, Path::new(into), persistence::to_string(&document).as_bytes())?;
    if status == "partial" {
        let failures = result["could_not"].as_array().map_or(0, Vec::len);
        return Err(failed_with(
            Code::Chemistry,
            "some_were_not_redrawn",
            format!("Se volvieron a dibujar {redrawn} de {attempted} moléculas; {failures} no se pudieron."),
            result,
        ));
    }
    Ok(result)
}

fn export(args: &Args) -> Answer {
    only(args, &["--in", "--record", "--smiles", "--out", "--format"])?;
    let strict = args.has("--strict");
    let into = args
        .text("--out")
        .ok_or_else(|| failed(Code::Usage, "no_destination", "Dime dónde guardar con «--out»."))?;
    let path = PathBuf::from(into);
    let extension = path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_lowercase();
    let kind = args.text("--format").unwrap_or(&extension).to_lowercase();
    let service = service()?;
    let (document, from) = source(args, &service)?;
    let graph = document.graph().clone();
    let mut losses = Value::Null;
    let bytes: Vec<u8> = match kind.as_str() {
        "cmsn" => persistence::to_string(&document).into_bytes(),
        "svg" | "png" => {
            if strict {
                // Una imagen no lleva química: ni enlaces, ni cargas, ni
                // configuración. En modo estricto eso es una pérdida total.
                return Err(failed_with(
                    Code::Chemistry,
                    "picture_has_no_chemistry",
                    format!(
                        "«{kind}» es una imagen y no guarda la estructura: en modo estricto no se escribe."
                    ),
                    json!({"source": from, "format": kind, "written": Value::Null,
                           "losses": {"everything": true}}),
                ));
            }
            picture(&document, &kind)?
        }
        "mol" | "sdf" | "smi" | "smiles" | "inchi" | "inchikey" | "cml" => {
            let format = match kind.as_str() {
                "mol" | "sdf" => Format::Mol,
                "smi" | "smiles" => Format::Smiles,
                "inchi" => Format::Inchi,
                "inchikey" => Format::InchiKey,
                _ => Format::Cml,
            };
            let exported = chemistry(formats::export(&service, &graph, format))?;
            let lost = &exported.losses;
            losses = json!({"stereocenters": lost.centers, "double_bonds": lost.double_bonds,
                            "descriptors": lost.descriptors, "links": lost.links, "changed": lost.changed,
                            "unverified": lost.unverified,
                            "warning": lost.warning(format.name())});
            let mut text = exported.text;
            if !text.ends_with('\n') {
                text.push('\n');
            }
            text.into_bytes()
        }
        other => {
            return Err(failed(
                Code::Usage,
                "unknown_format",
                format!("No sé escribir «{other}». Prueba svg, png, mol, smi, inchi, cml o cmsn."),
            ))
        }
    };
    // En modo estricto, cualquier pérdida química impide escribir. Vale más
    // no tener el archivo que tenerlo creyendo que dice lo mismo.
    if strict {
        let lost = |name: &str| losses.get(name).and_then(Value::as_u64).unwrap_or(0) > 0;
        let flag = |name: &str| losses.get(name).and_then(Value::as_bool).unwrap_or(false);
        let trouble = lost("stereocenters")
            || lost("double_bonds")
            || lost("descriptors")
            || lost("links")
            || flag("changed")
            || flag("unverified");
        if trouble {
            return Err(failed_with(
                Code::Chemistry,
                "would_lose_chemistry",
                format!("Escribir en «{kind}» perdería información química, y se pidió modo estricto."),
                json!({"source": from, "format": kind, "written": Value::Null, "losses": losses}),
            ));
        }
    }
    let written = put(args, &path, &bytes)?;
    Ok(json!({"source": from, "format": kind, "written": written, "losses": losses}))
}

fn picture(document: &Document, kind: &str) -> Result<Vec<u8>, Failure> {
    let scene = chemuson_render::build(document);
    let area = scene
        .bounds()
        .ok_or_else(|| failed(Code::Invalid, "nothing_to_draw", "El documento está vacío."))?
        .grown(12.0);
    if kind == "svg" {
        return Ok(chemuson_render::svg::write(&scene, area, None).into_bytes());
    }
    let pixmap = chemuson_render::png::image(&scene, area, 2.0, Some(chemuson_render::Color::WHITE))
        .ok_or_else(|| failed(Code::Output, "picture_failed", "No se pudo componer la imagen."))?;
    chemuson_render::png::encode(&pixmap, 2.0).map_err(|error| {
        failed(Code::Output, "picture_failed", format!("No se pudo escribir el PNG: {error}"))
    })
}

fn elemental_analysis(args: &Args) -> Answer {
    only(args, &["--formula", "--found"])?;
    let formula = args
        .text("--formula")
        .ok_or_else(|| failed(Code::Usage, "no_formula", "Dime la fórmula con «--formula»."))?;
    let composition =
        elemental::parse(formula).map_err(|error| failed(Code::Invalid, "bad_formula", error))?;
    let percentages: Vec<Value> = composition
        .percentages()
        .into_iter()
        .map(|(element, percent)| json!({"element": element, "percent": percent}))
        .collect();
    let (monoisotopic, missing) = monoisotopic_of(&composition);
    let mut result = json!({
        "formula": composition.formula(),
        "weight": composition.weight(),
        // Sin masa monoisotópica cuando no se puede dar entera, y diciendo
        // por qué: ver `monoisotopic_of`.
        "monoisotopic": monoisotopic,
        "monoisotopic_missing": missing,
        "discrete_species": composition.is_discrete(),
        "percentages": percentages,
    });
    if let Some(found) = args.text("--found") {
        let mut measured = Vec::new();
        for part in found.split(',').filter(|part| !part.trim().is_empty()) {
            let (element, value) = part
                .split_once(':')
                .ok_or_else(|| failed(Code::Usage, "bad_found", "Lo medido se escribe «C:92.3,H:7.7»."))?;
            let percent: f64 = value
                .trim()
                .parse()
                .map_err(|_| failed(Code::Usage, "bad_found", format!("«{value}» no es un porcentaje.")))?;
            let element = element.trim().to_owned();
            let expected = composition.percent(&element);
            measured.push(json!({"element": element, "found": percent, "expected": expected,
                                 "difference": percent - expected}));
        }
        result["deviations"] = json!(measured);
    }
    Ok(result)
}
