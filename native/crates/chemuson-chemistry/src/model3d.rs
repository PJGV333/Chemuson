//! Geometría tridimensional de una molécula: se genera y se relaja con RDKit,
//! se mide, se ajusta y se escribe para otros programas.

use std::collections::{BTreeSet, HashMap, VecDeque};
use std::fmt::Write;
use std::time::Duration;

use chemuson_document::{AtomId, MolGraph};
use serde_json::{json, Value};

use crate::abbreviations;
use crate::client::{Cancel, Fault, Service};
use crate::prepare::payload;

pub type Vector = [f64; 3];

const LIMIT: Duration = Duration::from_secs(90);

#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    /// Átomo del dibujo; los hidrógenos añadidos no tienen.
    pub source: Option<AtomId>,
    pub element: String,
    pub at: Vector,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bond {
    pub a: usize,
    pub b: usize,
    pub order: i32,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Model {
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    /// En kcal/mol; no sirve para comparar moléculas distintas.
    pub energy: Option<f64>,
    pub method: String,
    /// Aviso de RDKit si la geometría no se pudo optimizar.
    pub note: String,
    pub charge: i32,
    pub electrons: i32,
    /// Centros con cuatro vecinos y el lado hacia el que giran.
    hands: Vec<([usize; 4], bool)>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Field {
    #[default]
    Mmff94,
    Mmff94s,
    Uff,
}

impl Field {
    pub fn name(self) -> &'static str {
        match self {
            Field::Mmff94 => "MMFF94",
            Field::Mmff94s => "MMFF94S",
            Field::Uff => "UFF",
        }
    }
}

fn sub(a: Vector, b: Vector) -> Vector {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: Vector, b: Vector) -> Vector {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn times(a: Vector, k: f64) -> Vector {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn size(a: Vector) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: Vector) -> Option<Vector> {
    let n = size(a);
    (n > 1e-9).then(|| times(a, 1.0 / n))
}

/// Gira `p` alrededor de un eje que pasa por `origin`.
fn turned(p: Vector, origin: Vector, axis: Vector, angle: f64) -> Vector {
    let v = sub(p, origin);
    let (sin, cos) = angle.sin_cos();
    let along = times(axis, dot(axis, v) * (1.0 - cos));
    add(origin, add(add(times(v, cos), times(cross(axis, v), sin)), along))
}

fn point(value: &Value) -> Option<Vector> {
    Some([value[0].as_f64()?, value[1].as_f64()?, value[2].as_f64()?])
}

/// Une la respuesta del servicio con el grafo del que salió.
fn assemble(graph: &MolGraph, answer: &Value) -> Option<Model> {
    let metadata = &answer["metadata"];
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut model = Model {
        energy: metadata["energy"].as_f64(),
        method: metadata["method"].as_str().unwrap_or_default().to_uppercase(),
        note: answer["message"].as_str().unwrap_or_default().to_owned(),
        charge: graph.total_charge(),
        ..Model::default()
    };
    for atom in graph.atoms() {
        let key = atom.id.to_string();
        let at = point(&answer["positions"][&key])?;
        index.insert(key, model.atoms.len());
        model.electrons += atom.radical_electrons;
        model.atoms.push(Atom { source: Some(atom.id), element: atom.element.clone(), at });
    }
    for atom in metadata["generated_atoms"].as_array()? {
        index.insert(atom["id"].as_str()?.to_owned(), model.atoms.len());
        model.atoms.push(Atom { source: None, element: "H".into(), at: point(&atom["coords"])? });
    }
    for bond in crate::prepare::unique_bonds(graph) {
        let end = |id: AtomId| index.get(&id.to_string()).copied();
        model.bonds.push(Bond { a: end(bond.a1_id)?, b: end(bond.a2_id)?, order: bond.order });
    }
    for bond in metadata["generated_bonds"].as_array()? {
        let end = |value: &Value| match value {
            Value::String(name) => index.get(name).copied(),
            other => index.get(&other.to_string()).copied(),
        };
        model.bonds.push(Bond { a: end(&bond["a1_id"])?, b: end(&bond["a2_id"])?, order: 1 });
    }
    model.hands = model.find_hands();
    Some(model)
}

fn incomplete() -> Fault {
    Fault::Refused("incomplete_geometry".into(), String::new())
}

/// Por qué no hay geometría, en palabras.
pub fn explain(fault: &Fault) -> String {
    match fault.code() {
        "embed_failed" => "No se encontró una geometría que cumpla el dibujo.".into(),
        "unsupported_stereochemistry" => "La estereoquímica dibujada no se puede construir.".into(),
        "missing_mmff_parameters" => "MMFF94 no tiene parámetros para esta molécula; prueba con UFF.".into(),
        "invalid_graph" => "La estructura tiene valencias imposibles.".into(),
        "graph_changed" => "El dibujo ha cambiado; vuelve a generar el modelo.".into(),
        "configuration_changed" => {
            "El cálculo cambiaría la configuración de un centro; no se ha aplicado.".into()
        }
        "timeout" => "El cálculo tardó demasiado.".into(),
        _ => format!("No se pudo calcular: {fault}"),
    }
}

/// Una geometría para una sola molécula, con todos sus hidrógenos.
pub fn generate(service: &Service, graph: &MolGraph, field: Field, cancel: &Cancel) -> Result<Model, Fault> {
    let graph = abbreviations::expand(graph);
    let mut request = payload(&graph, "graph_conformer3d");
    request["forcefield"] = json!(field.name());
    request["max_iters"] = json!(1000);
    let answer = service.request_with(&request, LIMIT, cancel, |_| {})?;
    assemble(&graph, &answer).ok_or_else(incomplete)
}

impl Model {
    fn volume(&self, [a, b, c, d]: [usize; 4]) -> f64 {
        let at = |i: usize| self.atoms[i].at;
        dot(sub(at(a), at(d)), cross(sub(at(b), at(d)), sub(at(c), at(d))))
    }

    /// Un centro con dos hidrógenos o más no puede ser estereogénico.
    fn find_hands(&self) -> Vec<([usize; 4], bool)> {
        let mut near = vec![Vec::new(); self.atoms.len()];
        for bond in &self.bonds {
            near[bond.a].push(bond.b);
            near[bond.b].push(bond.a);
        }
        near.into_iter()
            .filter(|list| list.iter().filter(|i| self.atoms[**i].element == "H").count() < 2)
            .filter_map(|list| <[usize; 4]>::try_from(list).ok())
            .map(|four| (four, self.volume(four)))
            // Un centro plano, como el platino, no gira hacia ningún lado.
            .filter(|(_, volume)| volume.abs() > 0.5)
            .map(|(four, volume)| (four, volume > 0.0))
            .collect()
    }

    /// Si ningún centro se ha dado la vuelta.
    fn keeps_configuration(&self) -> bool {
        self.hands.iter().all(|(four, side)| (self.volume(*four) > 0.0) == *side)
    }

    /// Átomos del lado de `b` si se corta el enlace `a`–`b`; `None` en un anillo.
    fn side(&self, a: usize, b: usize) -> Option<BTreeSet<usize>> {
        let mut found = BTreeSet::from([b]);
        let mut queue = VecDeque::from([b]);
        while let Some(at) = queue.pop_front() {
            for bond in &self.bonds {
                let next = match (bond.a == at, bond.b == at) {
                    (true, _) => bond.b,
                    (_, true) => bond.a,
                    _ => continue,
                };
                if (at == b && next == a) || !found.insert(next) {
                    continue;
                }
                if next == a {
                    return None;
                }
                queue.push_back(next);
            }
        }
        Some(found)
    }

    fn bonded(&self, a: usize, b: usize) -> bool {
        self.bonds.iter().any(|bond| (bond.a, bond.b) == (a, b) || (bond.a, bond.b) == (b, a))
    }

    /// Distancia en Å (dos átomos), ángulo o diedro en grados (tres o cuatro).
    pub fn measure(&self, picked: &[usize]) -> Option<f64> {
        let at = |i: usize| self.atoms.get(picked[i]).map(|atom| atom.at);
        match picked.len() {
            2 => Some(size(sub(at(0)?, at(1)?))),
            3 => {
                let (u, v) = (unit(sub(at(0)?, at(1)?))?, unit(sub(at(2)?, at(1)?))?);
                Some(dot(u, v).clamp(-1.0, 1.0).acos().to_degrees())
            }
            4 => {
                let (b1, b2, b3) = (sub(at(1)?, at(0)?), sub(at(2)?, at(1)?), sub(at(3)?, at(2)?));
                let (n1, n2) = (cross(b1, b2), cross(b2, b3));
                let y = dot(cross(n1, n2), unit(b2)?);
                Some(y.atan2(dot(n1, n2)).to_degrees())
            }
            _ => None,
        }
    }

    /// Lleva una medida a `target` moviendo el lado del último átomo.
    pub fn adjust(&mut self, picked: &[usize], target: f64) -> Result<(), &'static str> {
        const RING: &str = "No se puede ajustar dentro de un anillo.";
        const APART: &str = "Los átomos tienen que estar enlazados en orden.";
        let now = self.measure(picked).ok_or(APART)?;
        if picked.windows(2).any(|pair| !self.bonded(pair[0], pair[1])) {
            return Err(APART);
        }
        let at = |i: usize| self.atoms[picked[i]].at;
        let last = picked.len() - 1;
        let from = if picked.len() == 4 { 1 } else { last - 1 };
        let moving = self.side(picked[from], picked[from + 1]).ok_or(RING)?;
        let change: Box<dyn Fn(Vector) -> Vector> = match picked.len() {
            2 => {
                let step = times(unit(sub(at(1), at(0))).ok_or(APART)?, target - now);
                Box::new(move |p| add(p, step))
            }
            3 => {
                let (u, v) = (sub(at(0), at(1)), sub(at(2), at(1)));
                let axis = unit(cross(u, v))
                    .or_else(|| unit(cross(u, [1.0, 0.0, 0.0])))
                    .or_else(|| unit(cross(u, [0.0, 1.0, 0.0])))
                    .ok_or(APART)?;
                let origin = at(1);
                Box::new(move |p| turned(p, origin, axis, (target - now).to_radians()))
            }
            _ => {
                let (origin, axis) = (at(1), unit(sub(at(2), at(1))).ok_or(APART)?);
                Box::new(move |p| turned(p, origin, axis, (target - now).to_radians()))
            }
        };
        let mut next = self.clone();
        for index in moving {
            next.atoms[index].at = change(next.atoms[index].at);
        }
        if !next.keeps_configuration() {
            return Err("Ese valor daría la vuelta a un centro estereogénico.");
        }
        self.atoms = next.atoms;
        self.energy = None;
        self.method = "ajustada a mano".into();
        Ok(())
    }

    /// Relaja la geometría actual con un campo de fuerzas; `frame` recibe los
    /// pasos intermedios. `source` es el dibujo del que salió el modelo.
    pub fn relax(
        &self,
        service: &Service,
        source: &MolGraph,
        field: Field,
        cancel: &Cancel,
        mut frame: impl FnMut(Model),
    ) -> Result<Model, Fault> {
        // Los identificadores de un grafo empiezan en uno.
        let id = |index: usize| index as AtomId + 1;
        let source = abbreviations::expand(source);
        let mut graph = MolGraph::new();
        for (index, atom) in self.atoms.iter().enumerate() {
            let mut copy = match atom.source {
                Some(drawn) => match source.atom(drawn) {
                    Some(drawn) => drawn.clone(),
                    None => return Err(Fault::Refused("graph_changed".into(), String::new())),
                },
                None => chemuson_document::Atom::new(atom.element.clone(), 0.0, 0.0),
            };
            (copy.id, copy.x, copy.y) = (id(index), atom.at[0], -atom.at[1]);
            graph.put_atom(copy);
        }
        // Los enlaces llevan su orden y su donador, no las cuñas del papel: la
        // geometría de partida ya tiene la configuración.
        for bond in &self.bonds {
            let mut copy = chemuson_document::Bond::new(id(bond.a), id(bond.b));
            copy.order = bond.order;
            if let (Some(a), Some(b)) = (self.atoms[bond.a].source, self.atoms[bond.b].source) {
                if let Some(drawn) = source.bond_between(a, b) {
                    copy.is_aromatic = drawn.is_aromatic;
                    copy.donor_atom_id =
                        drawn.donor_atom_id.map(|donor| id(if donor == a { bond.a } else { bond.b }));
                }
            }
            graph.put_bond(copy);
        }
        let mut request = payload(&graph, "graph_optimize3d");
        for atom in request["atoms"].as_array_mut().into_iter().flatten() {
            // Los descriptores del dibujo se comprobaron al generar.
            for key in ["stereo_cip", "stereo_axial", "stereo_helical", "stereo_si_re"] {
                atom[key] = Value::Null;
            }
        }
        let coordinates: serde_json::Map<String, Value> =
            self.atoms.iter().enumerate().map(|(i, atom)| (id(i).to_string(), json!(atom.at))).collect();
        request["coordinates"] = Value::Object(coordinates);
        request["forcefield"] = json!(field.name());
        request["max_iters"] = json!(1000);
        request["steps_per_update"] = json!(5);
        let placed = |positions: &Value, energy: &Value| -> Option<Model> {
            let mut model = self.clone();
            for (index, atom) in model.atoms.iter_mut().enumerate() {
                atom.at = point(&positions[id(index).to_string()])?;
            }
            model.energy = energy.as_f64();
            model.method = field.name().into();
            model.note.clear();
            Some(model)
        };
        let answer = service.request_with(&request, LIMIT, cancel, |event| {
            if let Some(model) = placed(&event["positions"], &event["energy"]) {
                frame(model);
            }
        })?;
        let model = placed(&answer["positions"], &answer["metadata"]["energy"]).ok_or_else(incomplete)?;
        if !model.keeps_configuration() {
            return Err(Fault::Refused("configuration_changed".into(), String::new()));
        }
        Ok(model)
    }

    fn lines(&self) -> String {
        self.atoms.iter().fold(String::new(), |mut text, atom| {
            let [x, y, z] = atom.at;
            let _ = writeln!(text, "{:<3} {x: >14.8} {y: >14.8} {z: >14.8}", atom.element);
            text
        })
    }

    pub fn xyz(&self, title: &str) -> String {
        let title: String = title.chars().map(|c| if c.is_control() { ' ' } else { c }).collect();
        format!("{}\n{title}\n{}", self.atoms.len(), self.lines())
    }

    /// Molfile con las tres coordenadas.
    pub fn molfile(&self, title: &str) -> Option<String> {
        if self.atoms.len() > 999 || self.bonds.len() > 999 {
            return None;
        }
        let title: String = title.chars().filter(|c| !c.is_control()).take(80).collect();
        let mut text = format!("{title}\n  ChemUSON          3D\n\n");
        let _ =
            writeln!(text, "{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000", self.atoms.len(), self.bonds.len());
        for atom in &self.atoms {
            let [x, y, z] = atom.at;
            let _ = writeln!(
                text,
                "{x:>10.4}{y:>10.4}{z:>10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0",
                atom.element
            );
        }
        for bond in &self.bonds {
            let _ = writeln!(text, "{:>3}{:>3}{:>3}  0", bond.a + 1, bond.b + 1, bond.order.clamp(1, 3));
        }
        text.push_str("M  END\n");
        Some(text)
    }

    /// Multiplicidad de espín más sencilla con los radicales dibujados.
    pub fn multiplicity(&self) -> i32 {
        self.electrons + 1
    }

    /// Entrada para un programa de cálculo cuántico: `gaussian`, `orca` o
    /// `nwchem`, con las opciones que haya elegido quien calcula.
    pub fn quantum_input(&self, program: &str, how: &Calculation) -> String {
        let lines = self.lines();
        let charge = how.charge.unwrap_or(self.charge);
        let spin = how.multiplicity.unwrap_or_else(|| self.multiplicity());
        let (memory, procs) = (how.memory_mb.max(64), how.processors.max(1));
        let (method, basis) = (how.method.trim(), how.basis.trim());
        match program {
            "gaussian" => {
                let mut route = format!("# {method}/{basis}");
                if let Some(task) = how.task.gaussian() {
                    route += &format!(" {task}");
                }
                if let Some(solvent) = how.solvent() {
                    route += &format!(" scrf=(pcm,solvent={solvent})");
                }
                format!(
                    "%mem={memory}MB\n%nprocshared={procs}\n{route}\n\nChemUSON\n\n\
                     {charge} {spin}\n{lines}\n\n"
                )
            }
            "orca" => {
                let mut keywords = format!("! {method} {basis}");
                if let Some(task) = how.task.orca() {
                    keywords += &format!(" {task}");
                }
                if let Some(solvent) = how.solvent() {
                    keywords += &format!(" CPCM({solvent})");
                }
                let maxcore = (memory / procs).max(64);
                format!(
                    "{keywords}\n%pal nprocs {procs} end\n%maxcore {maxcore}\n\n\
                     * xyz {charge} {spin}\n{lines}*\n"
                )
            }
            _ => {
                // NWChem quiere los nombres en minúscula y la base de su
                // biblioteca; el disolvente va aparte, en COSMO.
                let cosmo = match how.solvent() {
                    Some(solvent) => format!("cosmo\n  solvent {}\nend\n", solvent.to_lowercase()),
                    None => String::new(),
                };
                format!(
                    "start chemuson\nmemory {memory} mb\ncharge {charge}\n\
                     geometry units angstroms noautosym\n{lines}end\n\
                     basis\n  * library {basis}\nend\n{cosmo}dft\n  xc {}\n  mult {spin}\nend\n{}",
                    method.to_lowercase(),
                    how.task.nwchem(),
                )
            }
        }
    }
}

/// Lo que se elige antes de mandar una molécula a calcular. Lo mismo vale
/// para los tres programas; cada uno lo escribe a su manera.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Calculation {
    pub method: String,
    pub basis: String,
    pub task: Task,
    pub memory_mb: u32,
    pub processors: u32,
    /// La carga y la multiplicidad del dibujo, si no se dice otra cosa.
    pub charge: Option<i32>,
    pub multiplicity: Option<i32>,
    /// Disolvente del modelo continuo; vacío, en el vacío.
    pub solvent: String,
}

impl Default for Calculation {
    fn default() -> Self {
        Calculation {
            method: "B3LYP".into(),
            basis: "6-31G(d)".into(),
            task: Task::Optimize,
            memory_mb: 2000,
            processors: 1,
            charge: None,
            multiplicity: None,
            solvent: String::new(),
        }
    }
}

impl Calculation {
    fn solvent(&self) -> Option<&str> {
        Some(self.solvent.trim()).filter(|s| !s.is_empty())
    }
}

/// Qué se le pide al programa de cálculo.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Task {
    /// Energía en la geometría dada.
    Energy,
    #[default]
    Optimize,
    Frequencies,
    /// Optimizar y después las frecuencias, que es lo que hace falta para
    /// decir si lo optimizado es un mínimo.
    OptimizeAndFrequencies,
}

impl Task {
    fn gaussian(self) -> Option<&'static str> {
        match self {
            Task::Energy => None,
            Task::Optimize => Some("opt"),
            Task::Frequencies => Some("freq"),
            Task::OptimizeAndFrequencies => Some("opt freq"),
        }
    }

    fn orca(self) -> Option<&'static str> {
        match self {
            Task::Energy => Some("SP"),
            Task::Optimize => Some("Opt"),
            Task::Frequencies => Some("Freq"),
            Task::OptimizeAndFrequencies => Some("Opt Freq"),
        }
    }

    fn nwchem(self) -> &'static str {
        match self {
            Task::Energy => "task dft energy\n",
            Task::Optimize => "task dft optimize\n",
            Task::Frequencies => "task dft freq\n",
            Task::OptimizeAndFrequencies => "task dft optimize\ntask dft freq\n",
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Task::Energy => "Energía",
            Task::Optimize => "Optimizar",
            Task::Frequencies => "Frecuencias",
            Task::OptimizeAndFrequencies => "Optimizar y frecuencias",
        }
    }
}
