//! Modelo molecular: átomos, enlaces, adyacencia y valencia.
//!
//! Los identificadores son enteros crecientes que un documento nunca reutiliza;
//! una referencia a un objeto borrado no puede señalar a otro distinto.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::elements::{self, Valences};

pub type AtomId = i64;
pub type BondId = i64;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum BondStyle {
    #[default]
    Plain,
    Bold,
    Wedge,
    Hashed,
    Wavy,
    Flex,
    Interaction,
    Coordination,
}

impl BondStyle {
    pub const ALL: [BondStyle; 8] = [
        Self::Plain,
        Self::Bold,
        Self::Wedge,
        Self::Hashed,
        Self::Wavy,
        Self::Flex,
        Self::Interaction,
        Self::Coordination,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::Plain => "plain",
            Self::Bold => "bold",
            Self::Wedge => "wedge",
            Self::Hashed => "hashed",
            Self::Wavy => "wavy",
            Self::Flex => "flex",
            Self::Interaction => "interaction",
            Self::Coordination => "coordination",
        }
    }

    pub fn parse(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|style| style.name() == name)
    }

    pub fn affects_valence(self) -> bool {
        !matches!(self, Self::Coordination | Self::Interaction)
    }

    /// Una interacción no une moléculas.
    pub fn is_structural(self) -> bool {
        self != Self::Interaction
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum BondStereo {
    #[default]
    None,
    Up,
    Down,
    Either,
}

impl BondStereo {
    pub fn parse(name: &str) -> Option<Self> {
        match name {
            "none" => Some(Self::None),
            "up" => Some(Self::Up),
            "down" => Some(Self::Down),
            "either" => Some(Self::Either),
            _ => None,
        }
    }
}

fn enabled() -> bool {
    true
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Atom {
    pub id: AtomId,
    pub element: String,
    pub x: f64,
    pub y: f64,
    #[serde(default)]
    pub charge: i32,
    #[serde(default)]
    pub isotope: Option<i32>,
    #[serde(default)]
    pub radical_electrons: i32,
    #[serde(default)]
    pub oxidation_state: Option<i32>,
    #[serde(default)]
    pub stereo_cip: Option<String>,
    #[serde(default)]
    pub stereo_axial: Option<String>,
    #[serde(default)]
    pub stereo_helical: Option<String>,
    #[serde(default)]
    pub stereo_si_re: Option<String>,
    #[serde(default)]
    pub explicit_h: Option<i32>,
    #[serde(default)]
    pub group_h_cap: Option<i32>,
    #[serde(default)]
    pub mapping: Option<i32>,
    #[serde(default)]
    pub is_query: bool,
    #[serde(default)]
    pub is_explicit: bool,
    #[serde(default)]
    pub no_implicit: bool,
    #[serde(default)]
    pub label_scale: Option<f64>,
    #[serde(default)]
    pub r_group_substituents: Vec<String>,
    #[serde(default)]
    pub is_coordination_center: bool,
    #[serde(default)]
    pub sphere_radius: Option<f64>,
    #[serde(default)]
    pub sphere_color: Option<String>,
    #[serde(default = "enabled")]
    pub sphere_filled: bool,
    #[serde(default)]
    pub sphere_transparent: bool,
    #[serde(default)]
    pub opacity: Option<f64>,
    /// Campos que esta versión no conoce y que se conservan al guardar.
    #[serde(flatten)]
    pub extra: Map<String, Value>,
}

impl Atom {
    pub fn new(element: impl Into<String>, x: f64, y: f64) -> Self {
        let mut atom = Atom {
            id: 0,
            element: element.into(),
            x,
            y,
            charge: 0,
            isotope: None,
            radical_electrons: 0,
            oxidation_state: None,
            stereo_cip: None,
            stereo_axial: None,
            stereo_helical: None,
            stereo_si_re: None,
            explicit_h: None,
            group_h_cap: None,
            mapping: None,
            is_query: false,
            is_explicit: false,
            no_implicit: false,
            label_scale: None,
            r_group_substituents: Vec::new(),
            is_coordination_center: false,
            sphere_radius: None,
            sphere_color: None,
            sphere_filled: true,
            sphere_transparent: false,
            opacity: None,
            extra: Map::new(),
        };
        atom.normalize();
        atom
    }

    /// Aplica las mismas equivalencias que `MolGraph.add_atom`.
    pub fn normalize(&mut self) {
        if let Some((element, hydrogens)) = elements::hydrogen_group(&self.element) {
            self.element = element.to_owned();
            self.group_h_cap.get_or_insert(hydrogens);
            self.no_implicit = true;
        }
        self.group_h_cap = self.group_h_cap.map(|cap| cap.max(0));
        if self.is_coordination_center {
            self.sphere_radius.get_or_insert(16.0);
            self.sphere_color.get_or_insert_with(|| "#D9DDE3".to_owned());
        }
        for text in
            [&mut self.stereo_cip, &mut self.stereo_axial, &mut self.stereo_helical, &mut self.stereo_si_re]
        {
            if text.as_deref() == Some("") {
                *text = None;
            }
        }
        self.opacity = self.opacity.map(|value| value.clamp(0.0, 1.0));
    }

    /// Carbono implícito sin ninguna información propia.
    pub fn is_plain_carbon(&self) -> bool {
        self.element == "C"
            && !self.is_explicit
            && self.charge == 0
            && self.isotope.is_none()
            && self.radical_electrons == 0
            && self.oxidation_state.is_none()
            && self.explicit_h.is_none()
            && self.group_h_cap.is_none()
            && self.mapping.is_none()
            && !self.is_query
            && !self.no_implicit
            && self.label_scale.is_none()
            && self.opacity.is_none()
            && !self.is_coordination_center
            && self.sphere_radius.is_none()
            && self.sphere_color.is_none()
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Bond {
    pub id: BondId,
    pub a1_id: AtomId,
    pub a2_id: AtomId,
    #[serde(default = "single")]
    pub order: i32,
    #[serde(default)]
    pub style: BondStyle,
    #[serde(default)]
    pub stereo: BondStereo,
    #[serde(default)]
    pub stereo_ez: Option<String>,
    #[serde(default)]
    pub stereo_axial: Option<String>,
    #[serde(default)]
    pub stereo_endo_exo: Option<String>,
    #[serde(default)]
    pub stereo_helical: Option<String>,
    #[serde(default)]
    pub is_aromatic: bool,
    #[serde(default)]
    pub display_order: Option<i32>,
    #[serde(default)]
    pub is_query: bool,
    #[serde(default)]
    pub ring_id: Option<i64>,
    #[serde(default)]
    pub length_px: Option<f64>,
    #[serde(default)]
    pub stroke_px: Option<f64>,
    #[serde(default)]
    pub color: Option<String>,
    #[serde(default)]
    pub donor_atom_id: Option<AtomId>,
    #[serde(default)]
    pub flex_curve_1: Option<f64>,
    #[serde(default)]
    pub flex_curve_2: Option<f64>,
    #[serde(default)]
    pub pi_offset_sign: Option<i32>,
    #[serde(default)]
    pub opacity: Option<f64>,
    /// Doble enlace trazado por el usuario: su geometría declara E/Z.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub ez_from_drawing: bool,
    /// De dónde sale la geometría de un doble enlace que nadie ha declarado: [`AUTOMATIC`] si la
    /// puso el programa al colocar una estructura que llegó sin coordenadas. Sin nada, no consta.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ez_origin: Option<String>,
    /// La proyección de cuya cadena es este enlace, si alguien lo ha dicho: [`crate::fischer::FISCHER`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub projection: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interaction_kind: Option<String>,
    #[serde(flatten)]
    pub extra: Map<String, Value>,
}

/// Valor de [`Bond::ez_origin`]: las coordenadas las puso el programa y no dicen nada.
pub const AUTOMATIC: &str = "automatic";

fn single() -> i32 {
    1
}

impl Bond {
    pub fn new(a1: AtomId, a2: AtomId) -> Self {
        Bond {
            id: 0,
            a1_id: a1,
            a2_id: a2,
            order: 1,
            style: BondStyle::Plain,
            stereo: BondStereo::None,
            stereo_ez: None,
            stereo_axial: None,
            stereo_endo_exo: None,
            stereo_helical: None,
            is_aromatic: false,
            display_order: None,
            is_query: false,
            ring_id: None,
            length_px: None,
            stroke_px: None,
            color: None,
            donor_atom_id: None,
            flex_curve_1: None,
            flex_curve_2: None,
            pi_offset_sign: None,
            opacity: None,
            ez_from_drawing: false,
            ez_origin: None,
            projection: None,
            interaction_kind: None,
            extra: Map::new(),
        }
    }

    pub fn with_order(mut self, order: i32) -> Self {
        self.order = order;
        self
    }

    /// Deja sólo los campos que tienen sentido con el estilo actual.
    pub fn normalize(&mut self) {
        if self.style != BondStyle::Coordination || !self.donor_atom_id.is_some_and(|id| self.touches(id)) {
            self.donor_atom_id = None;
        }
        if self.style != BondStyle::Flex {
            self.flex_curve_1 = None;
            self.flex_curve_2 = None;
        }
        if !matches!(self.style, BondStyle::Interaction | BondStyle::Coordination) {
            self.interaction_kind = None;
        }
        self.pi_offset_sign = self.pi_offset_sign.filter(|sign| matches!(sign, 1 | -1));
        self.opacity = self.opacity.map(|value| value.clamp(0.0, 1.0));
        if self.order != 2
            || self.is_aromatic
            || self.style != BondStyle::Plain
            || self.stereo != BondStereo::None
        {
            self.ez_from_drawing = false;
        }
        if self.order != 1
            || self.is_aromatic
            || self.style != BondStyle::Plain
            || self.stereo != BondStereo::None
        {
            self.projection = None;
        }
        // Lo declarado manda sobre de dónde vinieran las coordenadas.
        if self.order != 2
            || self.ez_from_drawing
            || self.stereo != BondStereo::None
            || self.stereo_ez.as_deref().is_some_and(|label| !label.is_empty())
        {
            self.ez_origin = None;
        }
        for text in
            [&mut self.stereo_ez, &mut self.stereo_axial, &mut self.stereo_endo_exo, &mut self.stereo_helical]
        {
            if text.as_deref() == Some("") {
                *text = None;
            }
        }
    }

    pub fn touches(&self, atom: AtomId) -> bool {
        self.a1_id == atom || self.a2_id == atom
    }

    pub fn other(&self, atom: AtomId) -> AtomId {
        if self.a1_id == atom {
            self.a2_id
        } else {
            self.a1_id
        }
    }

    /// Orden con el que se dibuja.
    pub fn shown_order(&self) -> i32 {
        self.display_order.unwrap_or(self.order)
    }

    fn valence_contribution(&self) -> f64 {
        if !self.style.affects_valence() {
            0.0
        } else if self.is_aromatic {
            1.5
        } else if self.order <= 0 {
            1.0
        } else {
            f64::from(self.order)
        }
    }

    /// Lo que suma contando las líneas dibujadas, sin repartir la aromaticidad.
    fn kekule_contribution(&self) -> f64 {
        if self.style.affects_valence() {
            f64::from(self.order.max(1))
        } else {
            0.0
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ValenceProblem {
    Exceeded,
    Underfilled,
    Mismatch,
    /// El átomo está dibujado de una forma que no dice cuál es su estado: un
    /// halógeno suelto podría ser el haluro, el radical o el hidrácido. No es
    /// un error, es una pregunta.
    Ambiguous,
    /// El átomo sigue marcado como aromático, pero su sistema ya no se puede
    /// repartir en enlaces simples y dobles. Pasa después de editar un
    /// aromático: queda un trozo de anillo que no cierra ningún ciclo de
    /// electrones.
    Unkekulizable,
}

impl ValenceProblem {
    /// Un aviso grave señala una estructura imposible; uno que no lo es
    /// señala una estructura incompleta de la que el dibujo no dice bastante.
    pub fn is_severe(self) -> bool {
        self != Self::Ambiguous
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ValenceIssue {
    pub atom: AtomId,
    pub element: String,
    pub problem: ValenceProblem,
    pub allowed: Vec<i32>,
    pub observed: f64,
    pub bond_sum: f64,
    pub assigned_h: i32,
    pub implicit_h: i32,
}

impl ValenceIssue {
    pub fn message(&self) -> String {
        if self.problem == ValenceProblem::Unkekulizable {
            return format!(
                "{} marcado como aromático en un sistema que ya no cierra: no hay \
                 manera de repartir sus enlaces en simples y dobles.",
                self.element
            );
        }
        if self.problem == ValenceProblem::Ambiguous {
            return format!(
                "{} suelto, sin estado declarado: podría ser H{}, {}⁻ o {}•.",
                self.element, self.element, self.element, self.element
            );
        }
        let allowed: Vec<String> = self.allowed.iter().map(i32::to_string).collect();
        format!(
            "{} con valencia {:.4}: enlaces {:.4}, H asignados {}, H implícitos {}. Permitidas: {}.",
            self.element,
            Trimmed(self.observed),
            Trimmed(self.bond_sum),
            self.assigned_h,
            self.implicit_h,
            allowed.join(", ")
        )
    }

    pub fn hint(&self) -> &'static str {
        match self.problem {
            ValenceProblem::Exceeded => {
                "Reduce el orden de un enlace, quita un hidrógeno asignado o ajusta la carga formal."
            }
            ValenceProblem::Underfilled => {
                "Revisa los hidrógenos o la protonación para alcanzar una valencia permitida."
            }
            ValenceProblem::Mismatch => "Revisa la aromaticidad, los órdenes de enlace y la carga formal.",
            ValenceProblem::Unkekulizable => {
                "Cierra el anillo otra vez, o quita la marca aromática y dibuja los dobles enlaces."
            }
            ValenceProblem::Ambiguous => {
                "Añade un hidrógeno, una carga o un electrón desapareado para decir cuál de los tres es."
            }
        }
    }
}

struct Trimmed(f64);

impl std::fmt::Display for Trimmed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", (self.0 * 100.0).round() / 100.0)
    }
}

#[derive(Clone, Debug, Default)]
pub struct MolGraph {
    atoms: BTreeMap<AtomId, Atom>,
    bonds: BTreeMap<BondId, Bond>,
    /// Enlaces de cada átomo, por identificador creciente.
    incident: HashMap<AtomId, Vec<BondId>>,
    pub(crate) next_atom_id: AtomId,
    pub(crate) next_bond_id: BondId,
}

impl MolGraph {
    pub fn new() -> Self {
        MolGraph { next_atom_id: 1, next_bond_id: 1, ..Self::default() }
    }

    pub fn atoms(&self) -> impl ExactSizeIterator<Item = &Atom> + DoubleEndedIterator + Clone {
        self.atoms.values()
    }

    pub fn bonds(&self) -> impl ExactSizeIterator<Item = &Bond> + DoubleEndedIterator + Clone {
        self.bonds.values()
    }

    pub fn atom(&self, id: AtomId) -> Option<&Atom> {
        self.atoms.get(&id)
    }

    pub fn bond(&self, id: BondId) -> Option<&Bond> {
        self.bonds.get(&id)
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Inserta o sustituye un átomo. Con `id == 0` asigna uno nuevo.
    pub fn put_atom(&mut self, mut atom: Atom) -> AtomId {
        if atom.id <= 0 {
            atom.id = self.next_atom_id.max(1);
        }
        self.next_atom_id = self.next_atom_id.max(atom.id + 1);
        let id = atom.id;
        self.atoms.insert(id, atom);
        id
    }

    /// Inserta o sustituye un enlace; `None` si le falta un extremo.
    pub fn put_bond(&mut self, mut bond: Bond) -> Option<BondId> {
        if bond.a1_id == bond.a2_id
            || !self.atoms.contains_key(&bond.a1_id)
            || !self.atoms.contains_key(&bond.a2_id)
        {
            return None;
        }
        if bond.id <= 0 {
            bond.id = self.next_bond_id.max(1);
        }
        self.next_bond_id = self.next_bond_id.max(bond.id + 1);
        let id = bond.id;
        self.take_bond(id);
        for atom in [bond.a1_id, bond.a2_id] {
            let list = self.incident.entry(atom).or_default();
            if let Err(position) = list.binary_search(&id) {
                list.insert(position, id);
            }
        }
        self.bonds.insert(id, bond);
        Some(id)
    }

    /// Quita un enlace.
    pub fn take_bond(&mut self, id: BondId) -> Option<Bond> {
        let bond = self.bonds.remove(&id)?;
        for atom in [bond.a1_id, bond.a2_id] {
            if let Some(list) = self.incident.get_mut(&atom) {
                list.retain(|other| *other != id);
            }
        }
        Some(bond)
    }

    /// Quita un átomo que ya no tiene enlaces.
    pub fn take_atom(&mut self, id: AtomId) -> Option<Atom> {
        debug_assert!(self.incident(id).is_empty());
        self.incident.remove(&id);
        self.atoms.remove(&id)
    }

    /// Identificadores de los enlaces de un átomo.
    pub fn incident(&self, atom: AtomId) -> &[BondId] {
        self.incident.get(&atom).map_or(&[], Vec::as_slice)
    }

    pub fn bonds_of(&self, atom: AtomId) -> impl Iterator<Item = &Bond> + Clone {
        self.incident(atom).iter().filter_map(|id| self.bonds.get(id))
    }

    pub fn neighbors(&self, atom: AtomId) -> impl Iterator<Item = (&Bond, &Atom)> + Clone {
        self.bonds_of(atom).filter_map(move |bond| Some((bond, self.atoms.get(&bond.other(atom))?)))
    }

    pub fn bond_between(&self, a: AtomId, b: AtomId) -> Option<&Bond> {
        self.bonds_of(a).find(|bond| bond.other(a) == b)
    }

    /// Grado estructural (sin interacciones).
    pub fn degree(&self, atom: AtomId) -> usize {
        self.bonds_of(atom).filter(|bond| bond.style.is_structural()).count()
    }

    pub fn is_orphan_carbon(&self, atom: AtomId) -> bool {
        self.degree(atom) == 0 && self.atom(atom).is_some_and(Atom::is_plain_carbon)
    }

    /// Molécula a la que pertenece un átomo; las interacciones no unen.
    pub fn component(&self, seed: AtomId) -> BTreeSet<AtomId> {
        let mut found = BTreeSet::new();
        if !self.atoms.contains_key(&seed) {
            return found;
        }
        let mut stack = vec![seed];
        found.insert(seed);
        while let Some(atom) = stack.pop() {
            for bond in self.bonds_of(atom).filter(|bond| bond.style.is_structural()) {
                let other = bond.other(atom);
                if found.insert(other) {
                    stack.push(other);
                }
            }
        }
        found
    }

    pub fn components(&self) -> Vec<BTreeSet<AtomId>> {
        let mut seen: HashSet<AtomId> = HashSet::new();
        let mut result = Vec::new();
        for id in self.atoms.keys() {
            if !seen.contains(id) {
                let component = self.component(*id);
                seen.extend(&component);
                result.push(component);
            }
        }
        result
    }

    /// Estos átomos con los enlaces que hay entre ellos, y los mismos identificadores.
    pub fn only(&self, atoms: &BTreeSet<AtomId>) -> MolGraph {
        let mut one = MolGraph::new();
        self.atoms().filter(|a| atoms.contains(&a.id)).for_each(|a| _ = one.put_atom(a.clone()));
        let inside = |b: &&Bond| atoms.contains(&b.a1_id) && atoms.contains(&b.a2_id);
        self.bonds().filter(inside).for_each(|b| _ = one.put_bond(b.clone()));
        one
    }

    /// Enlaces estructurales que forman parte de algún anillo.
    ///
    /// Lo contesta el motor de percepción, que lo resuelve de una pasada:
    /// un enlace está en un ciclo si y sólo si no es un puente.
    pub fn ring_bonds(&self) -> HashSet<BondId> {
        let photo = crate::perception::topology(self);
        chemuson_cpe::topology::ring_bonds(&photo)
            .iter()
            .enumerate()
            .filter(|(_, in_ring)| **in_ring)
            .map(|(bond, _)| photo.bond_id(bond))
            .collect()
    }

    pub fn total_charge(&self) -> i32 {
        self.atoms().map(|atom| atom.charge).sum()
    }

    pub fn allowed_valences(&self, atom: &Atom) -> Valences {
        if atom.is_coordination_center {
            Valences::Unlimited
        } else {
            elements::valences(&atom.element, atom.charge)
        }
    }

    pub fn bond_order_sum(&self, atom: AtomId) -> f64 {
        if self.is_charged_aromatic_carbon(atom) {
            // Un carbono con carga dentro de un aromático no reparte medio
            // enlace por cada lado: el catión no tiene electrones que poner
            // —tropilio— y el anión los tiene ya apareados
            // —ciclopentadienuro—. En los dos casos sus enlaces del anillo
            // valen uno cada uno, y así le queda sitio para su hidrógeno.
            return self
                .bonds_of(atom)
                .filter(|bond| bond.style.affects_valence())
                .map(|bond| if bond.is_aromatic { 1.0 } else { bond.valence_contribution() })
                .sum();
        }
        let shared: f64 = self.bonds_of(atom).map(Bond::valence_contribution).sum();
        if shared.fract().abs() < 1e-6 {
            return shared;
        }
        // Una suma rota quiere decir un número impar de enlaces aromáticos, y
        // eso no es un sistema aromático cerrado: suele ser un anillo de
        // Kekulé en el que algún enlace perdió la marca, como una cuña en un
        // dibujo en perspectiva. Ahí valen más las líneas dibujadas que 1,5
        // por enlace: si no, el átomo se queda sin hidrógenos implícitos y la
        // fórmula sale mal.
        self.bonds_of(atom).map(Bond::kekule_contribution).sum()
    }

    /// Hidrógenos que faltan para la valencia preferida, si el hueco es entero.
    fn missing_to_preferred(allowed: &[i32], occupied: f64) -> i32 {
        let Some(preferred) = allowed.iter().copied().find(|v| *v >= 0) else {
            return 0;
        };
        let missing = f64::from(preferred) - occupied;
        let rounded = missing.round();
        if missing <= 1e-6 || (rounded - missing).abs() > 1e-4 {
            0
        } else {
            rounded as i32
        }
    }

    /// Hidrógenos fijados por la etiqueta o por el usuario.
    pub fn assigned_hydrogens(&self, id: AtomId) -> i32 {
        let Some(atom) = self.atom(id) else { return 0 };
        let Some(cap) = atom.group_h_cap else {
            return atom.explicit_h.unwrap_or(0).max(0);
        };
        match self.allowed_valences(atom) {
            Valences::Allowed(allowed) => {
                cap.min(Self::missing_to_preferred(allowed, self.bond_order_sum(id)))
            }
            _ => cap,
        }
    }

    /// Hidrógenos asignados más los dibujados como átomos.
    pub fn explicit_hydrogens(&self, id: AtomId) -> i32 {
        let drawn = self
            .neighbors(id)
            .filter(|(bond, other)| bond.style.affects_valence() && other.element == "H")
            .count();
        self.assigned_hydrogens(id) + drawn as i32
    }

    /// Carbono con carga rodeado de enlaces aromáticos.
    fn is_charged_aromatic_carbon(&self, id: AtomId) -> bool {
        let Some(atom) = self.atom(id) else { return false };
        atom.element == "C"
            && (atom.charge == 1 || atom.charge == -1)
            && self.bonds_of(id).filter(|bond| bond.style.affects_valence()).all(|bond| bond.is_aromatic)
            && self.bonds_of(id).any(|bond| bond.is_aromatic)
    }

    fn aromatic_neighbors(&self, id: AtomId) -> impl Iterator<Item = AtomId> + '_ {
        self.bonds_of(id)
            .filter(|bond| bond.is_aromatic && bond.style.affects_valence())
            .map(move |bond| bond.other(id))
    }

    /// Nitrógeno de tipo pirrol: su H no se deduce de la valencia 1,5 + 1,5.
    fn is_pyrrolic(&self, atom: &Atom) -> bool {
        if atom.element != "N" || atom.charge != 0 || atom.no_implicit || self.explicit_hydrogens(atom.id) > 0
        {
            return false;
        }
        let around: Vec<AtomId> = self.aromatic_neighbors(atom.id).collect();
        let degree = self.bonds_of(atom.id).filter(|bond| bond.style.affects_valence()).count();
        around.len() == 2
            && degree == 2
            && self.aromatic_distance(around[0], around[1], atom.id, 4) == Some(3)
    }

    fn aromatic_distance(&self, from: AtomId, to: AtomId, blocked: AtomId, limit: usize) -> Option<usize> {
        let mut visited = HashSet::from([blocked, from]);
        let mut queue = VecDeque::from([(from, 0)]);
        while let Some((atom, distance)) = queue.pop_front() {
            if atom == to {
                return Some(distance);
            }
            if distance < limit {
                for next in self.aromatic_neighbors(atom) {
                    if visited.insert(next) {
                        queue.push_back((next, distance + 1));
                    }
                }
            }
        }
        None
    }

    pub fn implicit_hydrogens(&self, id: AtomId) -> i32 {
        let Some(atom) = self.atom(id) else { return 0 };
        let Valences::Allowed(allowed) = self.allowed_valences(atom) else {
            return 0;
        };
        if self.is_pyrrolic(atom) {
            return 1;
        }
        self.implicit_for(atom, allowed)
    }

    fn implicit_for(&self, atom: &Atom, allowed: &[i32]) -> i32 {
        if atom.group_h_cap.is_some() || atom.no_implicit || !elements::completes_with_hydrogen(&atom.element)
        {
            return 0;
        }
        // Tres enlaces aromáticos no dejan sitio para un hidrógeno: es un
        // átomo interior de un sistema fusionado —un carbono de unión del
        // naftaleno, un nitrógeno puente de la indolizina— y la tercera línea
        // sale de la propia aromaticidad. Sin esto, un dibujo que no declara
        // los órdenes de Kekulé le pondría un hidrógeno de más.
        if self.aromatic_neighbors(atom.id).count() >= 3 {
            return 0;
        }
        // Un electrón desapareado ocupa el lugar de un hidrógeno: CH₃•, no CH₄•.
        let occupied = self.bond_order_sum(atom.id)
            + f64::from(self.assigned_hydrogens(atom.id))
            + f64::from(atom.radical_electrons.max(0));
        Self::missing_to_preferred(allowed, occupied)
    }

    /// Hidrógenos totales no dibujados como átomos.
    pub fn total_hydrogens(&self, id: AtomId) -> i32 {
        self.assigned_hydrogens(id) + self.implicit_hydrogens(id)
    }

    pub fn valence_issues(&self) -> Vec<ValenceIssue> {
        let mut issues: Vec<ValenceIssue> =
            self.atoms().filter_map(|atom| self.valence_issue(atom)).collect();
        // Y los aromáticos que quedaron sin repartir, que es lo que deja sin
        // análisis a la molécula entera.
        for id in crate::kekule::unpaired(self) {
            if issues.iter().any(|issue| issue.atom == id) {
                continue;
            }
            let Some(atom) = self.atom(id) else { continue };
            issues.push(ValenceIssue {
                atom: id,
                element: atom.element.clone(),
                problem: ValenceProblem::Unkekulizable,
                allowed: Vec::new(),
                observed: self.bond_order_sum(id),
                bond_sum: self.bond_order_sum(id),
                assigned_h: self.assigned_hydrogens(id),
                implicit_h: self.implicit_hydrogens(id),
            });
        }
        issues
    }

    pub fn valence_issue(&self, atom: &Atom) -> Option<ValenceIssue> {
        let Valences::Allowed(allowed) = self.allowed_valences(atom) else {
            return None;
        };
        let bond_sum = self.bond_order_sum(atom.id);
        let assigned_h = self.assigned_hydrogens(atom.id);
        let implicit_h = self.implicit_for(atom, allowed);
        let observed = bond_sum + f64::from(assigned_h + implicit_h);
        let filled = observed + f64::from(atom.radical_electrons.max(0));
        let fits = |sum: f64| allowed.iter().any(|v| (sum - f64::from(*v)).abs() <= 1e-6);
        if fits(filled) {
            return None;
        }
        // Contar 1,5 por enlace aromático no sirve para el O del furano, un N
        // sustituido o un carbono de fusión: se cuentan las líneas dibujadas.
        let aromatic = self.aromatic_neighbors(atom.id).count();
        if aromatic > 0 {
            let lines: i32 =
                self.bonds_of(atom.id).filter(|b| b.is_aromatic).map(|b| b.shown_order().clamp(1, 2)).sum();
            let rest = filled - 1.5 * aromatic as f64;
            if fits(rest + f64::from(lines)) || (aromatic == 3 && fits(rest + 4.0)) {
                return None;
            }
        }
        // Un halógeno dibujado solo, sin carga, sin radical y sin hidrógeno no
        // es una estructura imposible: es una estructura que no dice cuál de
        // los tres estados posibles representa. Decisión del propietario: no
        // se completa con hidrógeno ni se convierte en nada; se pregunta.
        if elements::is_halogen(&atom.element)
            && atom.charge == 0
            && atom.radical_electrons <= 0
            && assigned_h == 0
            && implicit_h == 0
            // Una valencia cero declarada o un recuento de hidrógenos escrito
            // en el archivo ya dicen cuál es el estado: no hay nada que
            // preguntar.
            && !atom.no_implicit
            && atom.explicit_h.is_none()
            && self.bonds_of(atom.id).all(|bond| !bond.style.affects_valence())
        {
            return Some(ValenceIssue {
                atom: atom.id,
                element: atom.element.clone(),
                problem: ValenceProblem::Ambiguous,
                allowed: allowed.to_vec(),
                observed,
                bond_sum,
                assigned_h,
                implicit_h,
            });
        }
        // Si el archivo declara la valencia del átomo —el campo `vvv` del
        // bloque MOL, o un recuento de hidrógenos— no se le reclaman los
        // hidrógenos que su autor no quiso. Pasarse sigue siendo un error.
        if atom.no_implicit && observed < f64::from(allowed[0]) {
            return None;
        }
        let problem = if observed > f64::from(allowed[0]) {
            ValenceProblem::Exceeded
        } else if observed < f64::from(allowed[0]) {
            ValenceProblem::Underfilled
        } else {
            ValenceProblem::Mismatch
        };
        Some(ValenceIssue {
            atom: atom.id,
            element: atom.element.clone(),
            problem,
            allowed: allowed.to_vec(),
            observed,
            bond_sum,
            assigned_h,
            implicit_h,
        })
    }

    pub(crate) fn atom_mut(&mut self, id: AtomId) -> Option<&mut Atom> {
        self.atoms.get_mut(&id)
    }

    pub(crate) fn bond_mut(&mut self, id: BondId) -> Option<&mut Bond> {
        self.bonds.get_mut(&id)
    }
}
