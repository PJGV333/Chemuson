//! Azúcares y esteroides que se reconocen por comparación con una plantilla.

use std::collections::{BTreeMap, HashMap};

use chemuson_document::AtomId;

use super::render::{render, Sub};
use super::view::{pair, Named, Set, View};

/// Átomos y enlaces leídos de un MOL.
pub struct Template {
    pub atoms: Vec<String>,
    pub bonds: BTreeMap<(usize, usize), i32>,
    /// Número de cada átomo en la nomenclatura; 0 si no tiene.
    pub locants: Vec<usize>,
}

impl Template {
    pub fn read(text: &str) -> Self {
        let mut lines = text.lines().skip_while(|line| !line.contains("V2000"));
        let counts = lines.next().unwrap_or_default();
        let number = |text: &str| text.trim().parse::<usize>().unwrap_or(0);
        let (atoms, bonds) = (number(&counts[0..3]), number(&counts[3..6]));
        let mut template = Self { atoms: Vec::new(), bonds: BTreeMap::new(), locants: Vec::new() };
        for line in lines.by_ref().take(atoms) {
            let parts: Vec<&str> = line.split_whitespace().collect();
            template.atoms.push(parts[3].to_owned());
            template.locants.push(if parts.len() >= 17 { number(parts[parts.len() - 1]) } else { 0 });
        }
        for line in lines.take(bonds) {
            let parts: Vec<usize> = line.split_whitespace().map(number).collect();
            let (a, b) = (parts[0] - 1, parts[1] - 1);
            template.bonds.insert((a.min(b), a.max(b)), parts[2] as i32);
        }
        template
    }

    pub fn degree(&self, atom: usize) -> usize {
        self.bonds.keys().filter(|(a, b)| *a == atom || *b == atom).count()
    }
}

struct Spec {
    name: &'static str,
    text: &'static str,
}

const SPECS: [Spec; 6] = [
    Spec {
        name: "alpha-d-glucopyranose",
        text: include_str!("../../assets/naming/alpha_d_glucopyranose.mol"),
    },
    Spec { name: "beta-d-glucopyranose", text: include_str!("../../assets/naming/beta_d_glucopyranose.mol") },
    Spec {
        name: "beta-d-fructofuranose",
        text: include_str!("../../assets/naming/beta_d_fructofuranose.mol"),
    },
    Spec { name: "d-ribose", text: include_str!("../../assets/naming/d_ribose.mol") },
    Spec { name: "androstane", text: include_str!("../../assets/naming/androstane_core.mol") },
    Spec { name: "cholestane", text: include_str!("../../assets/naming/cholestane_core.mol") },
];

/// Azúcares cuya configuración se comprueba con su InChIKey.
const SUGARS: [(&str, &str); 4] = [
    ("WQZGKKKJIJFFOK-DVKNGEFBSA-N", "alpha-D-glucopyranose"),
    ("WQZGKKKJIJFFOK-VFUOTHLCSA-N", "beta-D-glucopyranose"),
    ("RFSUNEUAIZKAJO-ARQDHWQXSA-N", "beta-D-fructofuranose"),
    ("HMFHBZSHGGEWLO-SOOFDHNKSA-N", "D-ribofuranose"),
];

pub fn sugar(inchikey: &str) -> Option<&'static str> {
    SUGARS.iter().find(|(key, _)| *key == inchikey).map(|(_, name)| *name)
}

/// Nombres retenidos por la IUPAC, reconocidos por identidad estructural.
///
/// Son los que no se construyen: la IUPAC los conserva y ningún motor los
/// deduce de las reglas de sustitución. Van por clave InChI —la identidad de
/// la molécula— y no por posiciones ni por orden de dibujo, así que un
/// coroneno dibujado de cualquier manera es el mismo coroneno.
///
/// Sólo se consultan cuando el motor no ha sabido dar nombre: donde hay un
/// nombre sistemático correcto, se prefiere el sistemático.
///
/// Cada clave está comprobada en `nombres_retenidos.rs`, que la vuelve a
/// calcular desde la estructura: una clave copiada a mano que no corresponda
/// hace fallar la prueba.
const RETAINED: [(&str, &str); 23] = [
    // Hidrocarburos aromáticos policíclicos.
    ("MWPLVEDNUUSJAV-UHFFFAOYSA-N", "anthracene"),
    ("YNPNZTXNASCQKK-UHFFFAOYSA-N", "phenanthrene"),
    ("BBEAQIROQSPTKN-UHFFFAOYSA-N", "pyrene"),
    ("DXBHBZVCASKNBY-UHFFFAOYSA-N", "chrysene"),
    ("VPUGDVKSAQVFFS-UHFFFAOYSA-N", "coronene"),
    ("NIHNNTQXNPWCJQ-UHFFFAOYSA-N", "9H-fluorene"),
    ("ZUOUZKKEUPVFJK-UHFFFAOYSA-N", "1,1'-biphenyl"),
    // Heterociclos aromáticos.
    ("SMWDFEZZVXVKRB-UHFFFAOYSA-N", "quinoline"),
    ("AWJUIBRHMBBTKR-UHFFFAOYSA-N", "isoquinoline"),
    ("SIKJAQJRHWYJAI-UHFFFAOYSA-N", "1H-indole"),
    ("UJOBWOGCFQCDNV-UHFFFAOYSA-N", "9H-carbazole"),
    ("KDCGOANMDULRCW-UHFFFAOYSA-N", "9H-purine"),
    ("PBMFSQRYOILNGV-UHFFFAOYSA-N", "pyridazine"),
    ("KYQCOXFCLRTKLS-UHFFFAOYSA-N", "pyrazine"),
    // Heterociclos saturados.
    ("WYURNTSHIVDZCO-UHFFFAOYSA-N", "oxolane"),
    ("DHXVGJBLRPWPCS-UHFFFAOYSA-N", "oxane"),
    ("RWRDLPDLKQPQOW-UHFFFAOYSA-N", "pyrrolidine"),
    ("NQRYJNQNLNOLGT-UHFFFAOYSA-N", "piperidine"),
    ("RYHBNJHYFVUHQT-UHFFFAOYSA-N", "1,4-dioxane"),
    ("YNAVUWVOSKDBBP-UHFFFAOYSA-N", "morpholine"),
    ("RAOIDOHSFRTOEL-UHFFFAOYSA-N", "thiolane"),
    ("YPWFISCTZQNZAU-UHFFFAOYSA-N", "thiane"),
    // Y el que el propietario nombró el primero.
    ("XSQUKJJJFZCRTK-UHFFFAOYSA-N", "urea"),
];

pub fn retained(inchikey: &str) -> Option<&'static str> {
    RETAINED.iter().find(|(key, _)| *key == inchikey).map(|(_, name)| *name)
}

type Mapping = Vec<AtomId>;

/// Todas las formas de encajar la plantilla en `among`.
fn matches(view: &View, template: &Template, among: &Set, exact: bool) -> Vec<Mapping> {
    let n = template.atoms.len();
    if among.len() < n {
        return Vec::new();
    }
    let degrees: HashMap<AtomId, usize> = among.iter().map(|a| (*a, view.inside(*a, among).len())).collect();
    let options: Vec<Vec<AtomId>> = (0..n)
        .map(|t| {
            let wanted = template.degree(t);
            let fits = |atom: &AtomId| {
                let degree = degrees[atom];
                view.is(*atom, &template.atoms[t]) && if exact { degree == wanted } else { degree >= wanted }
            };
            among.iter().copied().filter(fits).collect()
        })
        .collect();
    if options.iter().any(Vec::is_empty) {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|t| (std::cmp::Reverse(template.degree(*t)), template.atoms[*t].clone(), *t));
    let mut search =
        Search { view, template, options, order, chosen: vec![None; n], found: Vec::new(), steps: 0 };
    search.extend(0);
    search.found
}

struct Search<'a> {
    view: &'a View<'a>,
    template: &'a Template,
    options: Vec<Vec<AtomId>>,
    order: Vec<usize>,
    chosen: Vec<Option<AtomId>>,
    found: Vec<Mapping>,
    steps: usize,
}

impl Search<'_> {
    fn extend(&mut self, at: usize) {
        self.steps += 1;
        if self.steps > 2_000_000 {
            return;
        }
        let Some(&t) = self.order.get(at) else {
            return self.found.push(self.chosen.iter().flatten().copied().collect());
        };
        for atom in self.options[t].clone() {
            if self.fits(t, atom) {
                self.chosen[t] = Some(atom);
                self.extend(at + 1);
                self.chosen[t] = None;
            }
        }
    }

    fn fits(&self, t: usize, atom: AtomId) -> bool {
        self.chosen.iter().enumerate().all(|(other, chosen)| {
            let Some(chosen) = *chosen else { return true };
            let wanted = self.template.bonds.get(&(t.min(other), t.max(other)));
            let (a, b) = pair(atom, chosen);
            a != b
                && match (wanted, self.view.has_bond(a, b)) {
                    (None, bonded) => !bonded,
                    (Some(_), false) => false,
                    (Some(order), true) => *order == self.view.order(a, b),
                }
        })
    }
}

pub fn detect(view: &View) -> Option<(&'static str, Mapping)> {
    let templates: Vec<(&Spec, Template)> =
        SPECS.iter().map(|spec| (spec, Template::read(spec.text))).collect();
    let components: Vec<Set> = view.graph.components();
    for (spec, template) in &templates {
        for component in components.iter().filter(|c| c.len() == template.atoms.len()) {
            if let Some(best) = matches(view, template, component, true).into_iter().min() {
                return Some((spec.name, best));
            }
        }
    }
    let mut by_size: Vec<&(&Spec, Template)> = templates.iter().collect();
    by_size.sort_by_key(|(_, template)| std::cmp::Reverse(template.atoms.len()));
    let everyone: Set = view.atoms().collect();
    let externals = |mapping: &Mapping| -> usize {
        mapping.iter().map(|a| view.heavy(*a).iter().filter(|n| !mapping.contains(n)).count()).sum()
    };
    by_size.into_iter().find_map(|(spec, template)| {
        let found = matches(view, template, &everyone, false);
        found.into_iter().min_by_key(|m| (externals(m), m.clone())).map(|best| (spec.name, best))
    })
}

pub fn name(view: &View, base: &str, mapping: &Mapping) -> Named<String> {
    let mut found = Vec::new();
    for (index, &atom) in mapping.iter().enumerate() {
        for next in view.heavy(atom).into_iter().filter(|n| !mapping.contains(n)) {
            let ends = view.heavy(next).iter().all(|n| *n == atom || mapping.contains(n));
            let hydrogens = view.hydrogens(next);
            let name = match (view.element(next), view.order(atom, next)) {
                ("O", 2) if ends => "oxo",
                ("O", 1) if ends && hydrogens >= 1 => "hydroxy",
                ("N", 1) if ends && hydrogens >= 1 => "amino",
                _ => return Ok(view.vaguely(format!("{base} (substituted)"))),
            };
            found.push(Sub::new(name, index + 1));
        }
    }
    render(view, &found, (base, mapping.len()), true, &[])
}
