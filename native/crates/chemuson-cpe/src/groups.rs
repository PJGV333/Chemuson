//! Grupos funcionales.
//!
//! Un catálogo escrito, no un motor de patrones: cada grupo tiene aquí su
//! definición en código y su nombre, y lo que no está en el catálogo no se
//! reconoce. Es deliberado. Un motor de SMARTS daría respuestas para todo,
//! incluidas las que nadie ha comprobado; esto sólo contesta de lo que se ha
//! escrito y probado.
//!
//! Las definiciones son locales —el átomo y lo que tiene alrededor— y se
//! apoyan en la percepción de anillos para distinguir una lactona de un
//! éster o un epóxido de un éter.
//!
//! # Hidrógenos
//!
//! Un hidrógeno dibujado y uno implícito son el mismo hidrógeno. Las reglas miran
//! vecinos **pesados** e hidrógenos **totales**; los isotópicos cuentan igual, porque
//! CH₃CO₂D también es un ácido.
//!
//! # Funciones compuestas
//!
//! Un carbonilo se clasifica por **todo** lo que lleva al lado, no por el primer
//! heteroátomo que se encuentre. Con dos heteroátomos ya no es un éster ni una amida:
//! es un derivado del ácido carbónico —carbonato, carbamato, urea— y tiene su propio
//! nombre. Una imida y un anhídrido se dicen en cada uno de sus carbonilos. Lo que
//! no encaja en ninguna definición —un acilsilano, el CO₂— no se nombra.
//!
//! Aquí se **detecta**. Qué grupo manda en un nombre lo decide
//! [`crate::priorities`], que es otra pregunta.

use crate::cycles::Perception;
use crate::graph::Molecule;

/// Los grupos que este catálogo reconoce.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    Alcohol1,
    Alcohol2,
    Alcohol3,
    Phenol,
    Ether,
    Epoxide,
    Hemiacetal,
    Acetal,
    Aldehyde,
    Ketone,
    CarboxylicAcid,
    Carboxylate,
    Ester,
    Lactone,
    Anhydride,
    AcylHalide,
    Amide,
    Lactam,
    Amine1,
    Amine2,
    Amine3,
    Ammonium,
    Aniline,
    Imine,
    Nitrile,
    Nitro,
    Azo,
    Thiol,
    Thioether,
    Disulfide,
    Sulfoxide,
    Sulfone,
    SulfonicAcid,
    Alkene,
    Alkyne,
    Haloalkane,
    Haloarene,
    Thioester,
    ThioAcid,
    Thioamide,
    Imide,
    CarbonicAcid,
    CarbonateIon,
    Carbonate,
    Haloformate,
    CarbamicAcid,
    CarbamateIon,
    Carbamate,
    Urea,
    Thiocarbonate,
    Thiocarbamate,
    Thiourea,
}

impl Kind {
    /// Nombre en castellano, que es la lengua de la aplicación.
    pub fn name(self) -> &'static str {
        match self {
            Kind::Alcohol1 => "alcohol primario",
            Kind::Alcohol2 => "alcohol secundario",
            Kind::Alcohol3 => "alcohol terciario",
            Kind::Phenol => "fenol",
            Kind::Ether => "éter",
            Kind::Epoxide => "epóxido",
            Kind::Hemiacetal => "hemiacetal",
            Kind::Acetal => "acetal",
            Kind::Aldehyde => "aldehído",
            Kind::Ketone => "cetona",
            Kind::CarboxylicAcid => "ácido carboxílico",
            Kind::Carboxylate => "carboxilato",
            Kind::Ester => "éster",
            Kind::Lactone => "lactona",
            Kind::Anhydride => "anhídrido",
            Kind::AcylHalide => "haluro de acilo",
            Kind::Amide => "amida",
            Kind::Lactam => "lactama",
            Kind::Amine1 => "amina primaria",
            Kind::Amine2 => "amina secundaria",
            Kind::Amine3 => "amina terciaria",
            Kind::Ammonium => "amonio",
            Kind::Aniline => "amina aromática",
            Kind::Imine => "imina",
            Kind::Nitrile => "nitrilo",
            Kind::Nitro => "nitro",
            Kind::Azo => "azo",
            Kind::Thiol => "tiol",
            Kind::Thioether => "tioéter",
            Kind::Disulfide => "disulfuro",
            Kind::Sulfoxide => "sulfóxido",
            Kind::Sulfone => "sulfona",
            Kind::SulfonicAcid => "ácido sulfónico",
            Kind::Alkene => "alqueno",
            Kind::Alkyne => "alquino",
            Kind::Haloalkane => "halogenuro de alquilo",
            Kind::Haloarene => "halogenuro de arilo",
            Kind::Thioester => "tioéster",
            Kind::ThioAcid => "ácido tiocarboxílico",
            Kind::Thioamide => "tioamida",
            Kind::Imide => "imida",
            Kind::CarbonicAcid => "ácido carbónico",
            Kind::CarbonateIon => "carbonato (anión)",
            Kind::Carbonate => "éster carbónico",
            Kind::Haloformate => "haloformiato",
            Kind::CarbamicAcid => "ácido carbámico",
            Kind::CarbamateIon => "carbamato (anión)",
            Kind::Carbamate => "carbamato",
            Kind::Urea => "urea",
            Kind::Thiocarbonate => "tiocarbonato",
            Kind::Thiocarbamate => "tiocarbamato",
            Kind::Thiourea => "tiourea",
        }
    }

    /// Clave estable, para la CLI y para los ficheros.
    pub fn key(self) -> &'static str {
        match self {
            Kind::Alcohol1 => "alcohol-primary",
            Kind::Alcohol2 => "alcohol-secondary",
            Kind::Alcohol3 => "alcohol-tertiary",
            Kind::Phenol => "phenol",
            Kind::Ether => "ether",
            Kind::Epoxide => "epoxide",
            Kind::Hemiacetal => "hemiacetal",
            Kind::Acetal => "acetal",
            Kind::Aldehyde => "aldehyde",
            Kind::Ketone => "ketone",
            Kind::CarboxylicAcid => "carboxylic-acid",
            Kind::Carboxylate => "carboxylate",
            Kind::Ester => "ester",
            Kind::Lactone => "lactone",
            Kind::Anhydride => "anhydride",
            Kind::AcylHalide => "acyl-halide",
            Kind::Amide => "amide",
            Kind::Lactam => "lactam",
            Kind::Amine1 => "amine-primary",
            Kind::Amine2 => "amine-secondary",
            Kind::Amine3 => "amine-tertiary",
            Kind::Ammonium => "ammonium",
            Kind::Aniline => "aromatic-amine",
            Kind::Imine => "imine",
            Kind::Nitrile => "nitrile",
            Kind::Nitro => "nitro",
            Kind::Azo => "azo",
            Kind::Thiol => "thiol",
            Kind::Thioether => "thioether",
            Kind::Disulfide => "disulfide",
            Kind::Sulfoxide => "sulfoxide",
            Kind::Sulfone => "sulfone",
            Kind::SulfonicAcid => "sulfonic-acid",
            Kind::Alkene => "alkene",
            Kind::Alkyne => "alkyne",
            Kind::Haloalkane => "haloalkane",
            Kind::Haloarene => "haloarene",
            Kind::Thioester => "thioester",
            Kind::ThioAcid => "thiocarboxylic-acid",
            Kind::Thioamide => "thioamide",
            Kind::Imide => "imide",
            Kind::CarbonicAcid => "carbonic-acid",
            Kind::CarbonateIon => "carbonate-ion",
            Kind::Carbonate => "carbonate-ester",
            Kind::Haloformate => "haloformate",
            Kind::CarbamicAcid => "carbamic-acid",
            Kind::CarbamateIon => "carbamate-ion",
            Kind::Carbamate => "carbamate",
            Kind::Urea => "urea",
            Kind::Thiocarbonate => "thiocarbonate",
            Kind::Thiocarbamate => "thiocarbamate",
            Kind::Thiourea => "thiourea",
        }
    }
}

/// Un grupo encontrado: qué es y qué átomos lo forman.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Group {
    pub kind: Kind,
    /// El átomo que lo define: el carbono del carbonilo, el oxígeno del
    /// alcohol, el nitrógeno de la amina.
    pub center: usize,
    /// Todos los átomos del grupo, incluido el centro, en orden.
    pub atoms: Vec<usize>,
}

/// Lo que hace falta saber de los átomos de alrededor.
struct Around<'a> {
    m: &'a Molecule,
    rings: &'a Perception,
    /// Aromaticidad de cada anillo, decidida una vez.
    aromatic: Vec<crate::chemistry::Aromatic>,
}

const HALOGENS: [u8; 5] = [9, 17, 35, 53, 85];

impl Around<'_> {
    fn z(&self, atom: usize) -> u8 {
        self.m.atoms()[atom].z
    }

    /// Hidrógenos del átomo, dibujados o no.
    fn hydrogens(&self, atom: usize) -> i32 {
        let drawn = self.m.neighbors(atom).iter().filter(|n| self.z(n.atom) == 1).count();
        self.m.atoms()[atom].hydrogens.max(0) + drawn as i32
    }

    /// Vecinos **pesados** con el orden del enlace que lleva a ellos.
    fn links(&self, atom: usize) -> Vec<(usize, i32)> {
        self.m
            .neighbors(atom)
            .iter()
            .filter(|n| self.z(n.atom) != 1)
            .map(|n| (n.atom, self.m.order(n.bond)))
            .collect()
    }

    /// Cuántos átomos pesados tiene alrededor.
    fn heavy(&self, atom: usize) -> usize {
        self.links(atom).len()
    }

    /// El calcógeno terminal de un C=O o un C=S. No lo es el de un cumuleno
    /// —CO₂, un isocianato, una cetena—, que es otra función.
    fn chalcogen(&self, carbon: usize) -> Option<usize> {
        if self.z(carbon) != 6 {
            return None;
        }
        let links = self.links(carbon);
        let mut doubles = links.iter().filter(|(_, order)| *order == 2);
        let (only, _) = doubles.next()?;
        let terminal = matches!(self.z(*only), 8 | 16) && self.heavy(*only) == 1;
        (terminal && doubles.next().is_none()).then_some(*only)
    }

    /// Si este carbono es el de un C=O o un C=S, que ya dicen ellos lo que son
    /// los heteroátomos que llevan al lado.
    fn is_acyl(&self, atom: usize) -> bool {
        self.chalcogen(atom).is_some()
    }

    /// Aromático según lo que se percibe. La marca del documento sólo decide
    /// cuando la percepción no puede.
    fn aromatic(&self, atom: usize) -> bool {
        use crate::chemistry::Aromatic;
        self.rings.rings_of_atom(atom).iter().any(|ring| match self.aromatic[*ring] {
            Aromatic::Yes => true,
            Aromatic::Unknown => self.m.atoms()[atom].aromatic,
            Aromatic::No => false,
        })
    }

    /// Si dos átomos comparten anillo, que es lo que separa una lactona de
    /// un éster.
    fn same_ring(&self, a: usize, b: usize) -> bool {
        self.rings.rings_of_atom(a).iter().any(|ring| self.rings.rings[*ring].atoms.contains(&b))
    }

    fn ring_size_of(&self, atom: usize) -> Option<usize> {
        self.rings.smallest_ring_of_atom(atom)
    }

    /// Carbonos unidos a este átomo.
    fn carbons(&self, atom: usize) -> usize {
        self.links(atom).into_iter().filter(|(other, _)| self.z(*other) == 6).count()
    }

    /// Oxígenos unidos por enlace sencillo.
    fn single_oxygens(&self, atom: usize) -> Vec<usize> {
        self.links(atom)
            .into_iter()
            .filter(|(o, order)| *order == 1 && self.z(*o) == 8)
            .map(|(o, _)| o)
            .collect()
    }
}

/// Los grupos funcionales de la molécula, por el orden de sus centros.
pub fn find(m: &Molecule) -> Vec<Group> {
    let rings = m.rings();
    let aromatic = crate::chemistry::aromaticity(m, rings).into_iter().map(|(answer, _)| answer).collect();
    let around = Around { m, rings, aromatic };
    let mut found: Vec<Group> = Vec::new();
    let mut add = |kind: Kind, center: usize, atoms: Vec<usize>| {
        found.push(Group { kind, center, atoms });
    };
    for atom in 0..m.atom_count() {
        match around.z(atom) {
            6 => carbon(&around, atom, &mut add),
            7 => nitrogen(&around, atom, &mut add),
            8 => oxygen(&around, atom, &mut add),
            16 => sulfur(&around, atom, &mut add),
            z if HALOGENS.contains(&z) => {
                // Un halógeno sobre un carbonilo es el haluro de acilo que
                // ya ha dicho el carbono, no un halogenuro de alquilo. Y uno que
                // no cuelga de un carbono —el de un cloruro de sulfonilo— tampoco.
                if let [(carbon, 1)] = around.links(atom)[..] {
                    if around.z(carbon) == 6 && !around.is_acyl(carbon) {
                        let kind = if around.aromatic(carbon) { Kind::Haloarene } else { Kind::Haloalkane };
                        add(kind, atom, vec![atom, carbon]);
                    }
                }
            }
            _ => {}
        }
    }
    found.sort_by_key(|group| (group.center, group.kind));
    found
}

fn carbon(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    // Insaturaciones carbono–carbono, sin contar los aromáticos, que ya se
    // dicen aromáticos.
    for (other, order) in &links {
        if around.z(*other) == 6 && *other > atom && !(around.aromatic(atom) && around.aromatic(*other)) {
            match order {
                2 => add(Kind::Alkene, atom, vec![atom, *other]),
                3 => add(Kind::Alkyne, atom, vec![atom, *other]),
                _ => {}
            }
        }
        // Nitrilo e imina: el carbono manda, el nitrógeno acompaña.
        if around.z(*other) == 7 {
            match order {
                3 => add(Kind::Nitrile, atom, vec![atom, *other]),
                2 if !around.aromatic(atom) => add(Kind::Imine, atom, vec![atom, *other]),
                _ => {}
            }
        }
    }
    let Some(chalcogen) = around.chalcogen(atom) else {
        // Acetales y hemiacetales: un carbono tetraédrico con dos oxígenos.
        if let [one, two] = around.single_oxygens(atom)[..] {
            let hydroxyls = [one, two].iter().filter(|o| around.hydrogens(**o) > 0).count();
            match hydroxyls {
                0 => add(Kind::Acetal, atom, vec![atom, one, two]),
                1 => add(Kind::Hemiacetal, atom, vec![atom, one, two]),
                _ => {} // Dos OH en el mismo carbono: un hidrato, no un acetal.
            }
        }
        return;
    };
    let beside: Vec<Beside> = links
        .iter()
        .filter(|(other, _)| *other != chalcogen)
        .map(|(other, _)| Beside::of(around, atom, *other))
        .collect();
    let Some(kind) = acyl(around, atom, around.z(chalcogen) == 16, &beside) else { return };
    let mut atoms = vec![atom, chalcogen];
    for item in &beside {
        let whole =
            !matches!(item.role, Role::Carbon | Role::Other) || matches!(kind, Kind::Ketone | Kind::Aldehyde);
        if whole {
            atoms.push(item.atom);
            if matches!(item.role, Role::Ester | Role::Acyloxy | Role::Thio) {
                atoms.extend(around.links(item.atom).into_iter().map(|(o, _)| o).filter(|o| *o != atom));
            }
        }
    }
    atoms.sort_unstable();
    atoms.dedup();
    add(kind, atom, atoms);
}

/// Qué es un sustituyente del carbonilo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Role {
    Carbon,
    Hydroxyl,
    /// Un O sin hidrógeno ni nada más: el del anión.
    Oxide,
    Ester,
    /// Un O que lleva a otro acilo.
    Acyloxy,
    Nitrogen,
    /// Un N que lleva a otro acilo de carbono.
    Imidic,
    Halogen,
    Mercapto,
    Sulfide,
    Thio,
    Other,
}

struct Beside {
    atom: usize,
    role: Role,
}

impl Beside {
    fn of(around: &Around, carbon: usize, atom: usize) -> Beside {
        let beyond: Vec<usize> =
            around.links(atom).into_iter().map(|(other, _)| other).filter(|other| *other != carbon).collect();
        let acyl = |other: &usize| around.is_acyl(*other);
        let role = match around.z(atom) {
            6 => Role::Carbon,
            8 if around.hydrogens(atom) > 0 => Role::Hydroxyl,
            8 if beyond.is_empty() => Role::Oxide,
            8 if beyond.iter().any(acyl) => Role::Acyloxy,
            8 => Role::Ester,
            // Una imida une dos acilos de carbono; una acilurea o un N-acilcarbamato
            // no lo son, y cada carbonilo dice lo suyo.
            7 if beyond.iter().any(|other| acyl(other) && around.heteros(*other) == 1) => Role::Imidic,
            7 => Role::Nitrogen,
            16 if around.hydrogens(atom) > 0 => Role::Mercapto,
            16 if beyond.is_empty() => Role::Sulfide,
            16 => Role::Thio,
            z if HALOGENS.contains(&z) => Role::Halogen,
            _ => Role::Other,
        };
        Beside { atom, role }
    }
}

impl Around<'_> {
    /// Cuántos heteroátomos lleva este carbono por enlace sencillo.
    fn heteros(&self, carbon: usize) -> usize {
        self.links(carbon).into_iter().filter(|(o, order)| *order == 1 && self.z(*o) != 6).count()
    }
}

/// Qué función es un C=O (o un C=S, si `thio`) con esto al lado. Mira cuántos hay
/// de cada clase, así que no depende de en qué orden se den.
fn acyl(around: &Around, atom: usize, thio: bool, beside: &[Beside]) -> Option<Kind> {
    let count = |roles: &[Role]| beside.iter().filter(|item| roles.contains(&item.role)).count();
    let heteros = beside.len() - count(&[Role::Carbon]);
    let oxygens = count(&[Role::Hydroxyl, Role::Oxide, Role::Ester, Role::Acyloxy]);
    let nitrogens = count(&[Role::Nitrogen, Role::Imidic]);
    let sulfurs = count(&[Role::Mercapto, Role::Sulfide, Role::Thio]);
    let halogens = count(&[Role::Halogen]);
    if count(&[Role::Other]) > 0 {
        return None;
    }
    if heteros == 2 {
        // Los derivados del ácido carbónico.
        let sulfur = thio || sulfurs > 0;
        return Some(match (oxygens + sulfurs, nitrogens, halogens) {
            (0, 2, 0) if thio => Kind::Thiourea,
            (0, 2, 0) => Kind::Urea,
            (_, _, 1..) if oxygens + sulfurs == 1 => Kind::Haloformate,
            (_, _, 1..) => Kind::AcylHalide,
            (_, 1, 0) if sulfur => Kind::Thiocarbamate,
            (_, 1, 0) if count(&[Role::Oxide]) > 0 => Kind::CarbamateIon,
            (_, 1, 0) if count(&[Role::Hydroxyl]) > 0 => Kind::CarbamicAcid,
            (_, 1, 0) => Kind::Carbamate,
            _ if sulfur => Kind::Thiocarbonate,
            _ if count(&[Role::Oxide]) > 0 => Kind::CarbonateIon,
            _ if count(&[Role::Hydroxyl]) > 0 => Kind::CarbonicAcid,
            _ => Kind::Carbonate,
        });
    }
    if heteros > 2 {
        return None;
    }
    let Some(hetero) = beside.iter().find(|item| item.role != Role::Carbon) else {
        // Sin heteroátomo: cetona con dos carbonos, aldehído si le queda un
        // hidrógeno. Un C=S así es una tiocetona, que no está en el catálogo.
        return match beside.len() {
            _ if thio => None,
            2 => Some(Kind::Ketone),
            _ if around.hydrogens(atom) > 0 => Some(Kind::Aldehyde),
            _ => None,
        };
    };
    let in_ring = around.same_ring(atom, hetero.atom);
    Some(match hetero.role {
        Role::Hydroxyl | Role::Oxide | Role::Mercapto | Role::Sulfide
            if thio || matches!(hetero.role, Role::Mercapto | Role::Sulfide) =>
        {
            Kind::ThioAcid
        }
        Role::Hydroxyl => Kind::CarboxylicAcid,
        Role::Oxide => Kind::Carboxylate,
        Role::Thio => Kind::Thioester,
        Role::Ester if thio => Kind::Thioester,
        Role::Acyloxy => Kind::Anhydride,
        Role::Ester if in_ring => Kind::Lactone,
        Role::Ester => Kind::Ester,
        Role::Nitrogen | Role::Imidic if thio => Kind::Thioamide,
        Role::Imidic => Kind::Imide,
        Role::Nitrogen if in_ring => Kind::Lactam,
        Role::Nitrogen => Kind::Amide,
        Role::Halogen => Kind::AcylHalide,
        _ => return None,
    })
}

fn nitrogen(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    let charge = around.m.atoms()[atom].charge;
    // Nitro: dos oxígenos terminales sin hidrógeno, y al menos uno con doble.
    let oxygens: Vec<(usize, i32)> = links
        .iter()
        .copied()
        .filter(|(o, _)| around.z(*o) == 8 && around.heavy(*o) == 1 && around.hydrogens(*o) == 0)
        .collect();
    if oxygens.len() == 2 && links.len() == 3 && oxygens.iter().any(|(_, order)| *order == 2) {
        return add(Kind::Nitro, atom, vec![atom, oxygens[0].0, oxygens[1].0]);
    }
    // Azo: dos nitrógenos unidos por doble enlace, ninguno en un aromático.
    for (other, order) in &links {
        if *order == 2 && around.z(*other) == 7 && *other > atom && !around.aromatic(atom) {
            add(Kind::Azo, atom, vec![atom, *other]);
        }
    }
    // Lo demás sólo tiene sentido con enlaces sencillos: una imina la dice
    // el carbono, y un nitrilo también.
    if links.iter().any(|(_, order)| *order > 1) {
        return;
    }
    // Amida, carbamato y urea los dice el carbono del carbonilo.
    if links.iter().any(|(other, _)| around.is_acyl(*other)) {
        return;
    }
    if around.aromatic(atom) {
        return; // El nitrógeno de una piridina no es una amina.
    }
    let kind = match (links.len(), charge) {
        (4, c) if c > 0 => Kind::Ammonium,
        _ if links.iter().any(|(other, _)| around.aromatic(*other)) => Kind::Aniline,
        (1, _) => Kind::Amine1,
        (2, _) => Kind::Amine2,
        (3, _) => Kind::Amine3,
        _ => return,
    };
    let mut atoms = vec![atom];
    atoms.extend(links.iter().map(|(other, _)| *other));
    add(kind, atom, atoms);
}

fn oxygen(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    if links.iter().any(|(_, order)| *order > 1) {
        return; // Un carbonilo lo dice su carbono.
    }
    if around.aromatic(atom) {
        return; // El oxígeno del furano no es un éter.
    }
    // Un oxígeno pegado a un carbonilo es parte de un éster, un ácido o un
    // anhídrido, y eso ya lo ha dicho el carbono.
    if links.iter().any(|(other, _)| around.is_acyl(*other)) {
        return;
    }
    // Un carbono con dos oxígenos es un acetal o un hemiacetal, y lo dice él.
    if links.iter().any(|(other, _)| around.z(*other) == 6 && around.single_oxygens(*other).len() > 1) {
        return;
    }
    let carbons: Vec<usize> =
        links.iter().filter(|(other, _)| around.z(*other) == 6).map(|(o, _)| *o).collect();
    match (&carbons[..], around.hydrogens(atom)) {
        ([carbon], h) if h > 0 => {
            let kind = if around.aromatic(*carbon) {
                Kind::Phenol
            } else {
                match around.carbons(*carbon) {
                    0 | 1 => Kind::Alcohol1,
                    2 => Kind::Alcohol2,
                    _ => Kind::Alcohol3,
                }
            };
            add(kind, atom, vec![atom, *carbon]);
        }
        ([one, two], _) => {
            let kind = if around.ring_size_of(atom) == Some(3) { Kind::Epoxide } else { Kind::Ether };
            add(kind, atom, vec![atom, *one, *two]);
        }
        _ => {}
    }
}

fn sulfur(around: &Around, atom: usize, add: &mut impl FnMut(Kind, usize, Vec<usize>)) {
    let links = around.links(atom);
    let of = |order: i32, hydroxyl: bool| -> Vec<usize> {
        links
            .iter()
            .filter(|(o, seen)| *seen == order && around.z(*o) == 8 && (around.hydrogens(*o) > 0) == hydroxyl)
            .map(|(o, _)| *o)
            .collect()
    };
    let (oxygens, hydroxyls) = (of(2, false), of(1, true));
    let carbons = around.carbons(atom);
    if !oxygens.is_empty() {
        let mut atoms = vec![atom];
        atoms.extend(&oxygens);
        atoms.extend(&hydroxyls);
        // Una sulfona y un sulfóxido llevan dos carbonos. Con otra cosa al lado
        // —un N, un O⁻, un halógeno— son funciones que no están en el catálogo.
        match (oxygens.len(), hydroxyls.len(), carbons) {
            (2, 1, _) => add(Kind::SulfonicAcid, atom, atoms),
            (2, 0, 2) => add(Kind::Sulfone, atom, atoms),
            (1, 0, 2) => add(Kind::Sulfoxide, atom, atoms),
            _ => {}
        }
        return;
    }
    if around.aromatic(atom) || links.iter().any(|(other, order)| *order > 1 || around.is_acyl(*other)) {
        return; // El azufre del tiofeno no es un tioéter, y el de un tioéster lo dice su carbono.
    }
    let sulfurs: Vec<usize> = links.iter().filter(|(o, _)| around.z(*o) == 16).map(|(o, _)| *o).collect();
    for other in &sulfurs {
        if *other > atom {
            add(Kind::Disulfide, atom, vec![atom, *other]);
        }
    }
    if !sulfurs.is_empty() {
        return;
    }
    if around.hydrogens(atom) > 0 && carbons == 1 {
        add(Kind::Thiol, atom, vec![atom, links[0].0]);
    } else if carbons == 2 && links.len() == 2 {
        add(Kind::Thioether, atom, vec![atom, links[0].0, links[1].0]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::drawn;

    /// Los grupos de una molécula, por su nombre, ordenados.
    fn names(m: &Molecule) -> Vec<&'static str> {
        let mut names: Vec<&'static str> = find(m).iter().map(|group| group.kind.name()).collect();
        names.sort_unstable();
        names
    }

    #[test]
    fn the_alcohols_tell_their_class_apart() {
        // Etanol, isopropanol y terc-butanol.
        let ethanol = drawn(&[("C", 3, 0), ("C", 2, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&ethanol), ["alcohol primario"]);
        let propanol =
            drawn(&[("C", 3, 0), ("C", 1, 0), ("C", 3, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 1)]);
        assert_eq!(names(&propanol), ["alcohol secundario"]);
        let butanol = drawn(
            &[("C", 3, 0), ("C", 0, 0), ("C", 3, 0), ("C", 3, 0), ("O", 1, 0)],
            &[(1, 2, 1), (2, 3, 1), (2, 4, 1), (2, 5, 1)],
        );
        assert_eq!(names(&butanol), ["alcohol terciario"]);
    }

    #[test]
    fn the_carbonyls_are_told_apart_by_what_is_next_to_them() {
        // Acetaldehído, acetona, ácido acético, acetato de metilo,
        // acetamida y cloruro de acetilo: el mismo C=O, seis grupos.
        let aldehyde = drawn(&[("C", 3, 0), ("C", 1, 0), ("O", 0, 0)], &[(1, 2, 1), (2, 3, 2)]);
        assert_eq!(names(&aldehyde), ["aldehído"]);
        let ketone =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&ketone), ["cetona"]);
        let acid =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&acid), ["ácido carboxílico"]);
        let ester = drawn(
            &[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("O", 0, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 2), (2, 4, 1), (4, 5, 1)],
        );
        assert_eq!(names(&ester), ["éster"]);
        let amide =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("N", 2, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&amide), ["amida"]);
        let chloride =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("Cl", 0, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&chloride), ["haluro de acilo"]);
        // Y el acetato, que no es un ácido.
        let salt =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("O", 0, -1)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&salt), ["carboxilato"]);
    }

    #[test]
    fn a_ring_turns_an_ester_into_a_lactone_and_an_amide_into_a_lactam() {
        // γ-butirolactona: anillo de cinco con O y C=O dentro.
        let lactone = drawn(
            &[("C", 0, 0), ("O", 0, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 1, 1), (1, 6, 2)],
        );
        assert_eq!(names(&lactone), ["lactona"]);
        // 2-pirrolidona: lo mismo con nitrógeno.
        let lactam = drawn(
            &[("C", 0, 0), ("N", 1, 0), ("C", 2, 0), ("C", 2, 0), ("C", 2, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 1, 1), (1, 6, 2)],
        );
        assert_eq!(names(&lactam), ["lactama"]);
    }

    #[test]
    fn the_amines_and_the_aromatic_nitrogen_are_not_the_same_thing() {
        let methylamine = drawn(&[("C", 3, 0), ("N", 2, 0)], &[(1, 2, 1)]);
        assert_eq!(names(&methylamine), ["amina primaria"]);
        let dimethylamine = drawn(&[("C", 3, 0), ("N", 1, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&dimethylamine), ["amina secundaria"]);
        let trimethylamine =
            drawn(&[("C", 3, 0), ("N", 0, 0), ("C", 3, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 1)]);
        assert_eq!(names(&trimethylamine), ["amina terciaria"]);
        let ammonium = drawn(
            &[("C", 3, 0), ("N", 0, 1), ("C", 3, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 1), (2, 4, 1), (2, 5, 1)],
        );
        assert_eq!(names(&ammonium), ["amonio"]);
        // Piridina: el nitrógeno del anillo no es una amina y no hay grupo.
        let pyridine = drawn(
            &[("N", 0, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0), ("C", 1, 0)],
            &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)],
        );
        assert_eq!(names(&pyridine), Vec::<&str>::new(), "una piridina no tiene grupo funcional");
    }

    #[test]
    fn phenol_is_not_an_alcohol_and_aniline_is_not_an_amine() {
        let ring = |substituent: &str, hydrogens: i32| {
            drawn(
                &[
                    ("C", 0, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    ("C", 1, 0),
                    (substituent, hydrogens, 0),
                ],
                &[(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1), (1, 7, 1)],
            )
        };
        assert_eq!(names(&ring("O", 1)), ["fenol"]);
        assert_eq!(names(&ring("N", 2)), ["amina aromática"]);
        assert_eq!(names(&ring("Cl", 0)), ["halogenuro de arilo"]);
    }

    #[test]
    fn an_ether_in_a_three_ring_is_an_epoxide() {
        let ether = drawn(&[("C", 3, 0), ("O", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&ether), ["éter"]);
        let epoxide = drawn(&[("C", 2, 0), ("O", 0, 0), ("C", 2, 0)], &[(1, 2, 1), (2, 3, 1), (1, 3, 1)]);
        assert_eq!(names(&epoxide), ["epóxido"]);
        // 18-corona-6: seis éteres y ni un alcohol.
        let crown = crate::examples::crown_ether();
        let mut atoms: Vec<(&str, i32, i32)> = Vec::new();
        for index in 0..crown.atom_count() {
            atoms.push((if index % 3 == 0 { "O" } else { "C" }, 0, 0));
        }
        let bonds: Vec<(i64, i64, i32)> = (0..crown.bond_count())
            .map(|bond| {
                let (a, b) = crown.ends(bond);
                (a as i64 + 1, b as i64 + 1, 1)
            })
            .collect();
        let crown = drawn(&atoms, &bonds);
        let found = find(&crown);
        assert_eq!(found.len(), 6, "seis oxígenos");
        assert!(found.iter().all(|group| group.kind == Kind::Ether));
    }

    #[test]
    fn the_sugar_carbon_with_two_oxygens_is_a_hemiacetal() {
        // El carbono anomérico de una piranosa: OH y el oxígeno del anillo.
        let anomeric =
            drawn(&[("C", 1, 0), ("O", 1, 0), ("O", 0, 0), ("C", 2, 0)], &[(1, 2, 1), (1, 3, 1), (3, 4, 1)]);
        assert_eq!(names(&anomeric), ["hemiacetal"]);
        // Y con los dos oxígenos sustituidos, un acetal.
        let acetal = drawn(
            &[("C", 1, 0), ("O", 0, 0), ("O", 0, 0), ("C", 3, 0), ("C", 3, 0)],
            &[(1, 2, 1), (1, 3, 1), (2, 4, 1), (3, 5, 1)],
        );
        assert_eq!(names(&acetal), ["acetal"]);
    }

    #[test]
    fn the_sulfur_groups_are_told_apart_by_their_oxygens() {
        let thiol = drawn(&[("C", 3, 0), ("S", 1, 0)], &[(1, 2, 1)]);
        assert_eq!(names(&thiol), ["tiol"]);
        let thioether = drawn(&[("C", 3, 0), ("S", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1)]);
        assert_eq!(names(&thioether), ["tioéter"]);
        let sulfoxide =
            drawn(&[("C", 3, 0), ("S", 0, 0), ("C", 3, 0), ("O", 0, 0)], &[(1, 2, 1), (2, 3, 1), (2, 4, 2)]);
        assert_eq!(names(&sulfoxide), ["sulfóxido"]);
        let sulfone = drawn(
            &[("C", 3, 0), ("S", 0, 0), ("C", 3, 0), ("O", 0, 0), ("O", 0, 0)],
            &[(1, 2, 1), (2, 3, 1), (2, 4, 2), (2, 5, 2)],
        );
        assert_eq!(names(&sulfone), ["sulfona"]);
        let acid = drawn(
            &[("C", 3, 0), ("S", 0, 0), ("O", 0, 0), ("O", 0, 0), ("O", 1, 0)],
            &[(1, 2, 1), (2, 3, 2), (2, 4, 2), (2, 5, 1)],
        );
        assert_eq!(names(&acid), ["ácido sulfónico"]);
        let disulfide =
            drawn(&[("C", 3, 0), ("S", 0, 0), ("S", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 1), (3, 4, 1)]);
        assert_eq!(names(&disulfide), ["disulfuro"]);
    }

    #[test]
    fn the_unsaturations_and_the_nitrogen_groups() {
        let alkene = drawn(&[("C", 2, 0), ("C", 2, 0)], &[(1, 2, 2)]);
        assert_eq!(names(&alkene), ["alqueno"]);
        let alkyne = drawn(&[("C", 1, 0), ("C", 1, 0)], &[(1, 2, 3)]);
        assert_eq!(names(&alkyne), ["alquino"]);
        let nitrile = drawn(&[("C", 3, 0), ("C", 0, 0), ("N", 0, 0)], &[(1, 2, 1), (2, 3, 3)]);
        assert_eq!(names(&nitrile), ["nitrilo"]);
        let imine = drawn(&[("C", 3, 0), ("C", 1, 0), ("N", 1, 0)], &[(1, 2, 1), (2, 3, 2)]);
        assert_eq!(names(&imine), ["imina"]);
        let nitro =
            drawn(&[("C", 3, 0), ("N", 0, 1), ("O", 0, 0), ("O", 0, -1)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        assert_eq!(names(&nitro), ["nitro"]);
        let azo =
            drawn(&[("C", 3, 0), ("N", 0, 0), ("N", 0, 0), ("C", 3, 0)], &[(1, 2, 1), (2, 3, 2), (3, 4, 1)]);
        assert_eq!(names(&azo), ["azo"]);
    }

    #[test]
    fn a_molecule_with_several_groups_gives_them_all() {
        // Paracetamol: fenol y amida, y ni un alcohol.
        let m = drawn(
            &[
                ("C", 0, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("C", 0, 0),
                ("C", 1, 0),
                ("C", 1, 0),
                ("O", 1, 0),
                ("N", 1, 0),
                ("C", 0, 0),
                ("O", 0, 0),
                ("C", 3, 0),
            ],
            &[
                (1, 2, 2),
                (2, 3, 1),
                (3, 4, 2),
                (4, 5, 1),
                (5, 6, 2),
                (6, 1, 1),
                (1, 7, 1),
                (4, 8, 1),
                (8, 9, 1),
                (9, 10, 2),
                (9, 11, 1),
            ],
        );
        assert_eq!(names(&m), ["amida", "fenol"]);
    }

    /// GF-02: los dos órdenes de escribir el mismo carbamato, y sus parientes.
    #[test]
    fn a_carbonyl_with_two_heteroatoms_is_said_by_what_it_carries() {
        let with = |one: (&'static str, i32), two: (&'static str, i32), chalcogen: &'static str| {
            let of = |x: (&'static str, i32), y: (&'static str, i32)| {
                drawn(
                    &[("C", 0, 0), (chalcogen, 0, 0), (x.0, x.1, 0), (y.0, y.1, 0), ("C", 3, 0), ("C", 3, 0)],
                    &[(1, 2, 2), (1, 3, 1), (1, 4, 1), (3, 5, 1), (4, 6, 1)],
                )
            };
            let (a, b) = (names(&of(one, two)), names(&of(two, one)));
            assert_eq!(a, b, "{one:?} y {two:?}: el orden no decide");
            a
        };
        assert_eq!(with(("O", 0), ("N", 1), "O"), ["carbamato"]);
        assert_eq!(with(("N", 1), ("N", 1), "O"), ["urea"]);
        assert_eq!(with(("O", 0), ("O", 0), "O"), ["éster carbónico"]);
        assert_eq!(with(("N", 1), ("N", 1), "S"), ["tiourea"]);
        assert_eq!(with(("S", 0), ("N", 1), "O"), ["tiocarbamato"]);
        assert_eq!(with(("O", 0), ("S", 0), "S"), ["tiocarbonato"]);
    }

    /// Los carbonilos con un heteroátomo que no estaban, y los que no son nada de
    /// esto y antes salían como aldehídos.
    #[test]
    fn the_other_acyl_groups_and_what_is_left_unnamed() {
        let acetyl = |atom: (&'static str, i32), tail: bool| {
            let mut atoms = vec![("C", 3, 0), ("C", 0, 0), ("O", 0, 0), (atom.0, atom.1, 0)];
            let mut bonds = vec![(1, 2, 1), (2, 3, 2), (2, 4, 1)];
            if tail {
                atoms.push(("C", 3, 0));
                bonds.push((4, 5, 1));
            }
            names(&drawn(&atoms, &bonds))
        };
        assert_eq!(acetyl(("S", 0), true), ["tioéster"]);
        assert_eq!(acetyl(("S", 1), false), ["ácido tiocarboxílico"]);
        assert!(acetyl(("Si", 3), false).is_empty(), "un acilsilano no está en el catálogo");
        // Diacetamida: una imida, dicha en sus dos carbonilos, y ninguna amida.
        let imide = drawn(
            &[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("N", 1, 0), ("C", 0, 0), ("O", 0, 0), ("C", 3, 0)],
            &[(1, 2, 1), (2, 3, 2), (2, 4, 1), (4, 5, 1), (5, 6, 2), (5, 7, 1)],
        );
        assert_eq!(names(&imide), ["imida", "imida"]);
        // CO₂ y ceteno: cumulenos, no aldehídos.
        assert!(names(&drawn(&[("C", 0, 0), ("O", 0, 0), ("O", 0, 0)], &[(1, 2, 2), (1, 3, 2)])).is_empty());
        let ketene = drawn(&[("C", 2, 0), ("C", 0, 0), ("O", 0, 0)], &[(1, 2, 2), (2, 3, 2)]);
        assert_eq!(names(&ketene), ["alqueno"]);
        // Metanosulfonamida: no es una sulfona.
        let sulfonamide = drawn(
            &[("C", 3, 0), ("S", 0, 0), ("O", 0, 0), ("O", 0, 0), ("N", 2, 0)],
            &[(1, 2, 1), (2, 3, 2), (2, 4, 2), (2, 5, 1)],
        );
        assert!(!names(&sulfonamide).contains(&"sulfona"));
    }

    /// GF-01: dibujar los hidrógenos no cambia nada, ni siquiera si son deuterio.
    #[test]
    fn a_drawn_hydrogen_is_the_same_hydrogen() {
        let acid =
            drawn(&[("C", 3, 0), ("C", 0, 0), ("O", 0, 0), ("O", 1, 0)], &[(1, 2, 1), (2, 3, 2), (2, 4, 1)]);
        let full = crate::testing::with_drawn_hydrogens(&acid, || true).m;
        assert_eq!(full.atom_count(), 8);
        assert_eq!(find(&acid), find(&full), "mismos grupos, mismos átomos");
        let mut atoms = full.atoms().to_vec();
        atoms.iter_mut().filter(|atom| atom.is_hydrogen()).for_each(|atom| atom.isotope = Some(2));
        let heavy = Molecule::new(atoms, full.bonds().to_vec(), full.policy());
        assert_eq!(find(&acid), find(&heavy), "CD₃CO₂D también es un ácido");
    }
}
