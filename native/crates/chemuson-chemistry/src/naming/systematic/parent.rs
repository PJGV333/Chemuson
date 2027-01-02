//! El progenitor de la molécula entera: qué grupo manda, qué esqueleto lo lleva y con qué
//! terminación. Las decisiones de P-41 y P-44 las toma el CPE sobre el grafo completo; aquí se les
//! pone la palabra.

use chemuson_cpe::characteristic::polyacids::acid_order;
use chemuson_cpe::characteristic::{
    closed_by, principal, senior_parents, Characteristic, Doubled, Function, Joined, Stage, Swap,
};
use chemuson_cpe::priorities::Candidate;

use super::affixes::{self, Ending, Words};
use super::build::{Builder, Fail, Key, Locate, Named, Nitrogen, Piece, Tail};
use super::cover::{Claims, Order, Site, Told};
use super::multiplied::{Exit, Unit, MARK};
use super::oxoacids::infix;
use super::skeleton::{chain_frames, Frame};
use super::words::Label;

/// Lo que se decidió, para poder contarlo.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Decision {
    /// La función principal, si alguna da sufijo.
    pub function: Option<Function>,
    /// Los átomos que la definen.
    pub centers: Vec<usize>,
    /// Los átomos del progenitor.
    pub parent: Vec<usize>,
    /// Con qué clase de nombre se dice.
    pub method: Method,
    /// Cómo se llegó al progenitor.
    pub stages: Vec<Stage>,
    /// Los nombres que llegaron al final y perdieron. Sólo si se pidió la explicación.
    pub rivals: Vec<Rival>,
}

/// La operación con que se forma el nombre (P-51).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Method {
    #[default]
    Substitutive,
    /// Ésteres, haluros de ácido y óxidos, que se dicen con su clase en palabra aparte.
    FunctionalClass,
    /// Oxoácidos, carbónicos y anhídridos: su progenitor ya es el ácido.
    FunctionalParent,
    /// Varios ésteres de un mismo alcohol polivalente.
    Polyol,
    /// El mismo progenitor repetido.
    Multiplicative,
    /// Un nombre conservado que no admite sustituyentes.
    Retained,
}

impl Method {
    pub fn told(self) -> (&'static str, &'static str) {
        match self {
            Method::Substitutive => ("substitutive", "P-51.1"),
            Method::FunctionalClass => ("functional class", "P-51.2"),
            Method::FunctionalParent => ("functional parent", "P-65, P-67"),
            Method::Polyol => ("functional class, polyol", "P-65.6.3.3.3"),
            Method::Multiplicative => ("multiplicative", "P-51.3, P-45.1"),
            Method::Retained => ("retained, unsubstituted", "P-22.1.3, P-63.2.4"),
        }
    }
}

/// Un nombre que también sería de la molécula y no gana, con la regla que lo deja atrás.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rival {
    pub text: String,
    pub parent: Vec<usize>,
    pub reference: &'static str,
    pub told: &'static str,
}

/// Las palabras de una función: en la cadena que tiene su carbono, fuera de ella, y en el benceno.
fn words(function: Function, swap: &Swap) -> Words {
    let ending = match function {
        Function::Acid => Ending::Acid,
        Function::Carboxylate | Function::Ester => Ending::Ate,
        Function::AcylHalide | Function::AcylRadical => Ending::Acyl,
        Function::Acylium => {
            let acyl = affixes::words(swap, Ending::Acyl);
            let benzene = acyl.benzene.filter(|word| *word == "benzoyl").map(|_| "benzoylium");
            return Words {
                inner: format!("{}ium", acyl.inner),
                outer: format!("{}ium", acyl.outer),
                benzene,
            };
        }
        Function::Amide => Ending::Amide,
        Function::Amidium => Ending::Amidium,
        Function::Amidylium => Ending::Amidylium,
        Function::Amidyl => Ending::Amidyl,
        Function::Amidylidene => Ending::Amidylidene,
        Function::Hydrazide => Ending::Hydrazide,
        Function::Aldehyde => Ending::Aldehyde,
        _ => return simple(function, swap),
    };
    affixes::words(swap, ending)
}

/// Las de los grupos que no salen de un ácido.
fn simple(function: Function, swap: &Swap) -> Words {
    let of = |word, benzene| Words::both(word, benzene);
    match (function, swap.single, swap.double) {
        (Function::Nitrilium, _, _) => Words {
            inner: "nitrilium".into(),
            outer: "carbonitrilium".into(),
            benzene: Some("benzonitrilium"),
        },
        (Function::Nitrile | Function::NitrileOxide, _, _) => {
            Words { inner: "nitrile".into(), outer: "carbonitrile".into(), benzene: Some("benzonitrile") }
        }
        (Function::Ketone, _, Doubled::Sulfur) => of("thione", None),
        (Function::Ketone, _, Doubled::Selenium) => of("selone", None),
        (Function::Ketone, _, Doubled::Tellurium) => of("tellone", None),
        (Function::Ketone, _, _) => of("one", None),
        (Function::Alcohol, Joined::Sulfur, _) => of("thiol", None),
        (Function::Alcohol, Joined::Selenium, _) => of("selenol", None),
        (Function::Alcohol, Joined::Tellurium, _) => of("tellurol", None),
        (Function::Alcohol, _, _) => of("ol", Some("phenol")),
        (Function::Olate, Joined::Sulfur, _) => of("thiolate", None),
        (Function::Olate, Joined::Selenium, _) => of("selenolate", None),
        (Function::Olate, Joined::Tellurium, _) => of("tellurolate", None),
        (Function::Olate, _, _) => of("olate", Some("phenoxide")),
        (Function::Peroxol, far, near) => of(peroxol(near, far), None),
        (Function::Peroxolate, far, near) => Words::both(&format!("{}ate", peroxol(near, far)), None),
        (Function::Amine | Function::AmineOxide, _, _) => of("amine", Some("aniline")),
        (Function::Imine | Function::ImineOxide, _, _) => of("imine", None),
        (Function::Aminium, _, _) => of("aminium", Some("anilinium")),
        (Function::Iminium, _, _) => of("iminium", None),
        (Function::Aminylium, _, _) => of("aminylium", None),
        (Function::Aminylidene, _, _) => of("aminylidene", None),
        (Function::Diazonium, _, _) => of("diazonium", None),
        (Function::Aminide, _, _) => of("aminide", None),
        (Function::Iminide, _, _) => of("iminide", None),
        (Function::Aminyl, _, _) => of("aminyl", None),
        (Function::Iminyl, _, _) => of("iminyl", None),
        _ => of("", None),
    }
}

/// Los sufijos de la tabla 6.1, con lo que va junto al esqueleto delante.
fn peroxol(near: Doubled, far: Joined) -> &'static str {
    use {Doubled as D, Joined as J};
    match (near, far) {
        (D::Sulfur, J::Sulfur) => "dithioperoxol",
        (D::Selenium, J::Selenium) => "diselenoperoxol",
        (D::Tellurium, J::Tellurium) => "ditelluroperoxol",
        (D::Sulfur, J::Oxygen) => "SO-thioperoxol",
        (D::Selenium, J::Oxygen) => "SeO-selenoperoxol",
        (D::Tellurium, J::Oxygen) => "TeO-telluroperoxol",
        (D::Oxygen, J::Sulfur) => "OS-thioperoxol",
        (D::Oxygen, J::Selenium) => "OSe-selenoperoxol",
        (D::Oxygen, J::Tellurium) => "OTe-telluroperoxol",
        (D::Selenium, J::Sulfur) => "SeS-selenothioperoxol",
        (D::Tellurium, J::Sulfur) => "TeS-tellurothioperoxol",
        (D::Sulfur, J::Selenium) => "SSe-selenothioperoxol",
        (D::Sulfur, J::Tellurium) => "STe-tellurothioperoxol",
        (D::Tellurium, J::Selenium) => "TeSe-selenotelluroperoxol",
        (D::Selenium, J::Tellurium) => "SeTe-selenotelluroperoxol",
        _ => "peroxol",
    }
}

/// Los compuestos que conservan su nombre cuando no llevan nada puesto, y sólo entonces (P-22.1.3,
/// P-63.2.4): con un sustituyente vuelven a ser «metilbenceno» o «metoxibenceno».
fn kept_whole(text: &str) -> Option<&'static str> {
    Some(match text {
        "methylbenzene" => "toluene",
        "1,2-dimethylbenzene" => "1,2-xylene",
        "1,3-dimethylbenzene" => "1,3-xylene",
        "1,4-dimethylbenzene" => "1,4-xylene",
        "methoxybenzene" => "anisole",
        "ethyne" => "acetylene",
        _ => return None,
    })
}

/// Si su sufijo es un solo átomo que cuelga, y no un ácido.
fn lone_atom(function: Function) -> bool {
    matches!(function, Function::Olate | Function::Peroxolate | Function::Aminide | Function::Iminide)
}

const LOST: Fail = Fail::Unsupported("un grupo principal que no se sabe colgar de su esqueleto");

/// Los átomos de un grupo que necesita quien lo nombra.
#[derive(Default)]
struct Members {
    /// Lo que ocupa el sitio del «–OH».
    closing: Vec<usize>,
    /// Los nitrógenos que pueden llevar algo, en el orden de sus localizadores.
    nitrogens: Vec<usize>,
    halide: Option<String>,
}

/// Varios alcoholes iguales: «dimetil», «bis(2-cloroetil)», «di(dodecil)».
pub(super) fn alike(one: &Piece, many: usize) -> String {
    use super::words::{enclosed, misread, times, times_complex};
    match (many, one.compound) {
        (1, _) => one.text.clone(),
        (many, true) => {
            let times = if one.parts.is_empty() { times(many) } else { times_complex(many) };
            format!("{times}{}", enclosed(&one.text, one.depth))
        }
        (many, false) if misread(&one.text) => format!("{}({})", times(many), one.text),
        (many, false) if one.text.starts_with("tert-") => format!("{}-{}", times(many), one.text),
        (many, false) => format!("{}{}", times(many), one.text),
    }
}

/// Los que perdieron, cada texto una vez y por el orden en que van: el primero es el que más cerca estuvo.
fn rivals(winner: &Key, chosen: &str, mut reached: Vec<(Key, String, Vec<usize>)>) -> Vec<Rival> {
    reached.sort_by(|one, two| one.0.cmp(&two.0));
    let mut out: Vec<Rival> = Vec::new();
    for (key, text, parent) in reached {
        if text == chosen || out.iter().any(|one| one.text == text) {
            continue;
        }
        let Some((reference, told)) = winner.before(&key) else { continue };
        out.push(Rival { text, parent, reference, told });
        if out.len() == RIVALS {
            break;
        }
    }
    out
}

/// Cuántos nombres descartados se cuentan.
const RIVALS: usize = 12;

/// Los alcoholes de los ésteres, con la posición del carboxilo de cada uno.
type Alkyls = Vec<(Label, std::rc::Rc<Piece>)>;

impl Builder<'_> {
    /// El nombre de la molécula entera.
    pub fn whole(&self, found: &[Characteristic]) -> Named<(Piece, Decision)> {
        let mut senior = principal(found);
        // Con más de un óxido no se dice ninguno con la clase: van todos de prefijo (P-62.5).
        let kept: Vec<Characteristic>;
        let mut found = found;
        let oxides = found.iter().filter(|one| one.function.is_oxide()).count();
        if oxides > 1 && senior[0].function.is_oxide() {
            kept = found.iter().filter(|one| !one.function.is_oxide()).cloned().collect();
            found = &kept;
            senior = principal(found);
        }
        if let Some(first) = senior.first() {
            if first.function.is_carbonic() || first.function == Function::Anhydride {
                return self.functional(&senior);
            }
        }
        let extra = self.extras();
        let parents =
            senior_parents(self.m, found, &senior, extra.iter().map(|(one, _)| one.clone()).collect());
        if !parents.complete {
            return Err(Fail::Limit);
        }
        let candidates = parents.candidates;
        if parents.carried == 0 && !senior.is_empty() && candidates.is_empty() {
            return Err(LOST);
        }
        let mut best: Option<(Key, Piece, Decision)> = None;
        let mut reached: Vec<(Key, String, Vec<usize>)> = Vec::new();
        let mut failed = Fail::Unsupported("una molécula sin un esqueleto que este motor sepa nombrar");
        for candidate in &candidates {
            let groups: Vec<&Characteristic> =
                senior.iter().filter(|group| group.on(self.m, candidate, parents.outside)).collect();
            for frame in self.numbered(candidate, &extra) {
                match self.with_groups(&frame, &groups, parents.outside) {
                    Ok((key, piece)) => {
                        if self.explain {
                            let parent = frame.atoms.iter().map(|(atom, _)| *atom).collect();
                            reached.push((key.clone(), piece.text.clone(), parent));
                        }
                        if best.as_ref().is_none_or(|(old, _, _)| key < *old) {
                            let decision = Decision {
                                function: groups.first().map(|group| group.function),
                                centers: groups.iter().map(|group| group.center).collect(),
                                parent: frame.atoms.iter().map(|(atom, _)| *atom).collect(),
                                method: Method::Substitutive,
                                stages: Vec::new(),
                                rivals: Vec::new(),
                            };
                            best = Some((key, piece, decision));
                        }
                    }
                    Err(Fail::Limit) => return Err(Fail::Limit),
                    Err(why) => failed = why,
                }
            }
        }
        let (key, mut piece, mut decision) = best.ok_or(failed)?;
        if decision
            .function
            .is_some_and(|one| matches!(one, Function::Ester | Function::AcylHalide) || one.is_oxide())
        {
            decision.method = Method::FunctionalClass;
        }
        decision.stages = parents.stages;
        decision.rivals = rivals(&key, &piece.text, reached);
        if let Some(whole) = self.polyol(found, &senior, &decision)? {
            return Ok((whole, Decision { method: Method::Polyol, ..decision }));
        }
        if let Some(whole) = self.repeated_parents(&candidates, &senior, &extra, parents.outside)? {
            return Ok((whole, Decision { method: Method::Multiplicative, ..decision }));
        }
        if let Some(kept) = kept_whole(&piece.text) {
            piece.text = kept.into();
            decision.method = Method::Retained;
        }
        Ok((piece, decision))
    }

    /// Varios ésteres de un mismo alcohol polivalente: «diacetato de etano-1,2-diilo» (P-65.6.3.3.3).
    fn polyol(
        &self,
        found: &[Characteristic],
        senior: &[Characteristic],
        decision: &Decision,
    ) -> Named<Option<Piece>> {
        let esters = senior.iter().filter(|one| one.function == Function::Ester);
        let esters: Vec<(&Characteristic, Exit)> = esters
            .filter_map(|one| {
                let bridge = *one.atoms.last()?;
                let (far, _) = *self.others(bridge, one.center).first()?;
                (self.z(bridge) == 8 && self.others(bridge, one.center).len() == 1)
                    .then_some((one, (bridge, far)))
            })
            .collect();
        let [center] = decision.centers[..] else { return Ok(None) };
        let Some(main) = esters.iter().find(|(one, _)| one.center == center) else { return Ok(None) };
        // El alcohol: lo que se alcanza desde su carbono sin pasar por el O de ningún éster.
        let mut reach = std::collections::BTreeSet::from([main.1 .1]);
        let mut open = vec![main.1 .1];
        while let Some(atom) = open.pop() {
            for (other, _) in self.links(atom) {
                if !esters.iter().any(|(_, exit)| exit.0 == other) && reach.insert(other) {
                    open.push(other);
                }
            }
        }
        let members: Vec<&(&Characteristic, Exit)> = esters
            .iter()
            .filter(|(one, exit)| reach.contains(&exit.1) && !reach.contains(&one.center))
            .collect();
        if members.len() < 2 {
            return Ok(None);
        }
        let exits: Vec<Exit> = members.iter().map(|one| one.1).collect();
        let Some((linker, order)) = self.linker(&exits, &Default::default())? else { return Ok(None) };
        let mut anions: Vec<Piece> = Vec::new();
        for (group, exit) in &members {
            self.links.borrow_mut().insert(*exit);
            let named = self.anion(found, group);
            self.links.borrow_mut().remove(exit);
            match named {
                Ok(mut piece) => {
                    let Some(text) = piece.text.strip_prefix(&format!("{MARK} ")) else { return Ok(None) };
                    piece.text = text.to_owned();
                    piece.parts.retain(|(_, part)| part.text != MARK);
                    anions.push(piece);
                }
                Err(Fail::Limit) => return Err(Fail::Limit),
                Err(_) => return Ok(None),
            }
        }
        let same = anions.windows(2).all(|pair| pair[0].text == pair[1].text);
        let words = if same {
            let one = &anions[0];
            // «Bis(cloroacetato)», «di[(9Z)-octadec-9-enoato]», «diacetato».
            let plain = one.parts.is_empty() && one.text.chars().all(|c| c.is_ascii_lowercase());
            alike(&Piece { compound: !plain, ..one.clone() }, anions.len())
        } else {
            let at = |exit: &Exit| linker.atoms.iter().find(|one| one.0 == exit.1).map(|one| one.1.clone());
            let Some(labels) = exits.iter().map(at).collect::<Option<Vec<Label>>>() else { return Ok(None) };
            let Some(words) = self.mixed(&linker, &labels, &anions) else { return Ok(None) };
            words
        };
        let text = format!("{} {words}", linker.text);
        let atoms = linker.atoms.clone();
        let mut parts = vec![(Label::default(), std::rc::Rc::new(Piece { atoms: Vec::new(), ..linker }))];
        let anions: Vec<_> =
            anions.into_iter().map(|one| (Label::default(), std::rc::Rc::new(one))).collect();
        parts.extend(order.iter().map(|at| anions[*at].clone()));
        let whole = self.plain(text, Claims::default());
        Ok(Some(Piece { parts, atoms, compound: true, ..whole }))
    }

    /// «1,2-diacetato 3-propanoato»: cada anión con su posición, por orden alfabético, y con los
    /// localizadores más bajos para el primero si el alcohol se puede contar al revés.
    fn mixed(&self, linker: &Piece, labels: &[Label], anions: &[Piece]) -> Option<String> {
        let count = linker.atoms.len();
        let carbon = linker.atoms.iter().all(|(atom, _)| self.z(*atom) == 6 && !self.ring(*atom));
        let turned = |label: &Label| {
            let place = linker.atoms.iter().position(|(_, one)| one == label)?;
            linker.atoms.get(count - 1 - place).map(|one| one.1.clone())
        };
        let back: Option<Vec<Label>> = labels.iter().map(turned).collect();
        let sorted = |labels: &[Label]| {
            let mut all = labels.to_vec();
            all.sort();
            all
        };
        let fixed = linker.parts.iter().all(|(at, _)| turned(at).as_ref() == Some(at));
        let benzene = linker.text.ends_with("phenylene") && linker.parts.is_empty();
        // En un fenileno sin nada más, el 1 es cualquiera de los dos.
        let other = || (benzene && labels.len() == 2).then(|| labels.iter().rev().cloned().collect());
        let back = back.filter(|back| carbon && fixed && sorted(back) == sorted(labels)).or_else(other);
        // «Metileno acetato formiato»: sin localizadores, lo que empiece por una cifra no se sabría leer.
        let simple = anions.iter().all(|one| one.text.chars().all(|c| c.is_ascii_lowercase()));
        if count == 1 && !simple {
            return None;
        }
        let even = simple && anions.len() == 2 && (count == 1 || benzene || back.is_some());
        let written = |labels: &[Label]| {
            let mut each: Vec<(String, &Piece, &Label)> = Vec::new();
            for (one, at) in anions.iter().zip(labels) {
                each.push((super::words::alphabetical(&one.text), one, at));
            }
            each.sort_by(|one, two| (&one.0, &one.1.text, one.2).cmp(&(&two.0, &two.1.text, two.2)));
            let cited: Vec<Label> = each.iter().map(|one| one.2.clone()).collect();
            let words = each.chunk_by(|one, two| one.1.text == two.1.text).map(|same| {
                let one = same[0].1;
                let plain = one.parts.is_empty() && one.text.chars().all(|c| c.is_ascii_lowercase());
                let word = match (plain, same.len() > 1 || !even) {
                    (false, true) => alike(&Piece { compound: true, ..one.clone() }, same.len()),
                    _ => alike(one, same.len()),
                };
                let at: Vec<Label> = same.iter().map(|one| one.2.clone()).collect();
                match (even, plain || same.len() > 1) {
                    (true, _) => word,
                    (false, true) => format!("{}-{word}", super::words::listed(&at)),
                    (false, false) => {
                        format!(
                            "{}-{}",
                            super::words::listed(&at),
                            super::words::enclosed(&one.text, one.depth)
                        )
                    }
                }
            });
            (cited, words.collect::<Vec<_>>().join(" "))
        };
        let ways = std::iter::once(labels.to_vec()).chain(back).map(|labels| written(&labels));
        ways.min().map(|one| one.1)
    }

    /// El anión de un solo éster, con su alcohol delante.
    fn anion(&self, found: &[Characteristic], group: &Characteristic) -> Named<Piece> {
        let one = [group.clone()];
        let parents = senior_parents(self.m, found, &one, Vec::new());
        let mut best: Option<(Key, Piece)> = None;
        for candidate in &parents.candidates {
            for frame in self.numbered(candidate, &[]) {
                let named = self.with_groups(&frame, &[group], parents.outside)?;
                if best.as_ref().is_none_or(|old| named.0 < old.0) {
                    best = Some(named);
                }
            }
        }
        best.map(|one| one.1).ok_or(LOST)
    }

    /// Los progenitores empatados, por si son varias copias del mismo unidas por algo simétrico.
    fn repeated_parents(
        &self,
        candidates: &[Candidate],
        senior: &[Characteristic],
        extra: &[(Candidate, Vec<Frame>)],
        outside: bool,
    ) -> Named<Option<Piece>> {
        // Cada juego de grupos principales, una vez: con el esqueleto que mejor lo nombra.
        let mut sets: Vec<(Vec<usize>, &Candidate, Key)> = Vec::new();
        for candidate in candidates {
            // Un alcano sin grupo no se multiplica (P-51.3.1).
            let groups: Vec<&Characteristic> =
                senior.iter().filter(|group| group.on(self.m, candidate, outside)).collect();
            let carbon = candidate.atoms.iter().all(|atom| self.z(*atom) == 6);
            if !candidate.ring && carbon && groups.is_empty() {
                return Ok(None);
            }
            let centers: Vec<usize> = match groups.is_empty() {
                true => candidate.atoms.clone(),
                false => groups.iter().map(|group| group.center).collect(),
            };
            for frame in self.numbered(candidate, extra) {
                let Ok((key, _)) = self.with_groups(&frame, &groups, outside) else { continue };
                match sets.iter_mut().find(|one| one.0 == centers) {
                    Some(one) if key < one.2 => (one.1, one.2) = (candidate, key),
                    Some(_) => {}
                    None => sets.push((centers.clone(), candidate, key)),
                }
            }
        }
        if sets.len() < 2 {
            return Ok(None);
        }
        // «Oxidanio» colgado de un sencillo y de un doble no son dos veces lo mismo (P-15.3.1).
        let outward = |one: &Candidate| {
            let links = one.atoms.iter().flat_map(|atom| self.links(*atom));
            let mut orders: Vec<i32> =
                links.filter(|(o, _)| !one.atoms.contains(o)).map(|(_, order)| order).collect();
            orders.sort_unstable();
            orders
        };
        let charged = |one: &Candidate| one.atoms.iter().any(|atom| self.charge(*atom) != 0);
        if sets.iter().any(|one| charged(one.1) && outward(one.1) != outward(sets[0].1)) {
            return Ok(None);
        }
        let units: Vec<Unit> = sets
            .iter()
            .map(|(_, candidate, _)| {
                let groups: Vec<&Characteristic> =
                    senior.iter().filter(|group| group.on(self.m, candidate, outside)).collect();
                let mut atoms = candidate.atoms.clone();
                atoms.extend(groups.iter().flat_map(|group| group.atoms.iter().copied()));
                atoms.sort_unstable();
                atoms.dedup();
                let nitrogens = groups
                    .first()
                    .map_or(0, |group| group.atoms.iter().filter(|atom| self.z(**atom) == 7).count());
                let make = move || {
                    let named = self.numbered(candidate, extra).into_iter();
                    let named = named.map(|frame| self.with_groups(&frame, &groups, outside));
                    let (_, piece) = named
                        .collect::<Named<Vec<_>>>()?
                        .into_iter()
                        .min_by(|one, two| one.0.cmp(&two.0))
                        .ok_or(LOST)?;
                    Ok(piece)
                };
                // «Bis(silano)», porque «disilano» es otra cosa (P-15.3.2.3).
                let simple = candidate.ring || self.z(candidate.atoms[0]) == 6;
                Unit { atoms, nitrogens, simple, make: Box::new(make) }
            })
            .collect();
        self.multiplied(&units)
    }

    /// Los conjuntos de anillos iguales, como candidatos.
    fn extras(&self) -> Vec<(Candidate, Vec<Frame>)> {
        let mut out = Vec::new();
        for row in self.all_rows() {
            let frames = self.assembly_frames(&row);
            if !frames.is_empty() {
                let mut atoms: Vec<usize> =
                    row.systems.iter().flat_map(|one| self.system_atoms(*one).iter().copied()).collect();
                atoms.sort_unstable();
                out.push((
                    Candidate {
                        atoms,
                        ring: true,
                        rings: row.systems.len() * self.ring_count(row.systems[0]),
                    },
                    frames,
                ));
            }
        }
        out
    }

    fn numbered(&self, one: &Candidate, extra: &[(Candidate, Vec<Frame>)]) -> Vec<Frame> {
        if !one.ring {
            return chain_frames(self.m, &one.atoms);
        }
        if let Some((_, frames)) = extra.iter().find(|(both, _)| both.atoms == one.atoms) {
            return frames.clone();
        }
        // Un anillo que es la mitad de un bifenilo se nombra con la otra mitad (P-28.2).
        let inside = |both: &Candidate| one.atoms.iter().all(|atom| both.atoms.contains(atom));
        let wholes: Vec<&(Candidate, Vec<Frame>)> = extra.iter().filter(|(both, _)| inside(both)).collect();
        let most = wholes.iter().map(|(both, _)| both.rings).max();
        if most.is_some() {
            let longest = wholes.iter().filter(|(both, _)| Some(both.rings) == most);
            return longest.flat_map(|(_, frames)| frames.iter().cloned()).collect();
        }
        self.system_of(one.atoms[0]).map(|system| self.system_frames(system).to_vec()).unwrap_or_default()
    }

    /// Con dos grupos en la misma posición, cuál es el primero lo deciden los localizadores de sus
    /// nitrógenos, y no el orden en que se dibujaron (P-66.1.1.3.1.2).
    fn with_groups(&self, frame: &Frame, groups: &[&Characteristic], outside: bool) -> Named<(Key, Piece)> {
        let mut orders = vec![groups.to_vec()];
        // Dos en el mismo átomo del esqueleto: cuál es el N y cuál el N' se decide probando.
        let place = |one: &Characteristic| one.hangs.iter().copied().find(|atom| frame.has(*atom));
        let twins = |one: &Characteristic, two: &Characteristic| {
            place(one).is_some()
                && place(one) == place(two)
                && (one.atoms.len() > 1 || self.z(one.center) == 7)
        };
        for index in 1..groups.len() {
            for other in 0..index {
                if twins(groups[other], groups[index]) && orders.len() < 64 {
                    let swapped = orders.iter().map(|order| {
                        let mut order = order.clone();
                        order.swap(other, index);
                        order
                    });
                    orders.extend(swapped.collect::<Vec<_>>());
                }
            }
        }
        let named = orders.iter().map(|order| self.with_order(frame, order, outside));
        let named = named.collect::<Named<Vec<_>>>()?;
        named.into_iter().min_by(|one, two| one.0.cmp(&two.0)).ok_or(LOST)
    }

    fn with_order(&self, frame: &Frame, groups: &[&Characteristic], outside: bool) -> Named<(Key, Piece)> {
        // Los centros del esqueleto los escribe él mismo; aquí, lo que cuelga.
        let hanging: Vec<&Characteristic> =
            groups.iter().copied().filter(|group| !group.function.is_center()).collect();
        let groups = &hanging[..];
        let Some(first) = groups.first() else { return self.best(vec![(frame.clone(), Tail::none())]) };
        if let (Function::SkeletalOxide, [oxygen]) = (first.function, &first.atoms[..]) {
            return self.with_oxide(frame, first.center, *oxygen);
        }
        let (tail, alkyls, halide) = self.ending(frame, groups, first.function, outside)?;
        let places = tail.at.clone();
        let (mut key, mut piece) = self.best(vec![(frame.clone(), tail)])?;
        if let Some(halide) = halide {
            if halide.contains(' ') && !piece.parts.is_empty() {
                return Err(Fail::Unsupported("un haluro de acilo con dos halógenos distintos"));
            }
            piece.text = format!("{} {halide}", piece.text);
        }
        if matches!(first.function, Function::AmineOxide | Function::ImineOxide) {
            piece.text = format!("{} N-oxide", piece.text);
        }
        if first.function == Function::NitrileOxide {
            if groups.len() > 1 {
                return Err(LOST);
            }
            let class = match first.atoms.last().map(|x| self.z(*x)) {
                Some(8) => "oxide",
                Some(16) => "sulfide",
                Some(34) => "selenide",
                _ => return Err(LOST),
            };
            piece.text = format!("{} {class}", piece.text);
        }
        if !alkyls.is_empty() {
            // «Propanodioato de etilo y metilo»: cambiarlos de sitio da lo mismo.
            let even = piece.parts.is_empty()
                && groups.len() == 2
                && (!frame.ring || self.same_kind(frame, &places));
            let several = alkyls.len() > 1 && affixes::needs_letter(&first.swap);
            piece = if (even || several) && first.function == Function::Ester {
                self.spelled(piece, alkyls)
            } else {
                self.with_alkyls(piece, alkyls)
            };
        }
        key.text.clone_from(&piece.text);
        Ok((key, piece))
    }

    /// «Piridina 1-óxido»: el hidruro neutro, y la clase detrás con la posición de su nitrógeno.
    fn with_oxide(&self, frame: &Frame, n: usize, oxygen: usize) -> Named<(Key, Piece)> {
        let claims = Claims {
            atoms: vec![(oxygen, Told::charged(8, -1))],
            bonds: vec![(n, oxygen, Order::Of(1))],
            ..Claims::default()
        };
        let tail = Tail { quiet: vec![n], skip: vec![(n, oxygen)], claims, ..Tail::none() };
        let (mut key, mut piece) = self.best(vec![(frame.clone(), tail)])?;
        let at = frame.label(n).cloned().unwrap_or_default();
        // «Difenildiaceno óxido»: con los dos lados iguales da lo mismo cuál lo lleva (P-68.3.1.3.3.1).
        let even = !frame.ring
            && frame.atoms.len() == 2
            && matches!(&piece.parts[..], [one, two] if one.1.text == two.1.text);
        piece.text =
            if even { format!("{} oxide", piece.text) } else { format!("{} {at}-oxide", piece.text) };
        key.oxide(at, &piece.text);
        Ok((key, piece))
    }

    /// Los alcoholes de un éster, delante y separados: «etil metil …».
    fn with_alkyls(&self, mut piece: Piece, alkyls: Alkyls) -> Piece {
        let mut alkyls = alkyls;
        let same = alkyls.windows(2).all(|pair| pair[0].1.text == pair[1].1.text);
        let front = if same {
            alike(&alkyls[0].1, alkyls.len())
        } else {
            alkyls.sort_by_key(|(at, one)| (super::words::alphabetical(&one.text), at.clone()));
            // «1,1-dietil 3-metil»: los iguales van juntos.
            let written = alkyls.chunk_by(|one, two| one.1.text == two.1.text).map(|same| {
                let (one, count) = (&same[0].1, same.len());
                let inside = if one.compound {
                    super::words::enclosed(&one.text, one.depth)
                } else {
                    one.text.clone()
                };
                let times = match one.compound && one.is_substituted() {
                    true => super::words::times_complex(count),
                    false => super::words::times(count),
                };
                let times =
                    if count > 1 && inside.starts_with("tert-") { format!("{times}-") } else { times };
                let at: Vec<Label> = same.iter().map(|(at, _)| at.clone()).collect();
                format!("{}-{times}{inside}", super::words::listed(&at))
            });
            written.collect::<Vec<_>>().join(" ")
        };
        piece.text = format!("{front} {}", piece.text);
        piece.parts.extend(alkyls);
        piece
    }

    /// La terminación de estos grupos sobre este esqueleto.
    fn ending(
        &self,
        frame: &Frame,
        groups: &[&Characteristic],
        function: Function,
        outside: bool,
    ) -> Named<(Tail, Alkyls, Option<String>)> {
        let swap = groups[0].swap;
        let Words { inner, outer, benzene: on_benzene } = words(function, &swap);
        let within = groups[0].inside && !frame.ring && !outside && frame.has(groups[0].center);
        let double = matches!(
            function,
            Function::Ketone
                | Function::Imine
                | Function::ImineOxide
                | Function::Iminium
                | Function::Iminide
                | Function::Iminyl
        );
        let acylic = matches!(function, Function::Acylium | Function::AcylRadical);
        // Los de la amida y el nitrilo, que tienen su propio átomo entre el esqueleto y el nitrógeno.
        let nitrilic = matches!(function, Function::Nitrilium | Function::NitrileOxide);
        let mut tail = Tail {
            on_benzene,
            locate: match (within, function.class().number) {
                (true, _) => Locate::Never,
                // «Ciclohexanocarboxílico», «bencenosulfónico».
                _ if acylic || nitrilic || function.is_amidic() => Locate::Needed,
                (_, 4 | 7..=15) if !lone_atom(function) => Locate::Needed,
                _ if frame.is_benzene() => Locate::Needed,
                _ => Locate::Always,
            },
            word: if within { inner } else { outer },
            pulls: double,
            cites: true,
            ..Tail::none()
        };
        let mut alkyls: Alkyls = Vec::new();
        let mut halides: Vec<String> = Vec::new();
        // Los nitrógenos de dos grupos en la misma posición siguen la cuenta de primas (P-66.4.1.4.2).
        let mut count: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
        for group in groups {
            let center = group.center;
            let place = if within {
                center
            } else {
                let place = group.hangs.iter().copied().find(|atom| frame.has(*atom)).ok_or(LOST)?;
                tail.skip.push((place, center));
                let order = self.links(place).iter().find(|(o, _)| *o == center).map_or(1, |(_, o)| *o);
                debug_assert!(double == (order == 2));
                tail.claims.bonds.push((place, center, Order::Of(if double { 2 } else { 1 })));
                let derived = acylic
                    || function.is_amidic()
                    || !matches!(function.class().number, 14..=20 | 1 | 5 | 6) && !lone_atom(function);
                let told = match (derived, function) {
                    _ if acylic => self.told_ion(center).ok_or(LOST)?.0,
                    (true, _) => self.told_center(&swap),
                    (_, Function::Nitrile | Function::Nitrilium | Function::NitrileOxide) => Told::new(6),
                    (_, Function::Aminylidene) => Told { open: true, ..Told::new(7).valence(1) },
                    // La palabra dice su carga y que le quedan dos enlaces.
                    (_, Function::Aminide | Function::Iminide) => Told::charged(7, -1),
                    (_, Function::Aminyl | Function::Iminyl) => {
                        Told { open: true, ..Told::new(7).valence(2) }
                    }
                    (_, Function::Aminylium) => Told { open: true, ..Told::charged(7, 1).valence(2) },
                    _ => Told::charged(self.z(center), self.charge(center)),
                };
                tail.claims.atoms.push((center, told));
                // El nitrógeno de un «-aminio» no tiene número, y su letra va sin él (P-93.2.1, P-93.2.2):
                // «(R)-N-etil-N-metil-N-propilanilinio». Con otros centros no se sabría de cuál es.
                let only = self.z(center) == 7 && self.letters.len() == 1;
                if (derived || only) && self.letters.contains_key(&Site::Atom(center)) {
                    tail.claims.sites.push(Site::Atom(center));
                }
                if self.ring(place) && self.z(place) == 7 {
                    tail.pulls = true;
                }
                place
            };
            if acylic && within {
                tail.quiet.push(center);
            }
            tail.at.push(place);
            let own = self.members(group, within, &mut tail)?;
            let label = frame.label(place).cloned().unwrap_or_default();
            match function {
                Function::Ester => {
                    let bridge = *own.closing.last().ok_or(LOST)?;
                    let before = if own.closing.len() > 1 { own.closing[0] } else { center };
                    let (far, _) = *self.others(bridge, before).first().ok_or(LOST)?;
                    alkyls.push((label, self.branch(bridge, far, false)?));
                }
                Function::AcylHalide => {
                    let word = own.halide.ok_or(LOST)?;
                    halides.push(word);
                }
                Function::Amine
                | Function::AmineOxide
                | Function::ImineOxide
                | Function::Aminium
                | Function::Imine
                | Function::Iminium
                | Function::Aminide
                | Function::Iminide
                | Function::Aminyl
                | Function::Iminyl
                | Function::Aminylidene
                | Function::Aminylium => {
                    tail.skip.push((center, place));
                    tail.nitrogens.push(Nitrogen { atom: center, at: place, primes: 0 });
                }
                _ => {}
            }
            let nitrogens = own.nitrogens;
            let before = count.entry(place).or_default();
            for (index, atom) in nitrogens.iter().enumerate() {
                tail.nitrogens.push(Nitrogen { atom: *atom, at: place, primes: *before + index });
            }
            *before += nitrogens.len();
        }
        if function == Function::Ester && affixes::needs_letter(&swap) {
            let letter = affixes::letter(swap.single);
            alkyls = match &alkyls[..] {
                [(at, one)] => vec![(at.clone(), self.lettered(one, letter))],
                all if all.windows(2).all(|pair| pair[0].1.text == pair[1].1.text) => {
                    all.iter().map(|(_, one)| (Label::lettered(letter), one.clone())).collect()
                }
                // «O1-etil O3-metil».
                all => all
                    .iter()
                    .map(|(at, one)| (Label::default(), self.lettered(one, &format!("{letter}{at}"))))
                    .collect(),
            };
        }
        halides.sort();
        // «Bromuro cloruro de butanodioílo», si da igual cuál va dónde (P-65.5.1).
        let halide = match halides.chunk_by(|one, two| one == two).collect::<Vec<_>>()[..] {
            [] => None,
            [same] => Some(format!("{}{}", super::words::times(same.len()), same[0])),
            [one, two] if halides.len() == 2 && (!frame.ring || self.same_kind(frame, &tail.at)) => {
                Some(format!("{} {}", one[0], two[0]))
            }
            _ => return Err(Fail::Unsupported("un haluro de acilo con dos halógenos distintos")),
        };
        Ok((tail, alkyls, halide))
    }

    /// Los átomos de un grupo alrededor de su centro, apuntados en la terminación: los dobles, y lo que
    /// ocupa el sitio del «–OH».
    fn members(&self, group: &Characteristic, within: bool, tail: &mut Tail) -> Named<Members> {
        let (center, mut own) = (group.center, Members::default());
        match group.function {
            Function::Nitrile => {
                let n = group.atoms[1];
                tail.skip.push((center, n));
                tail.claims.bonds.push((center, n, Order::Of(3)));
                tail.claims.atoms.push((n, Told::new(7)));
                return Ok(own);
            }
            // El nitrógeno cargado puede llevar algo: «N-metilacetonitrilio».
            Function::Nitrilium | Function::NitrileOxide => {
                let n = group.atoms[1];
                tail.skip.extend([(center, n), (n, center)]);
                tail.claims.bonds.push((center, n, Order::Of(3)));
                tail.claims.atoms.push((n, Told::charged(7, 1)));
                match group.atoms.get(2) {
                    Some(x) => {
                        tail.skip.push((n, *x));
                        tail.claims.bonds.push((n, *x, Order::Of(1)));
                        tail.claims.atoms.push((*x, Told::charged(self.z(*x), -1)));
                    }
                    None => own.nitrogens = vec![n],
                }
                return Ok(own);
            }
            Function::Diazonium => {
                let n = group.atoms[1];
                tail.skip.push((center, n));
                tail.claims.bonds.push((center, n, Order::Of(3)));
                tail.claims.atoms.push((n, Told::new(7)));
                return Ok(own);
            }
            Function::Peroxol | Function::Peroxolate => {
                let far = group.atoms[1];
                let charge = if group.function == Function::Peroxol { 0 } else { -1 };
                tail.skip.push((center, far));
                tail.claims.bonds.push((center, far, Order::Of(1)));
                tail.claims.atoms.push((far, Told::charged(self.z(far), charge)));
                return Ok(own);
            }
            Function::AmineOxide | Function::ImineOxide => {
                let oxygen = group.atoms[1];
                tail.skip.extend([(center, oxygen), (oxygen, center)]);
                tail.claims.bonds.push((center, oxygen, Order::Of(1)));
                tail.claims.atoms.push((oxygen, Told::charged(8, -1)));
                return Ok(own);
            }
            _ if group.atoms.len() == 1 => return Ok(own),
            _ => {}
        }
        let doubles = self.doubles_of(center).ok_or(LOST)?;
        let imino = self.claim_doubles(center, &doubles, &mut tail.claims);
        for (_, x, far) in &doubles {
            tail.skip.extend([(center, *x), (*x, center)]);
            tail.skip.extend(far.iter().flat_map(|far| [(*x, *far), (*far, *x)]));
            if !within {
                let bond = self.m.bond_between(center, *x).map(Site::Bond);
                tail.claims.sites.extend(bond.filter(|site| self.letters.contains_key(site)));
            }
        }
        let inside = 1 + doubles.len() + doubles.iter().filter(|(_, _, far)| far.is_some()).count();
        let closing = &group.atoms[inside..];
        let Some(first) = closing.first().copied() else { return Ok(own) };
        tail.skip.push((center, first));
        if group.function == Function::AcylHalide {
            let (word, claims) = self.halide(center, first)?;
            tail.claims.atoms.extend(claims.atoms);
            tail.claims.bonds.extend(claims.bonds);
            own.halide = Some(word);
            own.nitrogens = imino;
            return Ok(own);
        }
        let mut before = center;
        let nitrogenous =
            matches!(group.function, Function::Amide | Function::Hydrazide) || group.function.is_amidic();
        for atom in closing {
            tail.skip.extend([(before, *atom), (*atom, before)]);
            tail.claims.bonds.push((before, *atom, Order::Of(1)));
            let z = match group.swap.single {
                _ if nitrogenous => 7,
                Joined::Oxygen | Joined::Peroxy => 8,
                Joined::Sulfur => 16,
                Joined::Selenium => 34,
                Joined::Tellurium => 52,
            };
            let last = Some(atom) == closing.last();
            let charge = if last && group.function == Function::Carboxylate { -1 } else { 0 };
            let told = match group.function {
                Function::Amidium => Told::charged(7, 1),
                Function::Amidylium => Told { open: true, ..Told::charged(7, 1).valence(2) },
                Function::Amidyl => Told { open: true, ..Told::new(7).valence(2) },
                Function::Amidylidene => Told { open: true, ..Told::new(7).valence(1) },
                _ => Told::charged(z, charge),
            };
            tail.claims.atoms.push((*atom, told));
            before = *atom;
        }
        // N el de la amida, N' el siguiente; los de los dobles, detrás (P-66.4.2.1).
        own.nitrogens = if nitrogenous { [closing, &imino].concat() } else { imino };
        own.closing = closing.to_vec();
        Ok(own)
    }

    /// «Chloride», «azide», «cyanide»: la palabra de clase de un haluro o de lo que hace de él, con lo
    /// que cuenta.
    pub(super) fn halide(&self, center: usize, one: usize) -> Named<(String, Claims)> {
        let piece = self.branch(center, one, false)?;
        let word = match piece.text.as_str() {
            "fluoro" => "fluoride",
            "chloro" => "chloride",
            "bromo" => "bromide",
            "iodo" => "iodide",
            "cyano" => "cyanide",
            "cyanato" => "cyanate",
            "azido" => "azide",
            "isocyano" => "isocyanide",
            "isocyanato" => "isocyanate",
            "isothiocyanato" => "isothiocyanate",
            "isoselenocyanato" => "isoselenocyanate",
            _ => return Err(LOST),
        };
        Ok((word.into(), piece.claims.clone()))
    }

    /// «S-metil», para el alcohol de un tioéster.
    fn lettered(&self, one: &Piece, letter: &str) -> std::rc::Rc<Piece> {
        let inside =
            if one.compound { super::words::enclosed(&one.text, one.depth) } else { one.text.clone() };
        std::rc::Rc::new(Piece { text: format!("{letter}-{inside}"), compound: false, ..one.clone() })
    }

    /// Los que no cuelgan de ningún esqueleto: ureas, guanidinas, carbamatos, carbonatos, anhídridos.
    fn functional(&self, senior: &[Characteristic]) -> Named<(Piece, Decision)> {
        type Rank = (usize, Vec<Label>, String);
        let mut best: Option<(Rank, Piece, Decision)> = None;
        let mut failed = LOST;
        // Entre oxoácidos manda su orden (P-42.3 a P-42.5), y sólo entonces lo que lleven puesto.
        let orders = senior.iter().filter(|one| one.function.is_oxoacid());
        let orders: Vec<_> = orders.map(|one| (acid_order(self.m, one), one)).collect();
        let first = orders.iter().map(|one| &one.0).min();
        let senior: Vec<Characteristic> = match first {
            Some(first) => orders.iter().filter(|one| one.0 == *first).map(|one| one.1.clone()).collect(),
            None => senior.to_vec(),
        };
        for group in &senior {
            let named = if group.function == Function::Anhydride {
                self.anhydride(group).map(|piece| vec![(Vec::new(), piece)])
            } else if group.function.is_oxoacid() {
                self.oxoacid(group).map(|piece| vec![(Vec::new(), piece)])
            } else if matches!(group.function, Function::Cyanamide | Function::CyanicEster) {
                self.cyanic(group).map(|piece| vec![(Vec::new(), piece)])
            } else {
                self.carbonic(group)
            };
            match named {
                Err(Fail::Limit) => return Err(Fail::Limit),
                Err(why) => failed = why,
                Ok(options) => {
                    for (cited, piece) in options {
                        // Con más sustituyentes, menos queda por decir dentro de cada uno (P-45.2.1).
                        let key = (usize::MAX - piece.parts.len(), cited, piece.text.clone());
                        if best.as_ref().is_none_or(|(old, _, _)| key < *old) {
                            let decision = Decision {
                                function: Some(group.function),
                                centers: vec![group.center],
                                parent: group.atoms.clone(),
                                method: Method::FunctionalParent,
                                stages: Vec::new(),
                                rivals: Vec::new(),
                            };
                            best = Some((key, piece, decision));
                        }
                    }
                }
            }
        }
        let (_, piece, decision) = best.ok_or(failed)?;
        // «[Azanodiilbis(metileno)]bis(ácido fosfónico)», «N,N''-metilenodiurea».
        let units: Vec<Unit> = senior
            .iter()
            .filter(|group| group.function.is_oxoacid() || group.function.is_carbonic())
            .filter(|group| !matches!(group.function, Function::Cyanamide | Function::CyanicEster))
            .map(|group| {
                let make = move || {
                    if group.function.is_oxoacid() {
                        return self.oxoacid(group);
                    }
                    let options = self.carbonic(group)?.into_iter();
                    let options = options.map(|(cited, piece)| ((cited, piece.text.clone()), piece));
                    options.min_by(|one, two| one.0.cmp(&two.0)).map(|one| one.1).ok_or(LOST)
                };
                let nitrogens = group.atoms.iter().filter(|atom| self.z(**atom) == 7).count();
                let simple = !group.function.is_oxoacid();
                Unit { atoms: group.atoms.clone(), nitrogens, simple, make: Box::new(make) }
            })
            .collect();
        match self.multiplied(&units)? {
            Some(whole) => Ok((whole, decision)),
            None => Ok((piece, decision)),
        }
    }

    /// «Acético propanoico anhídrido», con el calcógeno que une los dos lados (P-65.7).
    fn anhydride(&self, group: &Characteristic) -> Named<Piece> {
        let c = group.center;
        let inside = 1 + self.doubles_of(c).ok_or(LOST)?.len();
        let bridge = &group.atoms[inside..];
        let (one, last) = (*bridge.first().ok_or(LOST)?, *bridge.last().ok_or(LOST)?);
        let before = if bridge.len() > 1 { one } else { c };
        let (far, _) = *self.others(last, before).first().ok_or(LOST)?;
        let mut sides = [self.acyl(one, c, Ending::Acid, &[])?, self.acyl(last, far, Ending::Acid, &[])?];
        sides.sort_by_key(|side| super::words::alphabetical(&side.text));
        // «Etanotioico O-ácido»: aquí el calcógeno ya lo dice la clase.
        let word = |side: &Piece| match side.text.rsplit_once(' ') {
            Some((front, end)) if end.ends_with("acid") => front.to_owned(),
            _ => side.text.clone(),
        };
        let z = self.z(one);
        let class = match (z, bridge.len()) {
            (8, 1) => "anhydride",
            (16, 1) => "thioanhydride",
            (34, 1) => "selenoanhydride",
            (52, 1) => "telluroanhydride",
            (8, 2) => "peroxyanhydride",
            (16, 2) => "dithioperoxyanhydride",
            (34, 2) => "diselenoperoxyanhydride",
            _ => return Err(LOST),
        };
        let (first, second) = (word(&sides[0]), word(&sides[1]));
        // Si es simétrico se dice una vez, también sustituido: «anhídrido cloroacético» (P-65.7.1).
        let text = match first == second {
            true => format!("{first} {class}"),
            false => format!("{first} {second} {class}"),
        };
        let mut claims = Claims::default();
        claims.atoms.extend(bridge.iter().map(|atom| (*atom, Told::new(z))));
        if bridge.len() > 1 {
            claims.bonds.push((one, last, Order::Of(1)));
        }
        let whole = self.plain(text, claims);
        let parts = sides.into_iter().map(|side| (Label::default(), std::rc::Rc::new(side))).collect();
        Ok(Piece { parts, ..whole })
    }

    /// «Dietilcianamida», «tiocianato de propan-2-ilo».
    fn cyanic(&self, group: &Characteristic) -> Named<Piece> {
        let [c, n, one] = group.atoms[..] else { return Err(LOST) };
        let z = self.z(one);
        let claims = Claims {
            atoms: vec![(c, Told::new(6)), (n, Told::new(7)), (one, Told::new(z))],
            bonds: vec![(c, n, Order::Of(3)), (c, one, Order::Of(1))],
            ..Claims::default()
        };
        if [c, n, one].iter().any(|atom| self.m.atom(*atom).isotope.is_some()) {
            return Err(Fail::Unsupported("un isótopo en un cianato"));
        }
        let far = self.others(one, c);
        let pieces = far.iter().map(|(far, _)| self.branch(one, *far, false)).collect::<Named<Vec<_>>>()?;
        if group.function == Function::Cyanamide {
            return Ok(self.before(pieces, "cyanamide", claims));
        }
        let word = match z {
            16 => "thiocyanate",
            34 => "selenocyanate",
            52 => "tellurocyanate",
            _ => "cyanate",
        };
        let alkyls = pieces.into_iter().map(|one| (Label::default(), one)).collect();
        Ok(self.with_alkyls(self.plain(word, claims), alkyls))
    }

    /// El ácido carbónico y lo que sale de él: el progenitor es su carbono, y lo que no es oxígeno se
    /// dice con infijos (P-65.2.1). Las amidas son la urea y la guanidina (P-66.1.6, P-66.4.1.2).
    fn carbonic(&self, group: &Characteristic) -> Named<Vec<(Vec<Label>, Piece)>> {
        let c = group.center;
        let mut claims = Claims { atoms: vec![(c, Told::new(6))], ..Claims::default() };
        let uronium = group.function == Function::Uronium;
        let onium = group.function == Function::Guanidinium || uronium;
        let doubles = match onium {
            true => vec![(Doubled::Imido, group.atoms[1], None)],
            false => self.doubles_of(c).ok_or(LOST)?,
        };
        let double = doubles.first().ok_or(LOST)?.0;
        let imino = match onium {
            true => {
                claims.atoms.push((group.atoms[1], Told::charged(7, 1)));
                claims.bonds.push((c, group.atoms[1], Order::Of(2)));
                vec![group.atoms[1]]
            }
            false => self.claim_doubles(c, &doubles, &mut claims),
        };
        for (_, x, _) in &doubles {
            let bond = self.m.bond_between(c, *x).map(Site::Bond);
            claims.sites.extend(bond.filter(|site| self.letters.contains_key(site)));
        }
        let (mut amines, mut halides, mut singles) = (Vec::new(), Vec::new(), Vec::new());
        let mut alkyls: Alkyls = Vec::new();
        let mut acids: Vec<Joined> = Vec::new();
        for (atom, _) in self.links(c).into_iter().filter(|(_, order)| *order == 1) {
            match closed_by(self.m, atom, c) {
                Some((Function::Amide | Function::Hydrazide, _, _)) => {
                    claims.atoms.push((atom, Told::new(7)));
                    claims.bonds.push((c, atom, Order::Of(1)));
                    amines.push(atom);
                }
                Some((Function::Acid | Function::Ester, joined, _)) if joined != Joined::Peroxy => {
                    let z = match joined {
                        Joined::Sulfur => 16,
                        Joined::Selenium => 34,
                        Joined::Tellurium => 52,
                        _ => 8,
                    };
                    claims.atoms.push((atom, Told::new(z)));
                    claims.bonds.push((c, atom, Order::Of(1)));
                    singles.push(joined);
                    match self.others(atom, c)[..] {
                        [(far, _)] => {
                            let at = Label::lettered(affixes::letter(joined));
                            alkyls.push((at, self.branch(atom, far, false)?));
                        }
                        _ => acids.push(joined),
                    }
                }
                _ => {
                    let (word, more) = self.halide(c, atom)?;
                    claims.atoms.extend(more.atoms);
                    claims.bonds.extend(more.bonds);
                    halides.push(word);
                }
            }
        }
        // La letra sólo hace falta si hay calcógenos distintos donde elegir.
        let own = affixes::chalcogen(double);
        let all: std::collections::BTreeSet<&str> =
            singles.iter().map(|one| affixes::letter(*one)).chain(own).collect();
        // La letra del ácido, sólo si el hidrógeno puede estar en otro: en el doble (P-65.1.5.1).
        let lettered = all.len() > 1;
        let acid_lettered = lettered && own.is_some();
        if !lettered && !uronium {
            alkyls.iter_mut().for_each(|(at, _)| *at = Label::default());
        }
        halides.sort_by_key(|word| (word.len() < 7 || word.starts_with("iso"), word.clone()));
        let acidic = !singles.is_empty();
        // Un haluro se queda de clase si no hay ácido ni éster, y los demás son infijos.
        let kept: Vec<String> = if acidic { Vec::new() } else { halides.clone() };
        let mixed = kept.iter().any(|one| one == "cyanide" || one == "azide")
            && kept.len() == 2
            && kept[0] != kept[1];
        let (kept, inside): (Vec<String>, Vec<String>) = if acidic {
            (kept, halides)
        } else if mixed {
            kept.into_iter().partition(|one| one != "cyanide" && one != "azide")
        } else {
            (kept, Vec::new())
        };
        let mut all = affixes::of(double, &singles).collect::<Vec<_>>();
        for one in &inside {
            all.push(infix(one).ok_or(LOST)?);
        }
        let stem = if amines.is_empty() { "carbon" } else { "carbam" };
        let body = affixes::infixes(all.into_iter());
        let build = |end: &str| match body.is_empty() {
            true => format!("{stem}{end}"),
            false => affixes::open(stem, &affixes::close(&body, end)),
        };
        let word = match (group.function, double) {
            (Function::Urea, Doubled::Oxygen) => "urea".into(),
            (Function::Urea, _) => format!("{}urea", affixes::infixes(affixes::of(double, &[]))),
            (Function::Guanidine, _) => "guanidine".into(),
            (Function::Guanidinium, _) => "guanidinium".into(),
            (Function::Uronium, _) => match group.swap.single {
                Joined::Sulfur => "thiouronium".into(),
                Joined::Selenium => "selenouronium".into(),
                Joined::Tellurium => "tellurouronium".into(),
                _ => "uronium".into(),
            },
            (Function::CarbonicHalide, _) => {
                build(if body.is_empty() && amines.is_empty() { "yl" } else { "oyl" })
            }
            (_, _) if alkyls.is_empty() => {
                let end = if acid_lettered {
                    format!("ic {}-acid", affixes::acid_letters(&acids))
                } else {
                    "ic acid".into()
                };
                build(&end)
            }
            _ if acids.is_empty() => build("ate"),
            _ if lettered => format!("{}-hydrogen {}", affixes::letter(acids[0]), build("ate")),
            _ => format!("hydrogen {}", build("ate")),
        };
        // El carbono no tiene posición: su isótopo va pegado a la palabra, «(14C)urea».
        let seen = self.m.atom(c);
        let word = match seen.isotope.filter(|mass| *mass != 0) {
            Some(mass) => {
                claims
                    .atoms
                    .iter_mut()
                    .filter(|(a, _)| *a == c)
                    .for_each(|(_, told)| told.isotope = Some(mass));
                format!("({mass}{}){word}", seen.element)
            }
            None => word,
        };
        let all = [&amines[..], &imino].concat();
        let mut orders = vec![all.clone()];
        if let (true, [a], [n]) = (uronium, &amines[..], &imino[..]) {
            orders.push(vec![*n, *a]);
        }
        if let ([a, b], far) = (&amines[..], &imino[..]) {
            orders.push([&[*b, *a], far].concat());
            // La carga del guanidinio es de los tres: el doble puede ir con cualquiera (P-73.1.2.1).
            if let (true, [n]) = (onium, far) {
                orders.extend([vec![*a, *n, *b], vec![*b, *n, *a], vec![*n, *a, *b], vec![*n, *b, *a]]);
            }
        }
        let mut out = Vec::new();
        for order in orders {
            // «N,N'-dimetil-O-feniluronio»: el alcohol va con los demás prefijos.
            let mut parts = if uronium { alkyls.clone() } else { Vec::new() };
            for (primes, n) in order.iter().enumerate() {
                let before = doubles.iter().find(|(_, _, far)| *far == Some(*n)).map_or(c, |(_, x, _)| *x);
                for (far, _) in self.others(*n, before) {
                    parts.push((Label::nitrogen(None, primes), self.branch(*n, far, false)?));
                }
            }
            // Un solo nitrógeno, un solo sustituyente en una urea, o todo ocupado por lo mismo: no hay
            // otro isómero (P-14.3.4).
            let same =
                parts.windows(2).all(|pair: &[(Label, std::rc::Rc<Piece>)]| pair[0].1.text == pair[1].1.text);
            let full = same && order.iter().all(|n| self.hydrogens(*n) == 0);
            let one = parts.len() < 2 && matches!(group.function, Function::Urea | Function::Guanidinium);
            let shown = uronium || !(order.len() == 1 || one || (full && parts.len() > 2));
            let (cited, piece) = self.located(parts, &word, claims.clone(), shown);
            let mut piece = self.with_letters(piece);
            if !alkyls.is_empty() && !uronium {
                piece = self.spelled(piece, alkyls.clone());
            }
            if let Some(first) = kept.first() {
                let words = match kept.iter().all(|one| one == first) {
                    true => format!("{}{first}", super::words::times(kept.len())),
                    false => kept.join(" "),
                };
                piece.text = format!("{} {words}", piece.text);
            }
            out.push((cited, piece));
        }
        Ok(out)
    }

    /// Los alcoholes de un carbonato, un carbamato o un fosfato: no hay posiciones que decir. Lo que
    /// puede haber es la letra de su átomo: «O,S-dimetil».
    pub(super) fn spelled(&self, mut piece: Piece, mut alkyls: Alkyls) -> Piece {
        alkyls.sort_by_key(|(at, one)| (super::words::alphabetical(&one.text), at.clone()));
        let lettered = alkyls.iter().any(|(at, _)| at.is_letter() && *at != Label::default());
        if alkyls.windows(2).any(|pair| pair[0].1.text != pair[1].1.text) || lettered {
            // Lo que lleva su propio paréntesis o su prefijo se encierra; lo demás son palabras.
            let mut words: Vec<(std::rc::Rc<Piece>, Vec<Label>)> = Vec::new();
            for (at, one) in &alkyls {
                match words.last_mut() {
                    Some((same, all)) if same.text == one.text => all.push(at.clone()),
                    _ => words.push((one.clone(), vec![at.clone()])),
                }
            }
            let written = words.into_iter().map(|(one, labels)| {
                let count = labels.len();
                let apart = one.compound && (count > 1 || lettered);
                let inside =
                    if apart { super::words::enclosed(&one.text, one.depth) } else { one.text.clone() };
                let times = match one.is_substituted() && one.compound {
                    true => super::words::times_complex(count),
                    false => super::words::times(count),
                };
                let at = if lettered { format!("{}-", super::words::listed(&labels)) } else { String::new() };
                let times =
                    if count > 1 && inside.starts_with("tert-") { format!("{times}-") } else { times };
                format!("{at}{times}{inside}")
            });
            piece.text = format!("{} {}", written.collect::<Vec<_>>().join(" "), piece.text);
            piece.parts.extend(alkyls);
            return piece;
        }
        self.with_alkyls(piece, alkyls)
    }
}
