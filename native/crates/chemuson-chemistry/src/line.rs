//! Los alenos y cumulenos de un SMILES.
//!
//! RDKit lee el `@` del carbono central de un aleno y lo tira, y no lo escribe nunca; con las barras
//! de un cumuleno pasa igual. Aquí se mira el texto sólo para eso: en qué orden cuenta los vecinos de
//! cada átomo, qué arrobas lleva y hacia dónde van las barras. La química sigue siendo cosa de RDKit.

use std::collections::BTreeMap;
use std::ops::Range;

use chemuson_document::graph::AUTOMATIC;
use chemuson_document::perception::engine::stereo::{self, Centre, Ligand, Planar};
use chemuson_document::perception::engine::Molecule;
use chemuson_document::{perception, AtomId, Bond, BondStereo, BondStyle, MolGraph};

use crate::chains::{self, Wanted};
use crate::redraw::set_wedge;

/// Quién está al lado de un átomo, en el orden en que un SMILES lo cuenta.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Near {
    Atom(usize),
    Hydrogen,
    /// Un cierre de anillo que aún no se sabe con quién.
    Ring(u32),
}

#[derive(Debug)]
struct Token {
    symbol: String,
    /// `@` es `true` y `@@`, `false`.
    turn: Option<bool>,
    near: Vec<Near>,
    place: Range<usize>,
}

impl Token {
    /// Un `[H]` corriente. RDKit no lo deja como átomo si cuelga de otro.
    fn plain_hydrogen(&self, text: &str) -> bool {
        text.get(self.place.clone()) == Some("[H]") && self.near.len() == 1
    }
}

#[derive(Debug)]
struct Line<'a> {
    text: &'a str,
    atoms: Vec<Token>,
    /// `(a, b, sube)`: yendo de a hacia b se sube.
    slopes: Vec<(usize, usize, bool)>,
    /// Los enlaces escritos con `=`.
    doubles: Vec<(usize, usize)>,
}

/// El símbolo, las arrobas y si lleva hidrógenos, de lo que hay entre corchetes.
fn bracket(inner: &str) -> (String, Option<bool>, bool) {
    let rest = inner.trim_start_matches(|c: char| c.is_ascii_digit());
    let mut end = rest.chars().next().map_or(0, char::len_utf8);
    end += rest[end..].chars().take_while(char::is_ascii_lowercase).count();
    let (symbol, tail) = rest.split_at(end);
    let turn = tail.contains('@').then(|| !tail.contains("@@") && !tail.contains("@AL2"));
    (symbol.to_owned(), turn, tail.contains('H'))
}

impl<'a> Line<'a> {
    /// `None` si no se entiende: entonces no se afirma nada de él.
    fn read(text: &'a str) -> Option<Line<'a>> {
        let text = text.split_whitespace().next()?;
        let bytes = text.as_bytes();
        let mut line = Line { text, atoms: Vec::new(), slopes: Vec::new(), doubles: Vec::new() };
        let mut open: BTreeMap<u32, (usize, Option<bool>, bool)> = BTreeMap::new();
        let mut double = false;
        let (mut last, mut stack, mut slope) = (None::<usize>, Vec::new(), None::<bool>);
        let mut i = 0;
        while i < bytes.len() {
            let start = i;
            i += 1;
            match bytes[start] {
                b'/' => slope = Some(true),
                b'\\' => slope = Some(false),
                b'=' => double = true,
                b'-' | b'#' | b'$' | b':' | b'~' | b'>' | b'<' => {}
                b'.' => last = None,
                b'(' => stack.push(last),
                b')' => last = stack.pop()?,
                b'0'..=b'9' | b'%' => {
                    if bytes[start] == b'%' {
                        i += 2;
                    }
                    let digit: u32 = text.get(start..i)?.trim_start_matches('%').parse().ok()?;
                    let here = last?;
                    match open.remove(&digit) {
                        None => {
                            open.insert(digit, (here, slope.take(), std::mem::take(&mut double)));
                            line.atoms[here].near.push(Near::Ring(digit));
                        }
                        Some((other, up, already)) => {
                            if std::mem::take(&mut double) || already {
                                line.doubles.push((other, here));
                            }
                            let marks = &mut line.atoms[other].near;
                            *marks.iter_mut().find(|near| **near == Near::Ring(digit))? = Near::Atom(here);
                            line.atoms[here].near.push(Near::Atom(other));
                            line.slopes.extend(up.map(|up| (other, here, up)));
                            line.slopes.extend(slope.take().map(|up| (here, other, up)));
                        }
                    }
                }
                _ => {
                    let (symbol, turn, hydrogens) = if bytes[start] == b'[' {
                        i = start + text[start..].find(']')? + 1;
                        bracket(text.get(start + 1..i - 1)?)
                    } else {
                        if matches!(text.get(start..start + 2), Some("Cl" | "Br")) {
                            i += 1;
                        }
                        (text.get(start..i)?.to_owned(), None, false)
                    };
                    let here = line.atoms.len();
                    let mut near = Vec::new();
                    if let Some(from) = last {
                        line.atoms[from].near.push(Near::Atom(here));
                        near.push(Near::Atom(from));
                        line.slopes.extend(slope.take().map(|up| (from, here, up)));
                        line.doubles.extend(double.then_some((from, here)));
                    }
                    double = false;
                    near.extend(hydrogens.then_some(Near::Hydrogen));
                    line.atoms.push(Token { symbol, turn, near, place: start..i });
                    last = Some(here);
                }
            }
        }
        (open.is_empty() && stack.is_empty()).then_some(line)
    }

    /// Hacia dónde queda el primer vecino con barra de este extremo.
    fn lean(&self, end: usize, other: usize) -> Option<(usize, bool)> {
        self.slopes.iter().find_map(|(from, to, up)| match (*from == end, *to == end) {
            (true, _) if *to != other => Some((*to, *up)),
            (_, true) if *from != other => Some((*from, !up)),
            _ => None,
        })
    }

    /// El primer ligando de una punta según el orden del texto.
    fn first(&self, end: usize, inner: usize) -> Option<Near> {
        let near = &self.atoms[end].near;
        let mut around: Vec<Near> = near.iter().filter(|near| **near != Near::Atom(inner)).copied().collect();
        if around.len() == 1 {
            // El hidrógeno que no se escribe va detrás del átomo del que se viene. Si se viene de
            // la cadena es el primero, también delante de un cierre de anillo.
            let from = matches!(near[0], Near::Atom(other) if other < end && other != inner);
            around.insert(usize::from(from), Near::Hydrogen);
        }
        around.first().copied()
    }
}

/// Un texto con sus átomos puestos sobre los de una molécula.
struct Mapped<'a, 'm> {
    line: Line<'a>,
    m: &'m Molecule,
    /// Por átomo del texto, el de la molécula. Un `[H]` corriente puede no estar en ella.
    atom: Vec<Option<usize>>,
    back: BTreeMap<usize, usize>,
}

impl<'a, 'm> Mapped<'a, 'm> {
    fn new(line: Line<'a>, m: &'m Molecule, atom: Vec<Option<usize>>) -> Self {
        let back = atom.iter().enumerate().filter_map(|(i, at)| Some(((*at)?, i))).collect();
        Mapped { line, m, atom, back }
    }

    /// Con los átomos en el orden del texto, que es como los deja RDKit, y al final los hidrógenos
    /// que él haya añadido. `None` si no cuadran.
    fn in_order(line: Line<'a>, m: &'m Molecule) -> Option<Self> {
        for merged in [false, true] {
            let mut next = 0;
            let atom: Vec<Option<usize>> = line
                .atoms
                .iter()
                .map(|token| {
                    let skip = merged && token.plain_hydrogen(line.text);
                    next += usize::from(!skip);
                    (!skip).then(|| next - 1)
                })
                .collect();
            let same = |(token, at): (&Token, &Option<usize>)| {
                at.is_none_or(|at| {
                    at < m.atom_count() && m.atom(at).element.eq_ignore_ascii_case(&token.symbol)
                })
            };
            let added = (next..m.atom_count()).all(|at| m.atom(at).element == "H");
            if line.atoms.iter().zip(&atom).all(same) && added {
                return Some(Mapped::new(line, m, atom));
            }
        }
        None
    }

    /// Lo que el texto dice de una cadena, con los átomos de la molécula.
    fn told(&self, chain: &[usize]) -> Option<Planar> {
        let at: Vec<usize> = chain.iter().map(|atom| self.back.get(atom).copied()).collect::<Option<_>>()?;
        let last = at.len() - 1;
        let tips = [(at[0], at[1]), (at[last], at[last - 1])];
        let ligand = |near: Near| match near {
            Near::Atom(other) => self.atom[other].map_or(Ligand::Hydrogen, Ligand::Atom),
            _ => Ligand::Hydrogen,
        };
        if at.len() % 2 == 0 {
            let [one, two] = tips.map(|(end, inner)| self.line.lean(end, inner));
            let ((x, up), (y, also)) = (one?, two?);
            return Some(Planar { ligands: [x, y].map(|a| ligand(Near::Atom(a))), together: up == also });
        }
        // Las puntas y el centro cuentan como un solo tetraedro (a, a', b, b'). En sentido contrario
        // al reloj visto desde a es, a lo largo del eje, ir de a a b como el reloj.
        let turn = self.line.atoms[at[last / 2]].turn?;
        let [one, two] = tips.map(|(end, inner)| self.line.first(end, inner));
        Some(Planar { ligands: [ligand(one?), ligand(two?)], together: turn })
    }

    /// Lo que las barras dicen de un doble enlace corriente.
    fn side(&self, bond: usize) -> Option<Planar> {
        let (a, b) = self.m.ends(bond);
        self.told(&[a, b])
    }

    /// Lo que las arrobas de un átomo corriente dicen de sus cuatro ligandos.
    fn centre(&self, atom: usize) -> Option<Centre> {
        let here = *self.back.get(&atom)?;
        let (token, ligands) = (&self.line.atoms[here], stereo::ligands(self.m, atom)?);
        let mut around: Vec<Ligand> = token
            .near
            .iter()
            .map(|near| match near {
                Near::Atom(other) => self.atom[*other].map_or(Ligand::Hydrogen, Ligand::Atom),
                _ => Ligand::Hydrogen,
            })
            .collect();
        if ligands.contains(&Ligand::LonePair) {
            let from = matches!(token.near.first(), Some(Near::Atom(other)) if *other < here);
            around.insert(usize::from(from), Ligand::LonePair);
        }
        Some(Centre { ligands: around.try_into().ok()?, counterclockwise: token.turn? })
    }

    /// Las cadenas declaradas en el texto.
    fn wanted(&self, chains: &[Vec<usize>]) -> Wanted {
        chains.iter().filter_map(|chain| Some(chains::normal(self.m, chain, &self.told(chain)?))).collect()
    }

    /// Lo que dicen las barras de los dobles enlaces corrientes, para no cambiárselo a ninguno.
    fn double_bonds(&self) -> Vec<Option<(usize, usize, bool)>> {
        let ends = (0..self.m.bond_count()).filter(|bond| self.m.order(*bond) == 2).map(|b| self.m.ends(b));
        ends.map(|(a, b)| {
            let (a, b) = (*self.back.get(&a)?, *self.back.get(&b)?);
            let ((x, up), (y, also)) = (self.line.lean(a, b)?, self.line.lean(b, a)?);
            Some((x, y, up == also))
        })
        .collect()
    }
}

fn atoms_of(graph: &MolGraph, m: &Molecule) -> Vec<Vec<usize>> {
    perception::layout(graph, m).chains.into_iter().map(|chain| chain.atoms).collect()
}

/// Pone en `graph`, que RDKit acaba de dibujar a partir de `text`, la configuración de las cadenas
/// que el texto declara. Las que no declara y el papel parece decir quedan como desconocidas. Devuelve
/// cuántas de las declaradas no se han podido poner.
pub(crate) fn declare(graph: &mut MolGraph, text: &str) -> usize {
    if graph.bonds().filter(|bond| bond.order == 2).nth(1).is_none() {
        return 0;
    }
    let m = perception::structural(graph);
    let chains = atoms_of(graph, &m);
    if chains.is_empty() {
        return 0;
    }
    let Some(mapped) = Line::read(text).and_then(|line| Mapped::in_order(line, &m)) else {
        chains::leave_unknown(graph, &Wanted::new());
        return usize::from(text.contains('@') || text.contains('/') || text.contains('\\'));
    };
    let mut wanted = mapped.wanted(&chains);
    if let Some(all) = chains::impose(graph, &wanted) {
        chains::only_real(&all, &mut wanted);
    }
    let mut lost = 0;
    for (ends, one) in &wanted {
        match chains::impose(graph, &Wanted::from([(*ends, one.clone())])) {
            Some(better) => *graph = better,
            None => lost += 1,
        }
    }
    chains::leave_unknown(graph, &wanted);
    if !wanted.is_empty() {
        lost += dependent_centres(graph, &mapped);
    }
    lost
}

/// Apunta de dónde sale la geometría de los dobles enlaces que RDKit no ha contado: la que declara
/// el texto se queda declarada, y la demás la han puesto las coordenadas, que son del programa. Pasa
/// en los macrociclos conjugados, que RDKit trata como aromáticos. Devuelve cuántos de los declarados
/// no han quedado dibujados como dice el texto.
pub(crate) fn origins(graph: &mut MolGraph, text: &str) -> usize {
    let m = perception::structural(graph);
    let layout = perception::layout(graph, &m);
    let mapped = Line::read(text).and_then(|line| Mapped::in_order(line, &m));
    let mut lost = 0;
    for site in stereo::sites(&m) {
        let Some(at) = site.bond else { continue };
        let Ok(seen) = layout.bonds[at] else {
            // Dibujado de manera que no se lee, el que el texto declara se pierde: se cuenta.
            lost += usize::from(mapped.as_ref().is_some_and(|mapped| mapped.side(at).is_some()));
            continue;
        };
        let Some(mut bond) = graph.bond(m.bond_id(at)).cloned() else { continue };
        let said = mapped.as_ref().and_then(|mapped| mapped.side(at));
        // RDKit puede dibujar al revés el de un macrociclo: su letra sería la del texto, y el papel otra.
        let reversed = said.is_some_and(|said| said.side(said.ligands) != seen.side(said.ligands));
        if (bond.stereo_ez.is_some() || bond.ez_from_drawing) && !reversed {
            continue;
        }
        bond.stereo_ez = None;
        bond.ez_from_drawing = said.is_some_and(|said| said.side(said.ligands) == seen.side(said.ligands));
        if !bond.ez_from_drawing {
            lost += usize::from(said.is_some());
            bond.ez_origin = Some(AUTOMATIC.to_owned());
        }
        graph.put_bond(bond);
    }
    // Al volver a repartir los dobles enlaces de un anillo aromático, el declarado puede haber
    // quedado como sencillo.
    let Some(mapped) = mapped else { return lost };
    let moved = |(a, b): &&(usize, usize)| {
        let bond = mapped.atom[*a].zip(mapped.atom[*b]).and_then(|(a, b)| m.bond_between(a, b));
        let declared = mapped.line.lean(*a, *b).is_some() && mapped.line.lean(*b, *a).is_some();
        declared && bond.is_some_and(|bond| m.order(bond) != 2)
    };
    lost + mapped.line.doubles.iter().filter(moved).count()
}

fn is_centre(site: &stereo::Site) -> bool {
    site.bond.is_none() && site.chain.is_none()
}

/// Los centros que sólo lo son porque hay una cadena con configuración. RDKit, que no la ve, los da
/// por simétricos y les quita la arroba. Devuelve cuántos no se han podido poner.
fn dependent_centres(graph: &mut MolGraph, mapped: &Mapped) -> usize {
    let mut lost = 0;
    for site in perception::assign(graph, mapped.m, 0) {
        let open = site.letter().is_none() && site.status != perception::Status::NotStereogenic;
        if !open || !is_centre(&site.site) {
            continue;
        }
        let atom = site.site.atom;
        let Some(said) = mapped.centre(atom) else { continue };
        let order = said.ligands;
        let here = mapped.m.atom_id(atom);
        let tries: Vec<Bond> = graph
            .bonds_of(here)
            .filter(|bond| {
                bond.order == 1 && bond.style == BondStyle::Plain && bond.stereo == BondStereo::None
            })
            .cloned()
            .collect();
        let found = tries
            .into_iter()
            .flat_map(|bond| [BondStereo::Up, BondStereo::Down].map(|way| (bond.clone(), way)));
        let found = found.map(|(mut bond, way)| {
            set_wedge(&mut bond, Some((here, way)));
            let mut graph = graph.clone();
            graph.put_bond(bond);
            graph
        });
        let right = |graph: &MolGraph| {
            perception::layout(graph, mapped.m).centres[atom]
                .is_ok_and(|seen| seen.hand(&order) == said.hand(&order))
        };
        match found.into_iter().find(right) {
            Some(better) => *graph = better,
            None => lost += 1,
        }
    }
    lost
}

/// El mismo SMILES con la configuración de las cadenas de `graph`, que RDKit no escribe. `order` son
/// los átomos en el orden del texto. Lo que no se pueda decir se queda como estaba, y quien exporta lo
/// ve al releerlo.
pub(crate) fn spell(text: String, graph: &MolGraph, order: &[AtomId]) -> String {
    let mut wanted = chains::declared(graph);
    chains::only_real(graph, &mut wanted);
    if wanted.is_empty() {
        return text;
    }
    let m = perception::structural(graph);
    let index: BTreeMap<AtomId, usize> = (0..m.atom_count()).map(|at| (m.atom_id(at), at)).collect();
    let atom_of: Vec<Option<usize>> = order.iter().map(|id| index.get(id).copied()).collect();
    let chains = atoms_of(graph, &m);
    fn mapped<'t, 'm>(text: &'t str, m: &'m Molecule, atom: &[Option<usize>]) -> Option<Mapped<'t, 'm>> {
        let line = Line::read(text)?;
        (line.atoms.len() == atom.len()).then(|| Mapped::new(line, m, atom.to_vec()))
    }
    let mut text = text;
    for (ends, one) in &wanted {
        let Some(now) = mapped(&text, &m, &atom_of) else { return text };
        let before = (now.wanted(&chains), now.double_bonds());
        let found = proposals(&now, &one.0, &index).into_iter().find(|proposal| {
            mapped(proposal, &m, &atom_of).is_some_and(|new| {
                let mut said = new.wanted(&chains);
                said.remove(ends).as_ref() == Some(one)
                    && before.0.iter().all(|(key, value)| key == ends || said.get(key) == Some(value))
                    && new.double_bonds() == before.1
            })
        });
        text = found.unwrap_or(text);
    }
    // Y los centros que dependen de ellas, que RDKit ha escrito sin arroba.
    let centres = perception::layout(graph, &m).centres;
    for site in perception::assign(graph, &m, 0).iter().filter(|site| site.letter().is_some()) {
        let (atom, Ok(seen)) = (site.site.atom, centres[site.site.atom]) else { continue };
        let Some(now) = mapped(&text, &m, &atom_of) else { return text };
        let Some(here) = now.back.get(&atom).copied() else { continue };
        let token = &now.line.atoms[here];
        if !is_centre(&site.site) || token.turn.is_some() || token.place.len() > 2 {
            continue;
        }
        let hydrogen = if m.atom(atom).hydrogens > 0 { "H" } else { "" };
        let proposals = ["@", "@@"].map(|mark| {
            let mut out = text.clone();
            out.replace_range(token.place.clone(), &format!("[{}{mark}{hydrogen}]", token.symbol));
            out
        });
        let found = proposals.into_iter().find(|proposal| {
            mapped(proposal, &m, &atom_of)
                .and_then(|new| new.centre(atom))
                .is_some_and(|said| said.hand(&seen.ligands) == seen.hand(&seen.ligands))
        });
        text = found.unwrap_or(text);
    }
    text
}

/// Maneras de escribir una cadena en el texto; quien las pide se queda con la que diga lo que quiere.
fn proposals(now: &Mapped, chain: &[AtomId], index: &BTreeMap<AtomId, usize>) -> Vec<String> {
    let at: Option<Vec<usize>> = chain.iter().map(|id| now.back.get(index.get(id)?).copied()).collect();
    let Some(at) = at else { return Vec::new() };
    let (line, last) = (&now.line, at.len() - 1);
    let edit = |edits: &[(Range<usize>, String)]| {
        let mut out = line.text.to_owned();
        let mut edits = edits.to_vec();
        edits.sort_by_key(|(range, _)| std::cmp::Reverse(range.start));
        for (range, with) in edits {
            out.replace_range(range, &with);
        }
        out
    };
    if at.len() % 2 == 1 {
        let token = &line.atoms[at[last / 2]];
        let old = &line.text[token.place.clone()];
        let inner = old.trim_start_matches('[').trim_end_matches(']').replace('@', "");
        let split = inner.find(&token.symbol).map_or(inner.len(), |start| start + token.symbol.len());
        let new = |mark: &str| format!("[{}{mark}{}]", &inner[..split], &inner[split..]);
        return ["@", "@@"].map(|mark| edit(&[(token.place.clone(), new(mark))])).to_vec();
    }
    // Una barra en cada punta: la que ya tenga, o una nueva en alguno de sus enlaces sencillos.
    let slots = [(at[0], at[1]), (at[last], at[last - 1])].map(|(end, inner)| {
        if line.lean(end, inner).is_some() {
            return vec![None];
        }
        let near = line.atoms[end].near.iter().filter_map(|near| match near {
            Near::Atom(other) if *other != inner => Some(line.atoms[end.max(*other)].place.start),
            _ => None,
        });
        // Un cierre de anillo no va delante de su átomo: ahí la barra diría otra cosa, y releerlo lo ve.
        near.flat_map(|start| ["/", "\\"].map(|mark| Some((start..start, mark.to_owned())))).collect()
    });
    let mut out = Vec::new();
    for one in &slots[0] {
        for two in &slots[1] {
            let edits: Vec<_> = [one, two].into_iter().flatten().cloned().collect();
            if edits.len() < 2 || edits[0].0 != edits[1].0 {
                out.push(edit(&edits));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_text_is_read_in_its_own_order() {
        let line = Line::read("C[C@@H](N)C%12=[C@]=CCCC%12.[13CH4] nombre").unwrap();
        assert_eq!(line.atoms.len(), 10);
        assert_eq!(line.atoms[1].near, [Near::Atom(0), Near::Hydrogen, Near::Atom(2), Near::Atom(3)]);
        assert_eq!((line.atoms[1].turn, line.atoms[4].turn), (Some(false), Some(true)));
        assert_eq!(line.atoms[9].symbol, "C");
        assert_eq!(line.atoms[9].near, [Near::Hydrogen]);
    }

    #[test]
    fn what_is_not_understood_is_not_guessed() {
        for text in ["", "C(C", "C)C", "C1CC", "[C", "C%1"] {
            assert!(Line::read(text).is_none(), "{text}");
        }
    }

    #[test]
    fn slopes_and_ring_closures() {
        let line = Line::read(r"C/C=C=C=C\C").unwrap();
        assert_eq!((line.lean(1, 2), line.lean(4, 3)), (Some((0, false)), Some((5, false))));
        let line = Line::read("[2H]C1=[C@]=C(Cl)CCCCCC1").unwrap();
        assert_eq!(line.first(1, 2), Some(Near::Atom(0)));
        assert_eq!(line.first(3, 2), Some(Near::Atom(4)));
    }
}
