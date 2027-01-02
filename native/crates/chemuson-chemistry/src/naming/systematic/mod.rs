//! El motor de nombres sistemáticos sobre la molécula entera.
//!
//! El orden es el de la norma y no se salta: percibir los grupos de **todo** el grafo, elegir el
//! principal (P-41), elegir el esqueleto que lo lleva (P-44), numerarlo (P-14.4) y nombrar, con la
//! misma pieza y las veces que haga falta, lo que cuelga. Luego se suma lo que el nombre dice y se
//! compara con la molécula: si no cuadra átomo por átomo y enlace por enlace, no hay nombre.

mod affixes;
mod assembly;
mod bridged;
mod build;
pub mod cover;
mod fusion;
mod layout;
mod longest;
mod multiplied;
mod oxoacids;
mod parent;
mod phane;
pub mod reading;
mod skeleton;
mod spiro;
mod substituents;
pub mod words;

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use chemuson_cpe::characteristic::{find, find_with, undecided_hydrazides, Characteristic, Function};
use chemuson_cpe::Molecule;

pub use build::{nuclides, Nuclide};
use build::{Builder, Fail, Piece};
pub use cover::{Cover, Gap, Site};
pub use parent::{Decision, Rival};

/// Un trozo del nombre tal como queda fuera de aquí: qué se lee, qué numera y qué lleva dentro.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Part {
    pub text: String,
    /// El localizador que ocupa en el trozo que lo lleva, si lo tiene.
    pub at: String,
    /// Sus átomos numerados, con la numeración **de este trozo**.
    pub atoms: Vec<(usize, String)>,
    /// Los átomos de los que habla, él o lo que lleva dentro.
    pub covers: BTreeSet<usize>,
    pub parts: Vec<Part>,
}

/// Un nombre construido y comparado con la molécula.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Built {
    pub text: String,
    pub cover: Cover,
    pub decision: Decision,
    pub root: Part,
    /// Lo que se lee en el texto, y los localizadores que no cuadran con la estructura.
    pub reading: reading::Reading,
    pub misplaced: Vec<String>,
    /// Si es correcto pero la norma prefiere otro para alguno de sus anillos.
    pub alternative: bool,
    /// Si lo es porque lleva un ácido que aquí no se dice como ácido.
    pub unsaid_acid: bool,
    /// Cuánto costó.
    pub steps: usize,
}

/// Por qué no hay nombre.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refusal {
    Unsupported(&'static str),
    Limit,
}

fn part(piece: &Piece, at: String) -> Part {
    let parts: Vec<Part> = piece.parts.iter().map(|(at, one)| part(one, at.to_string())).collect();
    let own = piece.claims.atoms.iter().map(|(atom, _)| *atom);
    let inside = parts.iter().flat_map(|one| one.covers.iter().copied());
    Part {
        text: piece.text.clone(),
        at,
        atoms: piece.atoms.iter().map(|(atom, label)| (*atom, label.to_string())).collect(),
        covers: own.chain(inside).collect(),
        parts,
    }
}

/// Si hay un ácido que aquí no se sabe decir como ácido: un tioácido o un imídico sale como «tiol» u
/// «ol» con su «oxo», que es la misma molécula, pero la norma lo nombra por su clase (P-41).
fn unsaid_acid(m: &Molecule, found: &[Characteristic]) -> bool {
    let chalcogen = |atom: usize| matches!(m.atom(atom).z, 8 | 16 | 34);
    // Con dos cianatos, uno de ellos va de prefijo; y un acilo con un cianato es un anhídrido.
    let cyano = |atom: usize| {
        let near = m.neighbors(atom).iter();
        m.atom(atom).z == 6 && near.clone().any(|n| m.order(n.bond) == 3 && m.atom(n.atom).z == 7)
    };
    let acylated = |one: &Characteristic| {
        one.function == Function::Ester
            && one
                .atoms
                .last()
                .is_some_and(|y| m.neighbors(*y).iter().any(|n| n.atom != one.center && cyano(n.atom)))
    };
    if found.iter().filter(|one| one.function == Function::CyanicEster).count() > 1
        || found.iter().any(acylated)
    {
        return true;
    }
    (0..m.atom_count()).filter(|c| m.atom(*c).z == 6 && !m.rings().atom_in_ring[*c]).any(|c| {
        let near = m.neighbors(c);
        let nitrogen = |atom: usize| m.atom(atom).z == 7 && m.atom(atom).charge == 0;
        let double = near.iter().find(|n| m.order(n.bond) == 2 && (chalcogen(n.atom) || nitrogen(n.atom)));
        // También el que va a un átomo con el que no se sabe decir su éster ni su anhídrido:
        // «1-(clorooxi)etan-1-ona» es el anhídrido acético hipocloroso. Con un nitrógeno o con otro
        // calcógeno detrás sí es una cetona, salvo el peróxido de dos acilos (P-65.6, P-65.7).
        let double_bonded = |atom: usize| m.neighbors(atom).iter().any(|n| m.order(n.bond) == 2);
        let beyond = |y: usize, from: usize| {
            m.neighbors(y).iter().map(|n| n.atom).find(|far| *far != from && m.atom(*far).z != 1)
        };
        let unsaid = |y: usize| match beyond(y, c) {
            None => m.implicit_hydrogens(y) == 1,
            Some(far) => match m.atom(far).z {
                7 | 16 | 34 | 52 => false,
                6 => !found.iter().any(|one| one.function == Function::Acid),
                8 => m.atom(y).z == 8 && beyond(far, y).is_none_or(double_bonded),
                _ => true,
            },
        };
        let plain = |atom: usize| chalcogen(atom) && m.atom(atom).charge <= 0 && !m.atom(atom).radical;
        let mut acid = near.iter().filter(|n| m.order(n.bond) == 1 && plain(n.atom) && unsaid(n.atom));
        double.is_some_and(|x| {
            acid.any(|y| !found.iter().any(|one| [c, x.atom, y.atom].iter().all(|a| one.atoms.contains(a))))
        })
    })
}

/// Un carbono con =O, =S o =Se y nada más que esqueleto al otro lado: el de una hidracida.
fn is_acyl(m: &Molecule, c: usize) -> bool {
    let near = m.neighbors(c);
    let doubled = |one: &&chemuson_cpe::graph::Neighbor| {
        m.order(one.bond) == 2 && matches!(m.atom(one.atom).z, 8 | 16 | 34)
    };
    let hetero =
        near.iter().filter(|one| m.atom(one.atom).z != 6 && !m.rings().atom_in_ring[one.atom]).count();
    m.atom(c).z == 6 && !m.rings().atom_in_ring[c] && near.iter().filter(doubled).count() == 1 && hetero == 2
}

/// Si la carga está en una amidina, una urea o un carbamato de una forma que la norma nombra por el neutro
/// —«-imidamidio», «uronio»— con una palabra que vale para varios tautómeros (P-73.1.2). Aquí se dice
/// dónde está cada hidrógeno, y por eso el nombre es general.
fn shared_cation(m: &Molecule, found: &[Characteristic]) -> bool {
    // «N',N',N'-Trimetilbenzohidrazid-N'-io»: el catión de una hidracida lleva la «N» del sufijo.
    let acyls: Vec<usize> = (0..m.atoms().len()).filter(|c| is_acyl(m, *c)).collect();
    let hydrazide = |n: usize| {
        m.neighbors(n).iter().filter(|near| m.atom(near.atom).z == 7).any(|near| {
            m.neighbors(near.atom).iter().any(|far| m.order(far.bond) == 1 && acyls.contains(&far.atom))
        })
    };
    let ium = |one: &Characteristic| {
        matches!(one.function, Function::Aminium | Function::Cation) && m.atom(one.center).z == 7
    };
    if found.iter().any(|one| ium(one) && !m.rings().atom_in_ring[one.center] && hydrazide(one.center)) {
        return true;
    }
    found.iter().any(|one| {
        let n = one.center;
        let carbons = m.neighbors(n).iter().map(|near| near.atom).filter(|c| m.atom(*c).z == 6);
        matches!(one.function, Function::Iminium | Function::Aminium)
            && carbons.filter(|c| !m.rings().atom_in_ring[*c]).any(|c| {
                let near = m.neighbors(c).iter().filter(|near| near.atom != n);
                let hetero = |z: u8| matches!(z, 7 | 8 | 16 | 34);
                let hets = near.clone().filter(|near| hetero(m.atom(near.atom).z)).count();
                let double = near.clone().any(|near| m.order(near.bond) == 2 && hetero(m.atom(near.atom).z));
                match one.function {
                    Function::Iminium => hets > 0,
                    _ => double && hets > 1,
                }
            })
    })
}

/// Nombra una molécula de un solo componente. `letters` son los descriptores que tiene declarados.
/// `stop` se mira a cada paso: quien ya no quiera el nombre no tiene que esperarlo.
pub fn build(
    m: &Molecule,
    letters: BTreeMap<Site, String>,
    stop: &dyn Fn() -> bool,
) -> Result<Built, Refusal> {
    run(m, letters, stop, false)
}

/// Lo mismo, guardando los nombres que llegaron al final y por qué perdieron.
pub fn explained(
    m: &Molecule,
    letters: BTreeMap<Site, String>,
    stop: &dyn Fn() -> bool,
) -> Result<Built, Refusal> {
    run(m, letters, stop, true)
}

fn run(
    m: &Molecule,
    letters: BTreeMap<Site, String>,
    stop: &dyn Fn() -> bool,
    explain: bool,
) -> Result<Built, Refusal> {
    // Más de cuatro empates a la vez no se prueban: dieciséis nombres enteros ya son muchos.
    let tied: Vec<usize> = undecided_hydrazides(m).into_iter().take(4).collect();
    let mut best = with(m, &letters, stop, explain, &find(m));
    for which in 1..1usize << tied.len() {
        let second: Vec<usize> =
            tied.iter().enumerate().filter(|(at, _)| which >> at & 1 == 1).map(|one| *one.1).collect();
        let other = with(m, &letters, stop, explain, &find_with(m, &second));
        let wins = match (&other, &best) {
            (Ok(other), Ok(best)) => cited(&other.root) < cited(&best.root),
            (Ok(_), Err(_)) => true,
            _ => false,
        };
        if wins {
            best = other;
        }
    }
    best
}

/// Un localizador, para comparar: su número, o cero si es una letra, y su texto.
type Place<'a> = (u32, &'a str);

/// Dónde está lo que cuelga: todo junto, y luego en el orden en que se cita (P-14.4 f y g). El texto, al final.
fn cited(root: &Part) -> (Vec<Place<'_>>, Vec<Place<'_>>, &str) {
    // Una letra va delante de un número: P-14.3.5.
    let place = |at| -> Place<'_> {
        let number: String = str::chars(at).take_while(char::is_ascii_digit).collect();
        (number.parse().unwrap_or(0), at)
    };
    let mut hung: Vec<(String, Place<'_>)> =
        root.parts.iter().map(|one| (words::alphabetical(&one.text), place(one.at.as_str()))).collect();
    hung.sort();
    let order: Vec<Place<'_>> = hung.iter().map(|one| one.1).collect();
    let mut all = order.clone();
    all.sort_unstable();
    (all, order, &root.text)
}

fn with(
    m: &Molecule,
    letters: &BTreeMap<Site, String>,
    stop: &dyn Fn() -> bool,
    explain: bool,
    found: &[Characteristic],
) -> Result<Built, Refusal> {
    let declared: BTreeSet<Site> = letters.keys().copied().collect();
    let mut builder = Builder::new(m, found, letters.clone(), stop);
    builder.explain = explain;
    let (piece, decision) = builder.whole(found).map_err(|why| match why {
        Fail::Unsupported(_) if builder.spent() => Refusal::Limit,
        Fail::Unsupported(what) => Refusal::Unsupported(what),
        Fail::Limit => Refusal::Limit,
    })?;
    let piece = Rc::new(piece);
    let mut claims = Vec::new();
    piece.told(&mut claims);
    let mut cover = cover::compare(m, &claims, &declared);
    piece.unwritten(letters, &mut cover.gaps);
    let root = part(&piece, String::new());
    Ok(Built {
        text: piece.text.clone(),
        reading: reading::read_back(m, &piece.text, letters),
        misplaced: reading::anchors(m, &root),
        alternative: piece.is_alternative() || builder.cut.get() || phane::preferred(m, &decision.centers),
        cover,
        decision,
        root,
        unsaid_acid: unsaid_acid(m, found) || shared_cation(m, found),
        steps: builder.steps(),
    })
}

/// El grupo que empieza en `s`, unido a `p` y nombrado como sustituyente: lo que dice, cómo se compone, y
/// si no es el nombre que la norma prefiere. `p` no se cuenta, y tiene que ser lo único que falte.
pub fn attached(
    m: &Molecule,
    letters: BTreeMap<Site, String>,
    (p, s): (usize, usize),
    stop: &dyn Fn() -> bool,
) -> Result<Part, Refusal> {
    const OTHER: Refusal = Refusal::Unsupported("un sustituyente que este motor no sabe decir");
    let declared: BTreeSet<Site> = letters.keys().copied().collect();
    let found = find(m);
    let builder = Builder::new(m, &found, letters.clone(), stop);
    let piece = builder.branch(p, s, false).map_err(|why| match why {
        Fail::Unsupported(_) if builder.spent() => Refusal::Limit,
        Fail::Unsupported(what) => Refusal::Unsupported(what),
        Fail::Limit => Refusal::Limit,
    })?;
    let mut claims = Vec::new();
    piece.told(&mut claims);
    let mut cover = cover::compare(m, &claims, &declared);
    piece.unwritten(&letters, &mut cover.gaps);
    if cover.gaps != [Gap::MissingAtom(p)] {
        return Err(OTHER);
    }
    Ok(part(&piece, String::new()))
}

#[cfg(test)]
mod controls {
    //! Controles negativos de la comprobación: un nombre al que se le quita o se le cambia **una** cosa
    //! tiene que dejar de estar completo. Si alguno pasara, el motor podría enseñar otra molécula.

    use super::cover::{Claims, Order, Told};
    use super::*;
    use chemuson_cpe::examples::drawn;

    /// Un nanografeno de seis por cinco hexágonos: colocarlo es la búsqueda más larga que hay. Cancelado en
    /// cualquier momento, ninguna puede seguir por su cuenta.
    #[test]
    fn a_cancelled_name_stops_wherever_it_is() {
        let mut atoms = Vec::new();
        let mut bonds = Vec::new();
        let (wide, high) = (9usize, 4usize);
        for row in 0..high {
            for col in 0..wide {
                let at = row * wide + col + 1;
                if col + 1 < wide {
                    bonds.push((at as i64, at as i64 + 1, 1));
                }
                if row + 1 < high && (row + col) % 2 == 0 {
                    bonds.push((at as i64, (at + wide) as i64, 1));
                }
            }
        }
        for at in 1..=(wide * high) as i64 {
            let near = bonds.iter().filter(|(a, b, _)| *a == at || *b == at).count() as i32;
            atoms.push(("C", 4 - near, 0));
        }
        let m = drawn(&atoms, &bonds);
        let asked = std::cell::Cell::new(0usize);
        let run = |limit: usize| {
            asked.set(0);
            let stop = || {
                asked.set(asked.get() + 1);
                asked.get() > limit
            };
            let done = build(&m, BTreeMap::new(), &stop).is_ok();
            (done, asked.get())
        };
        let (_, whole) = run(usize::MAX);
        assert!(whole > 1_000, "no se ha mirado: {whole}");
        for part in 1..10 {
            let limit = whole * part / 10;
            let (done, after) = run(limit);
            assert!(!done, "cancelado en {limit} de {whole} y dio un nombre");
            assert!(after - limit < 2_000, "cancelado en {limit}, siguió hasta {after}");
        }
    }

    /// 5-{[(1R)-1-cloroetil]amino}-2-metilpent-3-enoato, con un carbono 13 y la configuración dicha.
    fn sample() -> (Molecule, BTreeMap<Site, String>) {
        let atoms = [
            ("Cl", 0, 0),
            ("C", 1, 0),
            ("C", 3, 0),
            ("N", 1, 0),
            ("C", 2, 0),
            ("C", 1, 0),
            ("C", 1, 0),
            ("C", 1, 0),
            ("C", 3, 0),
            ("C", 0, 0),
            ("O", 0, 0),
            ("O", 0, -1),
        ];
        let bonds = [
            (1, 2, 1),
            (2, 3, 1),
            (2, 4, 1),
            (4, 5, 1),
            (5, 6, 1),
            (6, 7, 2),
            (7, 8, 1),
            (8, 9, 1),
            (8, 10, 1),
            (10, 11, 2),
            (10, 12, 1),
        ];
        let plain = drawn(&atoms, &bonds);
        let mut atoms = plain.atoms().to_vec();
        atoms[2].isotope = Some(13);
        let m = Molecule::new(atoms, plain.bonds().to_vec(), plain.policy());
        let letters = BTreeMap::from([(Site::Atom(1), "R".to_owned()), (Site::Bond(5), "E".to_owned())]);
        (m, letters)
    }

    fn told(m: &Molecule, letters: &BTreeMap<Site, String>) -> Claims {
        let builder = Builder::new(m, &find(m), letters.clone(), &|| false);
        let (piece, _) = builder.whole(&find(m)).expect("tiene nombre");
        let mut all = Vec::new();
        piece.told(&mut all);
        let mut one = Claims::default();
        for claims in all {
            one.atoms.extend(claims.atoms.iter().cloned());
            one.bonds.extend(claims.bonds.iter().copied());
            one.sites.extend(claims.sites.iter().copied());
        }
        one
    }

    #[test]
    fn every_single_change_is_noticed() {
        let (m, letters) = sample();
        let built = build(&m, letters.clone(), &|| false).expect("tiene nombre");
        assert_eq!(built.text, "(3E)-5-{[(1R)-1-chloro(2-13C)ethyl]amino}-2-methylpent-3-enoate");
        assert!(built.cover.complete(), "{:?}", built.cover.gaps);

        let whole = told(&m, &letters);
        let declared: BTreeSet<Site> = letters.keys().copied().collect();
        let seen = |claims: &Claims| cover::compare(&m, &[claims], &declared).complete();
        assert!(seen(&whole));
        let mut tried = 0;
        let mut fails = |what: String, change: &dyn Fn(&mut Claims)| {
            let mut other = whole.clone();
            change(&mut other);
            assert!(!seen(&other), "no se nota: {what}");
            tried += 1;
        };
        for at in 0..whole.atoms.len() {
            fails(format!("sin el átomo {at}"), &|c| _ = c.atoms.remove(at));
            // Un metilo olvidado del todo, con sus enlaces.
            fails(format!("sin el átomo {at} ni sus enlaces"), &|c| {
                let (gone, _) = c.atoms.remove(at);
                c.bonds.retain(|(a, b, _)| *a != gone && *b != gone);
            });
            fails(format!("otro elemento en {at}"), &|c| {
                let z = if c.atoms[at].1.z == 6 { 14 } else { 6 };
                c.atoms[at].1 = Told { z, ..c.atoms[at].1.clone() };
            });
            fails(format!("otra carga en {at}"), &|c| c.atoms[at].1.charge += 1);
            fails(format!("otro isótopo en {at}"), &|c| {
                c.atoms[at].1.isotope = if c.atoms[at].1.isotope.is_some() { None } else { Some(99) };
            });
            fails(format!("un deuterio de más en {at}"), &|c| c.atoms[at].1.tagged.push(2));
            fails(format!("un hidrógeno de más en {at}"), &|c| c.atoms[at].1.valence += 1);
            fails(format!("el átomo {at} dos veces"), &|c| c.atoms.push(c.atoms[at].clone()));
        }
        for at in 0..whole.bonds.len() {
            fails(format!("sin el enlace {at}"), &|c| _ = c.bonds.remove(at));
            fails(format!("otro orden en {at}"), &|c| {
                let order = if c.bonds[at].2 == Order::Of(1) { 2 } else { 1 };
                c.bonds[at].2 = Order::Of(order);
            });
            // Un localizador cambiado o dos sustituyentes trocados: el enlace llega a otro átomo.
            for other in 0..m.atom_count() {
                let (a, b, _) = whole.bonds[at];
                if other != a && other != b {
                    fails(format!("el enlace {at} va a {other}"), &|c| c.bonds[at].1 = other);
                }
            }
        }
        for at in 0..whole.sites.len() {
            fails(format!("sin la configuración {at}"), &|c| _ = c.sites.remove(at));
        }
        fails("una configuración inventada".into(), &|c| c.sites.push(Site::Atom(7)));
        // Un heteroátomo y su vecino trocados, con sus constantes.
        for (a, b, _) in whole.bonds.clone() {
            if m.atom(a).z != m.atom(b).z {
                fails(format!("{a} y {b} trocados"), &|c| {
                    for (atom, _) in &mut c.atoms {
                        *atom = if *atom == a {
                            b
                        } else if *atom == b {
                            a
                        } else {
                            *atom
                        };
                    }
                });
            }
        }
        assert!(tried > 200, "{tried}");
    }

    /// La letra equivocada también: lo que se compara es el texto, no cuántas hay.
    #[test]
    fn a_changed_letter_is_noticed() {
        let (m, letters) = sample();
        let builder = Builder::new(&m, &find(&m), letters.clone(), &|| false);
        let (piece, _) = builder.whole(&find(&m)).expect("tiene nombre");
        let gaps = |letters: &BTreeMap<Site, String>| {
            let mut gaps = Vec::new();
            piece.unwritten(letters, &mut gaps);
            gaps.len()
        };
        assert_eq!(gaps(&letters), 0);
        for (site, other) in [(Site::Atom(1), "S"), (Site::Bond(5), "Z")] {
            let mut turned = letters.clone();
            turned.insert(site, other.into());
            assert!(gaps(&turned) > 0, "{site:?}");
        }
    }
}
