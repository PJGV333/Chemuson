//! En qué letras del nombre está cada trozo: para señalar en el dibujo lo que se señala en el nombre, y
//! al revés.

use std::ops::Range;

use super::Part;

/// Dónde está un trozo: su camino por [`Part::parts`] y sus letras. Dos trozos que el nombre dice una
/// sola vez —los dos metilos de «dimethyl»— tienen las mismas.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Span {
    pub path: Vec<usize>,
    pub letters: Range<usize>,
}

const MULTIPLIERS: [&str; 19] = [
    "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "bis",
    "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "per",
];

/// Cómo puede aparecer un trozo en el nombre de quien lo lleva: tal cual, «methyl» como «methoxy», un
/// ácido sin su palabra, y uno de los que se multiplican sin el localizador por el que se une.
fn said(text: &str) -> impl Iterator<Item = String> + '_ {
    let oxy = text.strip_suffix("yl").map(|stem| format!("{stem}oxy"));
    let anilino = text.strip_suffix("phenyl").map(|stem| format!("{stem}anilino"));
    let acid = [" O-acid", " S-acid", " acid"].iter().find_map(|word| text.strip_suffix(word));
    let bare = text.trim_start_matches(|c: char| c.is_ascii_digit() || ",-'N".contains(c));
    let bare = Some(bare).filter(|bare| bare.len() < text.len());
    [Some(text.to_owned()), oxy, anilino, acid.map(str::to_owned), bare.map(str::to_owned)]
        .into_iter()
        .flatten()
}

impl Part {
    /// Los trozos del nombre `text`, el de fuera primero. Los que no se citan tal cual —los metilos de
    /// «tert-butyl»— no salen: lo que les toca es lo de quien los lleva.
    pub fn spans(&self, text: &str) -> Vec<Span> {
        let mut out = vec![Span { path: Vec::new(), letters: 0..text.len() }];
        self.find(text, 0, &[], &mut out);
        out
    }

    fn find(&self, text: &str, offset: usize, path: &[usize], out: &mut Vec<Span>) {
        let mut wanted: Vec<(String, &str)> =
            self.parts.iter().flat_map(|one| said(&one.text).map(|said| (said, one.text.as_str()))).collect();
        wanted.retain(|(said, _)| !said.is_empty());
        wanted.sort_by_key(|(said, _)| std::cmp::Reverse(said.len()));
        wanted.dedup();
        let mut found: Vec<(&str, Range<usize>)> = Vec::new();
        // Una palabra empieza tras algo que no es letra, tras otro trozo o tras «di», «tris»…: la «ethyl»
        // de «methyl» no es un etilo.
        let (mut at, mut fresh) = (0, true);
        while at < text.len() {
            let rest = &text[at..];
            let here = wanted.iter().find(|(said, one)| {
                let again = found.iter().any(|(known, _)| known == one);
                fresh && !again && rest.starts_with(said.as_str())
            });
            if let Some((said, one)) = here {
                found.push((one, at..at + said.len()));
                at += said.len();
                continue;
            }
            let letter = rest.chars().next().unwrap_or(' ');
            if fresh {
                let multiplier = MULTIPLIERS.iter().filter(|word| rest.starts_with(**word));
                let next = multiplier.map(|word| at + word.len()).find(|next| {
                    wanted
                        .iter()
                        .any(|(said, _)| text.get(*next..).is_some_and(|rest| rest.starts_with(said)))
                });
                if let Some(next) = next {
                    at = next;
                    continue;
                }
            }
            fresh = !letter.is_alphabetic();
            at += letter.len_utf8();
        }
        for (index, part) in self.parts.iter().enumerate() {
            let Some((_, letters)) = found.iter().find(|(one, _)| *one == part.text) else { continue };
            let path: Vec<usize> = path.iter().copied().chain([index]).collect();
            out.push(Span { path: path.clone(), letters: offset + letters.start..offset + letters.end });
            part.find(&text[letters.clone()], offset + letters.start, &path, out);
        }
    }

    /// El trozo que hay al final de un camino.
    pub fn at_path(&self, path: &[usize]) -> Option<&Part> {
        path.iter().try_fold(self, |part, index| part.parts.get(*index))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn part(text: &str, parts: Vec<Part>) -> Part {
        Part { text: text.into(), at: String::new(), atoms: Vec::new(), covers: Default::default(), parts }
    }

    #[test]
    fn a_piece_is_found_where_it_is_said_and_not_inside_another_word() {
        let of = |text: &str, parts: &[&str]| -> Vec<String> {
            let root = part(text, parts.iter().map(|one| part(one, Vec::new())).collect());
            let spans = root.spans(text);
            spans[1..]
                .iter()
                .map(|one| format!("{}:{}", one.letters.start, &text[one.letters.clone()]))
                .collect()
        };
        assert_eq!(of("4-ethyl-2-methyloctane", &["ethyl", "methyl"]), ["2:ethyl", "10:methyl"]);
        assert_eq!(of("2-methylhexane", &["ethyl"]), [""; 0]);
        // Los dos metilos se dicen con una sola palabra.
        assert_eq!(of("2,2-dimethylpropane", &["methyl", "methyl"]), ["6:methyl", "6:methyl"]);
        assert_eq!(of("2-methoxypropane", &["methyl"]), ["2:methoxy"]);
        // Lo que sigue a otro trozo también es principio de palabra: «oxy», «di», «phenol».
        assert_eq!(of("4,4'-oxydiphenol", &["4-phenol", "oxy"]), ["10:phenol", "5:oxy"]);
        assert_eq!(of("bromochloromethane", &["bromo", "chloro"]), ["0:bromo", "5:chloro"]);
        assert_eq!(
            of("1-(methylamino)-2-methylbenzene", &["methylamino", "methyl"]),
            ["3:methylamino", "18:methyl"]
        );
    }

    #[test]
    fn the_pieces_of_a_piece_are_inside_it() {
        let ethyl = part("1-phenylethyl", vec![part("phenyl", Vec::new())]);
        let text = "[(1-phenylethyl)amino]methanol";
        let root = part(text, vec![part("(1-phenylethyl)amino", vec![ethyl])]);
        let spans = root.spans(text);
        assert_eq!(spans[3], Span { path: vec![0, 0, 0], letters: 4..10 });
        assert_eq!(root.at_path(&spans[3].path).map(|one| one.text.as_str()), Some("phenyl"));
        assert_eq!(root.at_path(&[4]), None);
    }
}
