//! El nombre **escrito**, vuelto a leer.
//!
//! `cover` compara con la molécula lo que cada trozo *declara*; si un trozo declara un deuterio y se
//! olvida de escribirlo, no lo ve. Aquí se parte del texto final y de nada más: una tabla de palabras
//! propia dice qué suma cada una, y sale cuántos átomos de cada elemento, qué carga, qué isótopos y qué
//! configuraciones se leen. Aparte, `anchors` mira que los localizadores escritos sean los de los átomos
//! de los que cuelga cada cosa.
//!
//! No es un intérprete de nomenclatura: no reconstruye ninguna estructura. Lo que no sabe leer lo dice,
//! y entonces no opina. Ante dos lecturas posibles vale cualquiera que cuadre.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::rc::Rc;
use std::sync::OnceLock;

use chemuson_cpe::Molecule;

use super::cover::Site;
use super::words::{number, root};
use super::Part;

const ELEMENTS: [(&str, u8); 20] = [
    ("H", 1),
    ("C", 6),
    ("N", 7),
    ("O", 8),
    ("F", 9),
    ("Cl", 17),
    ("Br", 35),
    ("I", 53),
    ("S", 16),
    ("Se", 34),
    ("Te", 52),
    ("P", 15),
    ("As", 33),
    ("Sb", 51),
    ("Bi", 83),
    ("Si", 14),
    ("Ge", 32),
    ("Sn", 50),
    ("Pb", 82),
    ("B", 5),
];
const LETTERS: [&str; 8] = ["R", "S", "r", "s", "E", "Z", "M", "P"];
/// Cuántas lecturas se siguen a la vez.
const MANY: usize = 3000;

/// Lo que suma un trozo de texto.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Sum {
    atoms: [i16; ELEMENTS.len()],
    charge: i16,
    letters: [i16; LETTERS.len()],
    isotopes: BTreeMap<(i16, usize), i16>,
    /// Si lleva un anillo con el máximo de dobles, y un sufijo que le pide un hidrógeno de más.
    mancude: bool,
    asks: bool,
    /// Si los hidrógenos no se saben contar.
    loose: bool,
}

impl Sum {
    /// Una lectura disparatada puede pasarse de largo: se queda en el tope y no cuadra con nada.
    fn plus(&self, other: &Sum, times: i16) -> Sum {
        let add = |one: i16, more: i16, times: i16| one.saturating_add(more.saturating_mul(times));
        let mut out = self.clone();
        (0..ELEMENTS.len()).for_each(|at| out.atoms[at] = add(out.atoms[at], other.atoms[at], times));
        (0..LETTERS.len()).for_each(|at| out.letters[at] = add(out.letters[at], other.letters[at], times));
        for (one, count) in &other.isotopes {
            let sum = out.isotopes.entry(*one).or_default();
            *sum = add(*sum, *count, times);
        }
        out.charge = add(out.charge, other.charge, times);
        out.mancude |= other.mancude;
        out.asks |= other.asks;
        out.loose |= other.loose;
        out
    }
}

/// Sin repetir y en orden.
type Sums = BTreeSet<Sum>;

/// Una palabra de la tabla.
#[derive(Clone, Debug)]
struct Word {
    sums: Vec<Sum>,
    /// Un hidruro de un átomo, que se repite en cadena.
    chained: bool,
}

fn element(name: &str) -> Option<usize> {
    ELEMENTS.iter().position(|(one, _)| *one == name)
}

/// «C2 H4 O2 -».
fn formula(text: &str) -> Option<Sum> {
    let mut sum = Sum::default();
    for token in text.split_whitespace().filter(|token| *token != "0") {
        match token {
            "+" => sum.charge += 1,
            "-" | "--" | "---" => sum.charge -= token.len() as i16,
            _ => {
                let split = token.find(|c: char| c == '-' || c.is_ascii_digit()).unwrap_or(token.len());
                let count = if split == token.len() { 1 } else { token[split..].parse().ok()? };
                sum.atoms[element(&token[..split])?] += count;
            }
        }
    }
    Some(sum)
}

const ASKING: [&str; 8] = ["one", "thione", "selone", "imine", "iminium", "ylidene", "ol", "amine"];

fn words() -> &'static HashMap<String, Word> {
    static WORDS: OnceLock<HashMap<String, Word>> = OnceLock::new();
    WORDS.get_or_init(|| {
        let mut out = HashMap::new();
        for line in include_str!("reading.txt").lines().filter(|line| !line.starts_with('#')) {
            let mut fields = line.split('|').map(str::trim);
            let Some(name) = fields.next().filter(|name| !name.is_empty()) else { continue };
            let mut chained = false;
            let sums = fields.filter_map(|field| {
                chained |= field.starts_with('@');
                let mut sum = formula(field.trim_start_matches(['@', '~']))?;
                sum.mancude = field.starts_with('~');
                sum.asks = ASKING[..6].contains(&name);
                Some(sum)
            });
            let mut sums: Vec<Sum> = sums.collect();
            // Un «-ato» o un «-ito» es de un éster o de un anión.
            if name.ends_with("ate") || name.ends_with("ite") {
                // Los de un ácido de fósforo o de arsénico pierden más de uno: «fosfito de etilo», con dos cargas.
                let many = |sum: &Sum| match sum.atoms[1] {
                    0 if name.ends_with("inate") || name.ends_with("inite") => 1,
                    0 if name.ends_with("onate") || name.ends_with("onite") => 2,
                    0 => sum.atoms[0].clamp(1, 3),
                    _ => 1,
                };
                let anions: Vec<Sum> = sums
                    .iter()
                    .filter(|sum| sum.charge == 0)
                    .flat_map(|sum| (1..=many(sum)).map(move |lost| (sum, lost)))
                    .map(|(sum, lost)| {
                        let mut anion = Sum { charge: -lost, ..sum.clone() };
                        anion.atoms[0] -= lost;
                        anion
                    })
                    .collect();
                anions.into_iter().for_each(|one| {
                    if !sums.contains(&one) {
                        sums.push(one);
                    }
                });
            }
            let word = Word { sums, chained };
            if let Some(short) =
                name.strip_suffix('e').filter(|_| name.len() > 3 || matches!(name, "ene" | "yne"))
            {
                out.insert(short.to_owned(), word.clone());
            }
            out.insert(name.to_owned(), word);
        }
        out
    })
}

/// «di», «tris», «tetrakis»: cuántas veces.
fn multipliers() -> &'static HashMap<String, i16> {
    static WORDS: OnceLock<HashMap<String, i16>> = OnceLock::new();
    WORDS.get_or_init(|| {
        let mut out = HashMap::from([("bis".to_owned(), 2), ("tris".to_owned(), 3)]);
        for count in 2..100 {
            out.insert(number(count), count as i16);
            out.insert(format!("{}kis", number(count)), count as i16);
            // «Tetrol», «pentona».
            if let Some(short) = number(count).strip_suffix('a') {
                out.insert(short.to_owned(), count as i16);
            }
        }
        out
    })
}

fn stems() -> &'static HashMap<String, i16> {
    static WORDS: OnceLock<HashMap<String, i16>> = OnceLock::new();
    WORDS.get_or_init(|| (1..100).map(|length| (root(length), length as i16)).collect())
}

/// Un trozo de texto ya separado.
#[derive(Clone, Debug)]
enum Item {
    Word(String),
    /// Lo que va entre paréntesis, leído.
    Group(Sums),
    /// «[4.5]», «[2.2.1]».
    Rings,
    /// «[2,3-b]»: cuántos átomos se cuentan dos veces, como poco y como mucho.
    Shared(i16, i16),
    /// «…hidro[1,2,4]triazolo»: los localizadores de lo que sigue, o átomos que se cuentan dos veces.
    Doubtful(i16, i16),
}

/// Por qué no opina.
type Unread = String;

struct Reader {
    present: u32,
    /// Los localizadores que no casan con su multiplicador.
    uneven: Vec<String>,
}

fn is_locant(text: &str) -> bool {
    // «3a^{1}»: un átomo de dentro.
    let text = match (text.find("^{"), text.ends_with('}')) {
        (Some(at), true) => &text[..at],
        _ => text,
    };
    let bare = text.trim_end_matches(['\'', '′']);
    let digits = bare.trim_end_matches(|c: char| c.is_ascii_lowercase());
    let letter =
        bare.len() - digits.len() < 2 && !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit());
    let hetero = bare.strip_prefix(['N', 'O', 'S', 'P', 'C']);
    letter || hetero.is_some_and(|rest| rest.bytes().all(|b| b.is_ascii_digit()))
}

/// «Fosfonocloridimidotioico»: los infijos de los ácidos del fósforo y de otros no se leen; o está la
/// palabra entera en la tabla o no se opina.
fn infixed(word: &str) -> bool {
    let acids = ["phosphor", "phosphon", "phosphin", "arson", "arsin", "arsor", "stibon", "stibin", "boron"];
    // «Selenotioico» es el selénico con un azufre, y no «seleno» y «tio».
    let selenic = word.starts_with("selenothio");
    let ends = ["ic", "ate", "ous", "ite", "oyl", "oylium"].iter().any(|end| word.ends_with(end));
    let at = acids.iter().filter_map(|stem| word.find(stem)).min();
    ends && (selenic || at.is_some_and(|at| !words().contains_key(&word[at..])))
}

impl Reader {
    /// Separa palabras y paréntesis; los localizadores sólo se cuentan.
    fn items(&mut self, text: &str) -> Result<Vec<Item>, Unread> {
        let bytes = text.as_bytes();
        let (mut items, mut at) = (Vec::new(), 0);
        let mut list: Option<usize> = None;
        while at < bytes.len() {
            let c = bytes[at];
            if c == b'(' || c == b'[' || c == b'{' {
                let end = closing(text, at).ok_or("paréntesis sin cerrar")?;
                let inside = &text[at + 1..end];
                let after_word = at > 0 && bytes[at - 1].is_ascii_lowercase();
                match self.bracket(inside, c, after_word)? {
                    Some(item) => items.push(item),
                    None if inside.contains('H') => {}
                    None => list = None,
                }
                at = end + 1;
                continue;
            }
            if c.is_ascii_lowercase() {
                let end =
                    text[at..].find(|c: char| !c.is_ascii_lowercase()).map_or(text.len(), |more| at + more);
                let word = &text[at..end];
                if infixed(word) {
                    return Err(word.to_owned());
                }
                if let Some(count) = list.take() {
                    // «7,2-Nona[2,6]dieno»: los números son de los extremos de un puente (FR-8.3.1).
                    if !bridge(&text[end..]) {
                        self.agree(count, word, text[end..].chars().next(), text);
                    }
                }
                // «Di-terc-butil»: lo que se repite es lo de detrás.
                // «4-Metil-s-indaceno»: dice cuál es, no qué lleva.
                let which = matches!(word, "s" | "as") && text[end..].starts_with("-indacen");
                if word != "tert" && !which {
                    items.push(Item::Word(word.to_owned()));
                }
                at = end;
                continue;
            }
            // Localizadores, hidrógenos indicados, espacios y guiones.
            let end =
                text[at..].find(|c: char| c.is_ascii_lowercase() || matches!(c, '(' | '[' | '{' | ' ' | '-'));
            let mut end = end.map_or(text.len(), |more| at + more.max(1));
            // «4a», «10b'»: la letra es del localizador.
            while end < bytes.len()
                && bytes[end].is_ascii_lowercase()
                && bytes[end - 1].is_ascii_digit()
                && !bytes.get(end + 1).is_some_and(u8::is_ascii_lowercase)
            {
                let more = text[end + 1..]
                    .find(|c: char| c.is_ascii_lowercase() || matches!(c, '(' | '[' | '{' | ' ' | '-'));
                end = more.map_or(text.len(), |more| end + 1 + more);
            }
            let run = &text[at..end];
            if run.chars().all(|c| c == '-' || c == ' ') {
                if c == b' ' {
                    list = None;
                }
            } else {
                let all: Vec<&str> = run.split(',').collect();
                list = all.iter().all(|one| is_locant(one)).then_some(all.len());
            }
            at = end;
        }
        Ok(items)
    }

    /// «2,4-dicloro»: tantos localizadores como dice el multiplicador.
    fn agree(&mut self, count: usize, word: &str, next: Option<char>, text: &str) {
        let times = multipliers();
        let longest =
            (1..=word.len()).rev().find_map(|end| times.get(&word[..end]).map(|n| (*n as usize, end)));
        // «1,1'-metilenobis(…)», «1,2-etano…»: la lista es de otra cosa.
        let simple =
            ["fluoro", "chloro", "bromo", "iodo", "hydroxy", "meth", "eth", "prop", "nitro", "cyano"];
        match longest {
            Some((n, end)) => {
                let rest = &word[end..];
                let plain = simple.iter().any(|one| rest.starts_with(one))
                    || [
                        "en", "yn", "ol", "one", "on", "amin", "yl", "hydro", "carbo", "thiol", "thion",
                        "oxo",
                    ]
                    .iter()
                    .any(|one| rest.starts_with(one))
                    || (rest.is_empty() && matches!(next, Some('(' | '[' | '{')));
                // «Tridecan», «pentano»: el número es del esqueleto.
                if plain && n != count && count > 1 && !stems().contains_key(word) {
                    self.uneven.push(text.to_owned());
                }
            }
            None if count > 1
                && simple.iter().any(|one| word.starts_with(one) && !word.starts_with("methylene")) =>
            {
                // Lo que une dos sitios lleva dos: «1,4-metano», «etano-1,2-diil».
                let bridge = [
                    "ethano", "propano", "yliden", "ethane", "propane", "etheno", "ethene", "propene",
                    "ethyne",
                ];
                let linker =
                    bridge.iter().any(|one| word.contains(one)) || word.ends_with("bis") || word == "prop";
                if !linker {
                    self.uneven.push(text.to_owned());
                }
            }
            None => {}
        }
    }

    fn bracket(&mut self, inside: &str, open: u8, after_word: bool) -> Result<Option<Item>, Unread> {
        // «(34S)» es una configuración o un isótopo: las dos.
        let (letters, isotopes) = (letters(inside), isotopes(inside));
        if letters.is_some() || isotopes.is_some() {
            return Ok(Some(Item::Group(letters.into_iter().chain(isotopes).flatten().collect())));
        }
        if inside
            .strip_suffix('H')
            .is_some_and(|all| all.split("H,").all(|one| one.split(',').all(is_locant)))
        {
            return Ok(None);
        }
        let mark = |c: char| {
            c.is_ascii_digit() || matches!(c, ',' | '-' | ':' | ';' | '\'' | '.' | '^' | '{' | '}' | '′')
        };
        if open == b'[' && inside.contains('.') && inside.chars().all(mark) {
            return Ok(Some(Item::Rings));
        }
        let runs = || inside.split(|c: char| !c.is_ascii_lowercase()).filter(|run| !run.is_empty());
        if open == b'['
            && inside.chars().all(|c| mark(c) || c.is_ascii_lowercase())
            && runs().all(|run| run.len() < 5)
        {
            let named = runs().any(|run| words().contains_key(run) || stems().contains_key(run));
            if !named && runs().next().is_some() {
                // «[4a,5-b]» tiene la letra de un localizador: no cuenta.
                let shared = inside.split([':', ';']).map(|piece| {
                    let side = piece.rsplit('-').next().unwrap_or(piece);
                    side.split(',')
                        .map(|one| one.replace('\'', ""))
                        .filter(|one| one.bytes().all(|b| b.is_ascii_lowercase()) && !one.is_empty())
                        .map(|one| one.len() as i16 + 1)
                        .sum::<i16>()
                });
                let all = shared.sum();
                return Ok(Some(Item::Shared(all, all)));
            }
            if runs().next().is_none() {
                // Entre dos prefijos no se cita el átomo de en medio: «ciclobuta[1,7]indeno».
                let sides = inside.split(';').map(|one| one.split(':').next().unwrap_or(one));
                let counts: Vec<i16> = sides.map(|one| one.split(',').count() as i16).collect();
                let count: i16 = counts.iter().sum();
                let most = count + counts.len() as i16;
                return Ok((after_word && count > 1).then_some(Item::Doubtful(count, most)));
            }
        }
        let items = self.items(inside)?;
        Ok(Some(Item::Group(read(Pieces { list: &items, present: self.present })?)))
    }
}

/// «Nona» seguido de «[2,6]dieno»: un puente con dobles (FR-8.3.1). El resto es lo que va tras el prefijo.
fn bridge(rest: &str) -> bool {
    let Some((inside, after)) = rest.strip_prefix('[').and_then(|rest| rest.split_once(']')) else {
        return false;
    };
    let count = multipliers().keys().filter_map(|times| after.strip_prefix(times.as_str()));
    let ends = |text: &str| text.starts_with("eno") || text.starts_with("yno");
    inside.split(',').all(|one| one.bytes().all(|b| b.is_ascii_digit()) && !one.is_empty())
        && (ends(after) || count.into_iter().any(ends))
}

/// Dónde se cierra el paréntesis que se abre en `from`.
fn closing(text: &str, from: usize) -> Option<usize> {
    let mut depth = 0;
    for (at, c) in text.as_bytes().iter().enumerate().skip(from) {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        if depth == 0 {
            return Some(at);
        }
    }
    None
}

/// «2R,3aS», «E».
fn letters(inside: &str) -> Option<Sums> {
    let mut sum = Sum::default();
    // «(R,2S)-Octano-2-sulfinilo», «(E,3S)-N',3-dihidroxi…amidina»: uno sin número no deja duda de cuál es.
    let bare = inside.split(',').filter(|one| one.len() == 1).count();
    for one in inside.split(',') {
        let last = one.chars().last()?;
        let at = LETTERS.iter().position(|letter| letter.starts_with(last))?;
        let place = &one[..one.len() - 1];
        if !(place.is_empty() || is_locant(place)) || bare > 1 {
            return None;
        }
        sum.letters[at] += 1;
    }
    Some(Sums::from([sum]))
}

/// «2-13C», «2,2-2H2», «15N».
fn isotopes(inside: &str) -> Option<Sums> {
    let mut sum = Sum::default();
    for one in inside.split(',') {
        let nuclide = one.rsplit('-').next()?;
        if nuclide == one && is_locant(one) {
            continue;
        }
        let from = nuclide.find(|c: char| c.is_ascii_uppercase())?;
        let mass: i16 = nuclide[..from].parse().ok()?;
        let rest = &nuclide[from..];
        let end = rest.find(|c: char| c.is_ascii_digit()).unwrap_or(rest.len());
        // «34S» es un isótopo; «14S», la configuración del átomo 14: no hay azufre más ligero que el 26.
        if mass < 26 && &rest[..end] == "S" {
            return None;
        }
        let count: i16 = if end == rest.len() { 1 } else { rest[end..].parse().ok()? };
        *sum.isotopes.entry((mass, element(&rest[..end])?)).or_default() += count;
    }
    if sum.isotopes.is_empty() {
        return None;
    }
    // «Quinolin-1(2H)-ona»: el mismo texto puede ser un hidrógeno indicado.
    let hydrogen = element("H")?;
    let doubtful = sum.isotopes.keys().all(|(_, z)| *z == hydrogen) && !inside.contains('-');
    let counted = inside.chars().last().is_some_and(|c| c.is_ascii_digit());
    let mut out = Sums::new();
    if doubtful && !counted {
        out.insert(Sum::default());
    }
    out.insert(sum);
    Some(out)
}

/// Los trozos de un texto, y los elementos que tiene la molécula: un átomo compartido es de uno de ellos.
#[derive(Clone, Copy)]
struct Pieces<'a> {
    list: &'a [Item],
    present: u32,
}

/// Todas las sumas de una lista de trozos.
fn read(items: Pieces) -> Result<Sums, Unread> {
    let mut seen = HashMap::new();
    let mut stuck = String::new();
    let sums = from(items, 0, 0, &mut seen, &mut stuck)?;
    if sums.is_empty() {
        return Err(stuck);
    }
    drop(seen);
    Ok(Rc::unwrap_or_clone(sums))
}

type Seen = HashMap<(usize, usize), Rc<Sums>>;

/// Lo que puede venir en `(at, offset)`: dónde acaba y cuánto suma.
fn entries(items: Pieces, at: usize, offset: usize) -> Vec<(usize, usize, Sum, bool)> {
    let mut out = Vec::new();
    match &items.list[at] {
        Item::Group(sums) => out.extend(sums.iter().map(|sum| (at + 1, 0, sum.clone(), false))),
        Item::Rings => out.push((at + 1, 0, Sum::default(), false)),
        Item::Shared(least, most) | Item::Doubtful(least, most) => {
            if matches!(items.list[at], Item::Doubtful(..)) {
                out.push((at + 1, 0, Sum::default(), false));
            }
            for count in *least..=*most {
                for nitrogens in 0..=count.min(2) {
                    let mut sum = Sum { loose: true, ..Sum::default() };
                    (sum.atoms[1], sum.atoms[2]) = (nitrogens - count, -nitrogens);
                    out.push((at + 1, 0, sum, false));
                }
                // «[1,2]Ditiolo[1,5-b][1,2]ditiol»: el azufre, o el boro, de la unión; o un enlace B–N.
                for (z, nitrogens) in [(8, 0), (19, 0), (11, 0), (12, 0), (15, 0), (19, 1), (11, 1), (15, 1)]
                    .into_iter()
                    .filter(|(z, _)| items.present >> z & 1 == 1)
                {
                    let mut sum = Sum { loose: true, ..Sum::default() };
                    (sum.atoms[1], sum.atoms[z], sum.atoms[2]) = (1 + nitrogens - count, -1, -nitrogens);
                    out.push((at + 1, 0, sum, false));
                }
            }
        }
        Item::Word(word) => {
            let rest = &word[offset..];
            let to = |end: usize| if offset + end == word.len() { (at + 1, 0) } else { (at, offset + end) };
            for (end, sum) in monocycles(
                rest,
                matches!(items.list.get(at + 1), Some(Item::Shared(..) | Item::Doubtful(..))),
            ) {
                let (item, next) = to(end);
                out.push((item, next, sum, false));
            }
            for (end, sum) in alternating(rest).into_iter().chain(condensed(rest)) {
                let (item, next) = to(end);
                out.push((item, next, sum, false));
            }
            for end in 1..=rest.len() {
                let here = &rest[..end];
                if let Some(word) = words().get(here) {
                    let (item, next) = to(end);
                    // «Benz» a secas se fusiona a un anillo; «benzamida» o «benzoato» son otras palabras.
                    let whole = [
                        "yl", "ene", "oyl", "oic", "oat", "am", "aldeh", "ohydraz", "hydraz", "onitril",
                        "nitril", "ate", "ic",
                    ];
                    let after = &rest[end..];
                    let last = after.is_empty() && item == items.list.len();
                    if matches!(here, "benz" | "benzo")
                        && (last || whole.iter().any(|one| after.starts_with(one)))
                    {
                        continue;
                    }
                    out.extend(word.sums.iter().map(|sum| (item, next, sum.clone(), word.chained)));
                }
                // «Heptano-2,3,4,5,6-pentailo» son cinco valencias; el radical de cinco carbonos es «pentilo».
                let counts =
                    rest[end..].starts_with("ayl") || here.ends_with('a') && rest[end..].starts_with("yl");
                if let Some(length) = stems().get(here).filter(|_| !counts) {
                    let mut sum = Sum::default();
                    (sum.atoms[0], sum.atoms[1]) = (2 * length + 2, *length);
                    // «Metanonaftaleno»: un puente.
                    if rest[end..].starts_with("ano") {
                        let (item, next) = to(end + 3);
                        let mut bridge = Sum { loose: true, ..sum.clone() };
                        bridge.atoms[0] -= 4;
                        out.push((item, next, bridge, false));
                    }
                    for filler in ["", "a", "an", "ane", "e"] {
                        if rest[end..].starts_with(filler) {
                            let (item, next) = to(end + filler.len());
                            out.push((item, next, sum.clone(), false));
                        }
                    }
                }
                let rings: Option<i16> = match here.strip_suffix("cyclo") {
                    Some("") => Some(1),
                    Some("bi") => Some(2),
                    Some(many) => multipliers().get(many).copied(),
                    None => match here.strip_suffix("spiro") {
                        Some("") => Some(2),
                        Some(many) => multipliers().get(many).map(|n| n + 1),
                        None => None,
                    },
                };
                if let Some(rings) = rings {
                    let (item, next) = to(end);
                    let mut sum = Sum::default();
                    sum.atoms[0] = -2 * rings;
                    // «Espiro[4.5]decano» cuenta sus átomos; «espiro[indeno-1,2'-oxolano]», uno de más.
                    if here.ends_with("spiro") && !matches!(items.list.get(item), Some(Item::Rings)) {
                        sum.atoms[1] = 1 - rings;
                        sum.atoms[0] = -4 * (rings - 1);
                        sum.asks = true;
                        for one in centred(items.present, sum, rings - 1) {
                            out.push((item, next, one, false));
                        }
                        continue;
                    }
                    out.push((item, next, sum, false));
                }
            }
        }
    }
    out
}

/// Los heteroátomos de un anillo y su valencia: «oxa», «tia», «aza»…
const HETERO: [(&str, usize, i16); 12] = [
    ("ox", 3, 2),
    ("thi", 8, 2),
    ("selen", 9, 2),
    ("tellur", 10, 2),
    ("az", 2, 3),
    ("phosph", 11, 3),
    ("ars", 12, 3),
    ("stib", 13, 3),
    ("sil", 15, 4),
    ("germ", 16, 4),
    ("stann", 17, 4),
    ("bor", 19, 3),
];
/// Las terminaciones de los monociclos (P-22.2.2.1): tamaño y si van saturados.
const RINGS: [(&str, i16, bool); 24] = [
    ("iren", 3, false),
    ("irin", 3, false),
    ("iran", 3, true),
    ("iridin", 3, true),
    ("et", 4, false),
    ("etan", 4, true),
    ("etidin", 4, true),
    ("ol", 5, false),
    ("olan", 5, true),
    ("olidin", 5, true),
    ("in", 6, false),
    ("inin", 6, false),
    ("an", 6, true),
    ("inan", 6, true),
    ("epin", 7, false),
    ("epan", 7, true),
    ("ocin", 8, false),
    ("ocan", 8, true),
    ("onin", 9, false),
    ("onan", 9, true),
    ("ecin", 10, false),
    ("ecan", 10, true),
    ("ocino", 8, false),
    ("epino", 7, false),
];

/// «1,2,6-Oxaditiepano»: un monociclo con nombre de Hantzsch y Widman, con cada final posible.
fn monocycles(text: &str, last: bool) -> Vec<(usize, Sum)> {
    let mut out = Vec::new();
    let mut open = vec![(0, Vec::<(usize, i16)>::new())];
    while let Some((at, hetero)) = open.pop() {
        let rest = &text[at..];
        for (ending, size, full) in RINGS {
            let others = size - hetero.len() as i16;
            if hetero.is_empty() || others < 0 || !rest.starts_with(ending) {
                continue;
            }
            let spare: i16 = hetero.iter().map(|(_, valence)| valence - 2).sum::<i16>() + 2 * others;
            let able = hetero.iter().filter(|(_, valence)| *valence > 2).count() as i16 + others;
            let divalent = hetero.len() as i16 - (able - others);
            // Los divalentes parten el anillo: puede quedar un doble menos de los que caben.
            let pairs = match full {
                true => 0..=0,
                false => (able / 2 - i16::from(divalent > 1)).max(0)..=able / 2,
            };
            for doubles in pairs {
                let mut sum = Sum { mancude: !full, ..Sum::default() };
                (sum.atoms[0], sum.atoms[1]) = (spare - 2 * doubles, others);
                hetero.iter().for_each(|(z, _)| sum.atoms[*z] += 1);
                let long = at + ending.len();
                // «Oxepino[…]»: fusionado, acaba en «o».
                let more = text[long..].starts_with('e') || (last && &text[long..] == "o");
                out.push((long, sum.clone()));
                if more {
                    out.push((long + 1, sum));
                }
            }
        }
        if hetero.len() > 6 {
            continue;
        }
        for (count, word) in
            [(1, ""), (2, "di"), (3, "tri"), (4, "tetr"), (5, "pent"), (6, "hex"), (7, "hept")]
        {
            let Some(after) = rest.strip_prefix(word) else { continue };
            let after = match after.strip_prefix('a') {
                Some(tail) if count > 3 && !tail.starts_with('z') => tail,
                _ => after,
            };
            for (stem, z, valence) in HETERO {
                if let Some(tail) = after.strip_prefix(stem) {
                    let mut all = hetero.clone();
                    all.extend(std::iter::repeat_n((z, valence), count));
                    open.push((text.len() - tail.len(), all.clone()));
                    if let Some(tail) = tail.strip_prefix('a') {
                        open.push((text.len() - tail.len(), all));
                    }
                }
            }
        }
    }
    out
}

/// «Tristannoxano», «triselenatiano»: una cadena de dos elementos que se alternan, con uno más del primero
/// (P-21.2.3.1).
fn alternating(text: &str) -> Vec<(usize, Sum)> {
    let mut out = Vec::new();
    for end in 2..text.len().min(20) {
        let Some(count) = text.get(..end).and_then(|word| multipliers().get(word)).copied() else { continue };
        for (outer, first, valence) in HETERO {
            let Some(rest) = text[end..].strip_prefix(outer) else { continue };
            for rest in [Some(rest), rest.strip_prefix('a')].into_iter().flatten() {
                for (inner, second, other) in HETERO {
                    let Some(rest) = rest.strip_prefix(inner).and_then(|rest| rest.strip_prefix("an")) else {
                        continue;
                    };
                    let mut sum = Sum::default();
                    sum.atoms[first] += count;
                    sum.atoms[second] += count - 1;
                    sum.atoms[0] = count * valence + (count - 1) * other - 4 * (count - 1);
                    let long = text.len() - rest.len();
                    out.push((long, sum.clone()));
                    if rest.starts_with('e') {
                        out.push((long + 1, sum));
                    }
                }
            }
        }
    }
    out
}

/// «Difosfato», «hipodiarsonoso», «trisulfúrico»: varias veces el ácido de un centro, con un agua menos por
/// cada puente; en «hipo», con un peróxido de hidrógeno menos (P-67.2.1).
fn condensed(text: &str) -> Vec<(usize, Sum)> {
    /// La raíz, su elemento, los hidroxilos y los hidrógenos del centro, y los «=O» de «-ico» y de «-oso».
    type Acid = (&'static str, usize, i16, i16, i16, Option<i16>);
    const ACIDS: [Acid; 15] = [
        ("phosphor", 11, 3, 0, 1, Some(0)),
        ("phosphon", 11, 2, 1, 1, Some(0)),
        ("phosph", 11, 3, 0, 1, Some(0)),
        ("arsor", 12, 3, 0, 1, Some(0)),
        ("arson", 12, 2, 1, 1, Some(0)),
        ("stibor", 13, 3, 0, 1, Some(0)),
        ("stibon", 13, 2, 1, 1, Some(0)),
        ("sulfur", 8, 2, 0, 2, Some(1)),
        ("sulf", 8, 2, 0, 2, Some(1)),
        ("selen", 9, 2, 0, 2, Some(1)),
        ("tellur", 10, 2, 0, 2, Some(1)),
        ("thion", 8, 2, 0, 2, Some(1)),
        ("silic", 15, 4, 0, 0, None),
        ("boron", 19, 2, 1, 0, None),
        ("bor", 19, 3, 0, 0, None),
    ];
    let mut out = Vec::new();
    let (hypo, rest) = match text.strip_prefix("hypo") {
        Some(rest) => (true, rest),
        None => (false, text),
    };
    for end in 2..rest.len().min(20) {
        let Some(count) = rest.get(..end).and_then(|word| multipliers().get(word)).copied() else { continue };
        for (stem, element, hydroxyls, own, high, low) in ACIDS {
            let Some(tail) = rest[end..].strip_prefix(stem) else { continue };
            // «Ditiónico» ya es el ácido con los dos azufres unidos.
            let direct = hypo || stem == "thion";
            if direct && count != 2 {
                continue;
            }
            let endings = [
                ("ic", Some(high), false),
                ("ate", Some(high), true),
                ("ous", low, false),
                ("ite", low, true),
            ];
            for (ending, doubles, salt) in endings {
                // «Disilícico», no «disilicícico».
                let ending = if stem == "silic" && ending == "ic" { "" } else { ending };
                let (Some(doubles), true) = (doubles, tail.starts_with(ending)) else { continue };
                let mut sum = Sum::default();
                let acids = count * hydroxyls - 2 * (count - 1);
                sum.atoms[element] = count;
                sum.atoms[0] = count * own + acids;
                sum.atoms[3] = count * (doubles + hydroxyls) - (count - 1) * if direct { 2 } else { 1 };
                let long = text.len() - tail.len() + ending.len();
                for lost in 0..=if salt { acids } else { 0 } {
                    let mut anion = Sum { charge: -lost, ..sum.clone() };
                    anion.atoms[0] -= lost;
                    out.push((long, anion));
                }
            }
        }
    }
    out
}

/// El átomo que comparten dos anillos unidos por él, que no siempre es un carbono.
fn centred(present: u32, sum: Sum, shared: i16) -> Vec<Sum> {
    let mut all = Sums::from([sum]);
    // «Diespiro[…aziridina-1',9''-purina]»: de dos átomos, uno, o los dos, pueden no ser carbonos.
    for _ in 0..shared.clamp(0, 2) {
        for sum in all.clone() {
            for z in [2, 8, 9, 10, 11, 12, 15, 16, 17, 19].into_iter().filter(|z| present >> z & 1 == 1) {
                let mut other = Sum { loose: true, ..sum.clone() };
                other.atoms[1] += 1;
                other.atoms[z] -= 1;
                all.insert(other);
            }
        }
    }
    all.into_iter().collect()
}

/// Apunta lecturas. Pasado el tope se deja en el acto: juntarlas todas para no usar ninguna llevaba a ciento
/// cincuenta mil en un fosfolípido.
fn put(out: &mut Sums, more: impl IntoIterator<Item = Sum>) -> Result<(), Unread> {
    out.extend(more);
    if out.len() > MANY {
        return Err("demasiadas lecturas".into());
    }
    Ok(())
}

fn from(
    items: Pieces,
    at: usize,
    offset: usize,
    seen: &mut Seen,
    stuck: &mut String,
) -> Result<Rc<Sums>, Unread> {
    if at == items.list.len() {
        return Ok(Rc::new(Sums::from([Sum::default()])));
    }
    if let Some(known) = seen.get(&(at, offset)) {
        return Ok(known.clone());
    }
    let mut out = Sums::new();
    for (item, next, sum, _) in entries(items, at, offset) {
        for more in from(items, item, next, seen, stuck)?.iter() {
            put(&mut out, [more.plus(&sum, 1)])?;
        }
    }
    if let Item::Word(word) = &items.list[at] {
        let rest = &word[offset..];
        for end in 1..=rest.len() {
            let to = if offset + end == word.len() { (at + 1, 0) } else { (at, offset + end) };
            if to.0 == items.list.len() {
                continue;
            }
            // «Bipiridina», «terfenilo»: unidos por enlaces; «espirobi», por un átomo.
            // El tercer número es de lo que se une por un doble enlace: «bi(ciclopentilideno)».
            let joined: &[(i16, i16, i16)] = match &rest[..end] {
                "bi" => &[(2, 0, -2), (2, 0, 4)],
                "ter" => &[(3, 0, -4)],
                "quater" => &[(4, 0, -6)],
                "spirobi" => &[(2, -1, -4)],
                "dispiroter" => &[(3, -2, -8)],
                _ => &[],
            };
            for (times, carbons, hydrogens) in joined.iter().copied() {
                let mut less = Sum { asks: true, ..Sum::default() };
                (less.atoms[1], less.atoms[0]) = (carbons, hydrogens);
                for (item, next, sum, _) in segments(items, to) {
                    for more in from(items, item, next, seen, stuck)?.iter() {
                        put(
                            &mut out,
                            centred(items.present, more.plus(&sum, times).plus(&less, 1), -carbons),
                        )?;
                    }
                }
                for more in from(items, to.0, to.1, seen, stuck)?.iter() {
                    put(
                        &mut out,
                        centred(items.present, Sum::default().plus(more, times).plus(&less, 1), -carbons),
                    )?;
                }
            }
            let Some(times) = multipliers().get(&rest[..end]).copied() else { continue };
            for (item, next, sum, chained) in segments(items, to) {
                for more in from(items, item, next, seen, stuck)?.iter() {
                    if chained {
                        let mut less = Sum::default();
                        less.atoms[0] = -2 * (times - 1);
                        put(&mut out, [more.plus(&sum, times).plus(&less, 1)])?;
                    }
                    put(&mut out, [more.plus(&sum, times)])?;
                }
            }
            // «Oxidiacético»: se repite todo lo que queda.
            for more in from(items, to.0, to.1, seen, stuck)?.iter() {
                put(&mut out, [Sum::default().plus(more, times)])?;
            }
        }
        if out.is_empty() && stuck.is_empty() {
            *stuck = rest.to_owned();
        }
    }
    let out = Rc::new(out);
    seen.insert((at, offset), out.clone());
    Ok(out)
}

/// Lo que puede repetir un multiplicador: de una a cuatro palabras seguidas —«ciclo-hex-il»—, o un
/// paréntesis.
fn segments(items: Pieces, start: (usize, usize)) -> Vec<(usize, usize, Sum, bool)> {
    let mut all = Vec::new();
    let mut open = vec![(start.0, start.1, Sum::default(), false)];
    for step in 0..4 {
        let mut next = Vec::new();
        for (item, offset, sum, _) in &open {
            // Detrás del primero, sólo lo que sigue en la misma palabra.
            if *item == items.list.len() || (step > 0 && *offset == 0) {
                continue;
            }
            for (to, more, one, chained) in entries(items, *item, *offset) {
                next.push((to, more, sum.plus(&one, 1), chained && step == 0));
            }
        }
        all.extend(next.iter().cloned());
        open = next;
    }
    all
}

/// Qué dice el texto frente a la molécula.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Reading {
    /// Alguna lectura cuadra; `hydrogens` si también se contaron los hidrógenos.
    Agrees { hydrogens: bool },
    /// Ninguna, y la palabra o la cuenta que falla.
    Differs(String),
    /// Hay una palabra que no está en la tabla.
    Unread(String),
}

/// Lee `text` y lo compara. `declared` son las configuraciones que hay que decir.
pub fn read_back(m: &Molecule, text: &str, declared: &BTreeMap<Site, String>) -> Reading {
    let plain = flat(text);
    let wanted = match expected(m, declared) {
        Some(wanted) => wanted,
        None => return Reading::Unread("un elemento fuera de la tabla".into()),
    };
    let present = (0..ELEMENTS.len()).filter(|z| wanted.atoms[*z] != 0).fold(0u32, |all, z| all | 1 << z);
    let mut reader = Reader { uneven: Vec::new(), present };
    let sums = reader.items(&plain).and_then(|items| read(Pieces { list: &items, present }));
    if let Some(list) = reader.uneven.first() {
        return Reading::Differs(format!("los localizadores no casan con su multiplicador en «{list}»"));
    }
    let sums = match sums {
        // «Anhídrido acético»: el simétrico se dice una vez (P-65.7.1).
        Ok(mut sums) if plain.contains("anhydride") => {
            let class = plain.rsplit(' ').next().and_then(|word| words().get(word));
            let class = class.and_then(|word| word.sums.first()).cloned().unwrap_or_default();
            let twice: Vec<Sum> = sums.iter().map(|one| one.plus(one, 1).plus(&class, -1)).collect();
            sums.extend(twice);
            sums
        }
        Ok(sums) => sums,
        // Aun sin saber leerlo todo, las configuraciones y los isótopos van entre paréntesis.
        Err(word) => {
            return match marks(&plain) {
                Some((letters, _)) if letters != wanted.letters => {
                    Reading::Differs("las configuraciones escritas no son las declaradas".into())
                }
                Some((_, isotopes)) if isotopes != wanted.isotopes => {
                    Reading::Differs("los isótopos escritos no son los de la molécula".into())
                }
                _ => Reading::Unread(word),
            }
        }
    };
    // «Metil … benzoico»: quien lleva el alcohol delante es un éster, y no acaba en «acid».
    if let Some(words) = outer(&plain).strip_suffix(" acid") {
        if words.split(' ').rev().skip(1).any(|word| word.ends_with("yl")) {
            return Reading::Differs("un éster escrito como ácido".into());
        }
    }
    let lambda = plain.contains('λ');
    let open = m.atoms().iter().any(|atom| atom.radical);
    // «Azuleno-3a(1H)-carboxílico», «naftaleno-4a,8a-diol»: el sufijo pide un hidrógeno de más.
    let bytes = plain.as_bytes();
    let fused = bytes
        .windows(3)
        .any(|w| w[0].is_ascii_digit() && w[1].is_ascii_lowercase() && !w[2].is_ascii_lowercase())
        || plain.contains("H)")
        || plain.contains("}H-");
    // En una cadena de enlazadores —«etano-1,2-diilbis(oximetileno)»— cada enlace lo cuentan los dos.
    let linked =
        ["ylbis", "yltris", "yltetrakis", "yldi", "yltri", "enebis", "enedi", "oxybis", "oxydi", "ylenedi"]
            .iter()
            .any(|one| plain.contains(one))
            || plain.contains("akis(")
            || [')', ']', '}'].iter().any(|end| {
                ["bis", "tris", "di", "tri"].iter().any(|times| plain.contains(&format!("{end}{times}")))
            });
    let loose = |sum: &Sum| sum.loose || lambda || open || linked || (sum.mancude && (sum.asks || fused));
    let heavy = |sum: &Sum| sum.atoms[1..] == wanted.atoms[1..] && sum.charge == wanted.charge;
    let marked = |sum: &Sum| sum.letters == wanted.letters && sum.isotopes == wanted.isotopes;
    // «Octahidroquinoxalina-1,4-dicarboxilato»: dos sufijos en sitios sin hidrógeno piden justo otros dos.
    let paired = plain.contains("hydro")
        && ["-di", "-bis("].iter().any(|one| {
            let at = plain.find(one);
            at.is_some_and(|at| {
                plain[..at].ends_with(|c: char| c.is_ascii_alphanumeric()) && plain[..at].contains(',')
            })
        });
    let pair = |sum: &Sum| paired && sum.mancude && sum.atoms[0] + 2 == wanted.atoms[0];
    let exact = |sum: &&Sum| heavy(sum) && marked(sum) && (sum.atoms[0] == wanted.atoms[0] || pair(sum));
    if sums.iter().any(|sum| exact(&sum)) {
        return Reading::Agrees { hydrogens: true };
    }
    if sums.iter().any(|sum| heavy(sum) && marked(sum) && loose(sum)) {
        return Reading::Agrees { hydrogens: false };
    }
    let why = if !sums.iter().any(|sum| sum.letters == wanted.letters) {
        "las configuraciones escritas no son las declaradas".to_owned()
    } else if !sums.iter().any(|sum| sum.isotopes == wanted.isotopes) {
        "los isótopos escritos no son los de la molécula".to_owned()
    } else if !sums.iter().any(|sum| sum.charge == wanted.charge) {
        "la carga escrita no es la de la molécula".to_owned()
    } else {
        "el texto no suma los átomos de la molécula".to_owned()
    };
    Reading::Differs(why)
}

/// Lo que no va entre paréntesis.
fn outer(text: &str) -> String {
    let (mut own, mut depth) = (String::new(), 0);
    for c in text.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ if depth == 0 => own.push(c),
            _ => {}
        }
    }
    own
}

/// Los heteroátomos que dice una palabra que es un anillo —«tiazol», «benzodioxol»—, en su orden.
fn heteroatoms(word: &str) -> Option<Vec<u8>> {
    let fused = ["benzofuran", "benzopyran", "benzothiophen"].iter().position(|one| word.starts_with(one));
    if let Some(at) = fused {
        return Some(vec![[8, 8, 16][at]]);
    }
    let mut rest = word.strip_prefix("benzo").unwrap_or(word);
    if heteroatom(rest).is_none() {
        rest = word.strip_prefix("benz").unwrap_or(word);
    }
    let mut out = Vec::new();
    while let Some((z, times, after)) = heteroatom(rest) {
        out.extend(std::iter::repeat_n(z, times));
        let ring = |text: &str| RINGS.iter().any(|(end, ..)| text.starts_with(end));
        if ring(after) && heteroatom(after).is_none() {
            return Some(out);
        }
        rest = after.strip_prefix(['a', 'o']).filter(|rest| heteroatom(rest).is_some()).unwrap_or(after);
    }
    None
}

/// «Tiazol» → el azufre, una vez y «azol».
fn heteroatom(text: &str) -> Option<(u8, usize, &str)> {
    let counts = [("di", 2), ("tri", 3), ("tetr", 4), ("tetra", 4), ("pent", 5), ("penta", 5), ("", 1)];
    counts.iter().find_map(|(count, times)| {
        let bare = text.strip_prefix(count)?;
        HETERO.iter().find_map(|(stem, at, _)| Some((ELEMENTS[*at].1, *times, bare.strip_prefix(stem)?)))
    })
}

/// Los superíndices, como cifras corrientes.
fn flat(text: &str) -> String {
    text.chars()
        .map(|c| match c {
            '⁰' => '0',
            '¹' => '1',
            '²' => '2',
            '³' => '3',
            '⁴' => '4',
            '⁵' => '5',
            '⁶' => '6',
            '⁷' => '7',
            '⁸' => '8',
            '⁹' => '9',
            _ => c,
        })
        .collect()
}

fn expected(m: &Molecule, declared: &BTreeMap<Site, String>) -> Option<Sum> {
    let mut sum = Sum::default();
    let place = |z: u8| ELEMENTS.iter().position(|(_, one)| *one == z);
    for (at, atom) in m.atoms().iter().enumerate() {
        if m.is_drawn_hydrogen(at) {
            continue;
        }
        sum.atoms[place(atom.z)?] += 1;
        sum.atoms[0] += m.implicit_hydrogens(at) as i16;
        sum.charge += atom.charge as i16;
        if let Some(mass) = atom.isotope.filter(|mass| *mass != 0) {
            *sum.isotopes.entry((mass as i16, place(atom.z)?)).or_default() += 1;
        }
    }
    for letter in declared.values() {
        sum.letters[LETTERS.iter().position(|one| one == letter)?] += 1;
    }
    Some(sum)
}

/// Las configuraciones y los isótopos, con las veces que se repite cada paréntesis. `None` si alguno
/// admite dos lecturas.
#[allow(clippy::type_complexity)]
fn marks(text: &str) -> Option<([i16; LETTERS.len()], BTreeMap<(i16, usize), i16>)> {
    let mut sum = Sum::default();
    let mut open = vec![(text.to_owned(), 1_i16)];
    while let Some((text, times)) = open.pop() {
        let mut at = 0;
        while let Some(next) = text[at..].find(['(', '[', '{']) {
            let from = at + next;
            let end = closing(&text, from)?;
            let inside = &text[from + 1..end];
            let before: &str = &text[..from];
            let word = &before[before.rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |at| at + 1)..];
            let both: Sums = letters(inside).into_iter().chain(isotopes(inside)).flatten().collect();
            match (!both.is_empty()).then_some(both) {
                Some(found) if found.len() == 1 => sum = sum.plus(found.first()?, times),
                Some(_) => return None,
                None => {
                    let ending = (0..word.len()).find_map(|at| multipliers().get(&word[at..]).copied());
                    // «…bi[…]» repite, pero lleva primas en sus letras.
                    open.push((inside.to_owned(), times * ending.unwrap_or(1)));
                }
            }
            at = end + 1;
        }
    }
    Some((sum.letters, sum.isotopes))
}

/// Mira cada sustituyente del árbol: que el localizador con que se apuntó sea el de un átomo del que
/// cuelga de verdad, y que en el texto vaya delante de él. Devuelve lo que no cuadra.
pub fn anchors(m: &Molecule, root: &Part) -> Vec<String> {
    let mut wrong = Vec::new();
    // «Fenilsulfanilio», «etanaminio»: sin localizador, pero con una sola carga no hay duda de dónde está.
    let charges: Vec<usize> = (0..m.atom_count()).filter(|at| m.atom(*at).charge != 0).collect();
    if let ([only], false) = (&charges[..], root.text.contains(['λ', ' '])) {
        // «Pirilio» y «xantilio» se conservan, y «acetilio» o «propanamidilio» pierden otra cosa.
        let kept =
            ["pyrylium", "xanthylium", "oylium", "onylium", "sulfinylium", "seleninylium", "tellurinylium"]
                .iter()
                .any(|one| root.text.ends_with(one));
        let ending = if root.text.ends_with("ylium") { "ylium" } else { "ium" };
        if root.text.ends_with("ium") && !kept {
            wrong.extend(charged(m, *only, ending, None, 1));
        }
    }
    let mut open = vec![root];
    while let Some(part) = open.pop() {
        open.extend(&part.parts);
        let places: BTreeMap<&str, usize> =
            part.atoms.iter().map(|(atom, at)| (at.as_str(), *atom)).collect();
        // Con dos copias de un esqueleto, el mismo número es de dos átomos; y lo que se repite en un nombre
        // multiplicativo es el propio esqueleto.
        let copies =
            part.parts.iter().any(|one| part.atoms.iter().any(|(atom, _)| one.covers.contains(atom)));
        if places.len() != part.atoms.len() || copies {
            // «4--2-Bromobenzoico» es el progenitor con su salida delante: lo demás va tal cual.
            // La pieza del medio, con lo que cuelga de ella: «[17-(4-carboxi-3-fluorofenil)-…-2,7,12-triil]».
            let linker = part.parts.first().map_or("", |one| &one.text[..]);
            let linker = linker
                .strip_suffix("yl")
                .filter(|stem| ["di", "tri", "tetra"].iter().any(|n| stem.ends_with(n)));
            if let Some(stem) =
                linker.filter(|stem| copies && stem.contains('(') && !part.text.contains(stem))
            {
                wrong.push(format!("«{stem}yl» no está escrito"));
            }
            for one in part.parts.iter().skip(1) {
                // «Metil (2E)-3-prop-2-enoato»: el alcohol va aparte, una vez y con su multiplicador.
                let (alcohol, whole) =
                    one.text.rsplit_once(' ').filter(|it| it.1.ends_with("ate")).unwrap_or(("", &one.text));
                let plain = |text: &str| text.replace('\'', "");
                if alcohol.contains(|c: char| c.is_ascii_digit())
                    && !alcohol.contains(' ')
                    && !plain(&part.text).contains(&plain(alcohol))
                {
                    wrong.push(format!("«{alcohol}» no está escrito"));
                }
                let bare =
                    whole.strip_prefix('(').and_then(|rest| rest.split_once(")-")).map_or(whole, |it| it.1);
                let unit = bare.rsplit_once("--").or(bare.split_once('-')).map_or(bare, |(_, rest)| rest);
                // La clase va aparte: «bis(… acid)», y en el anhídrido, «… anhydride».
                let unit = unit.trim_start_matches('-').trim_end_matches(" acid");
                if copies
                    && !unit.contains(' ')
                    && unit.contains(|c: char| c.is_ascii_digit())
                    && !part.text.contains(unit)
                {
                    wrong.push(format!("«{unit}» no está escrito"));
                }
            }
            continue;
        }
        wrong.extend(endings(m, part, &places));
        let mut same: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        for one in &part.parts {
            // «4-Fluorofenilo» se escribe «4-fluoroanilino»; «metilo», «metoxi».
            let stem = one.text.strip_suffix("phenyl").or(one.text.strip_suffix("yl")).unwrap_or(&one.text);
            let located = stem.contains(|c: char| c.is_ascii_digit() || c == '(');
            if located && !stem.contains(' ') && !stem.contains("--") {
                let linker =
                    ["diyl", "ylene", "triyl", "diylidene"].iter().any(|end| one.text.ends_with(end));
                // «(131I)Yodo» no es compuesto (P-82.2.1).
                let marked = stem.starts_with('(') && stem[1..].starts_with(|c: char| c.is_ascii_digit());
                let marked = marked && !stem[..stem.find(')').unwrap_or(0)].contains('-');
                // El nombre de una rama que se repite, o que cuelga de otra con primas, las cambia.
                let same = part.text.contains(stem);
                let bare = |text: &str| text.replace('\'', "");
                let (whole, sought) = match same {
                    true => (part.text.clone(), stem.to_owned()),
                    false => (bare(&part.text), bare(stem)),
                };
                if !whole.contains(&sought) || (!same && !stem.contains('\'')) {
                    wrong.push(format!("«{}» no está escrito", one.text));
                } else if !linker && !marked && !enclosed(&whole, &sought, &one.text[stem.len()..]) {
                    wrong.push(format!("«{}» no va entre sus paréntesis", one.text));
                }
            }
            // «Metilo», «metoxi», «anilino»: los cortos también tienen que estar.
            let short = one.text.bytes().all(|b| b.is_ascii_lowercase());
            let ring = one.text.strip_suffix("phenyl").filter(|rest| !rest.is_empty());
            let begun = ring.or(one.text.strip_suffix("yl")).unwrap_or(&one.text);
            let contracted = one.text == "phenyl" && ["anil", "benz"].iter().any(|it| part.text.contains(it));
            // «Tolueno», «anisol», «terc-butilo»: los metilos van en la palabra.
            let kept = ["toluen", "xylen", "anisol", "tert-"];
            let implied = one.text.starts_with("meth") && kept.iter().any(|it| part.text.contains(it));
            if short && !part.text.contains(begun) && !contracted && !implied {
                wrong.push(format!("«{}» no está escrito", one.text));
            }
            same.entry(&one.text).or_default().push(&one.at);
            if let Some(atom) = places.get(one.at.as_str()) {
                let hangs =
                    |atom: usize| m.neighbors(atom).iter().any(|near| one.covers.contains(&near.atom));
                // El alcohol de un éster no tiene posición: cuelga de un oxígeno.
                if !hangs(*atom) && part.atoms.iter().any(|(other, _)| hangs(*other)) {
                    wrong.push(format!("«{}» no cuelga de la posición {}", one.text, one.at));
                }
            }
        }
        for (text, labels) in same {
            if let Some(written) = written(&part.text, text, labels.len()) {
                let mut told: Vec<&str> = labels.clone();
                let mut seen: Vec<&str> = written.split(',').collect();
                told.sort_unstable();
                seen.sort_unstable();
                let whole = |one: &&str| is_locant(one);
                // Una rama que une dos sitios se apunta en uno, y la del tioéster, en su número o en la «S».
                let same = told.len() == seen.len() && !matches!(seen[..], ["S" | "O"]);
                if same && told != seen && labels.iter().all(whole) && seen.iter().all(whole) {
                    wrong.push(format!("«{text}» está en {} y se escribe en {written}", labels.join(",")));
                }
            }
        }
    }
    wrong
}

/// Si un sustituyente compuesto va entre paréntesis (P-16.5.1), o es la palabra que abre el nombre de un
/// éster. De `text` se ha quitado `cut`, que en el nombre puede ir contraído: «4-nitroanilino».
fn enclosed(whole: &str, text: &str, cut: &str) -> bool {
    whole.match_indices(text).any(|(at, _)| {
        let before = whole[..at].chars().last();
        let after = &whole[at + text.len()..];
        before.is_none_or(|c| matches!(c, '(' | '[' | '{' | ' '))
            && match cut {
                "" => true,
                "phenyl" => ["phen", "anil", "benz"].iter().any(|one| after.starts_with(one)),
                _ => after.starts_with(|c: char| c.is_ascii_lowercase()),
            }
    })
}

/// Las terminaciones con localizador del propio trozo —«-2-ol», «-1,3-dieno», «-4-carboxílico»—: en
/// esas posiciones tiene que haber lo que dicen.
fn endings(m: &Molecule, part: &Part, places: &BTreeMap<&str, usize>) -> Vec<String> {
    /// El vecino que pide: su número atómico y el orden del enlace.
    const ASKED: [(&str, u8, i32); 22] = [
        ("ol", 8, 1),
        ("one", 8, 2),
        ("amine", 7, 1),
        ("thiol", 16, 1),
        ("thione", 16, 2),
        ("imine", 7, 2),
        ("carboxylic", 6, 1),
        ("carboxylate", 6, 1),
        ("carboxamide", 6, 1),
        ("carbonitrile", 6, 1),
        ("carbaldehyde", 6, 1),
        ("carbohydrazide", 6, 1),
        ("carboxamido", 6, 1),
        ("sulfonic", 16, 1),
        ("sulfonate", 16, 1),
        ("sulfonamide", 16, 1),
        ("sulfonyl", 16, 1),
        ("carbonyl", 6, 1),
        ("ene", 0, 2),
        ("en", 0, 2),
        ("yne", 0, 3),
        ("yn", 0, 3),
    ];
    // Lo de dentro de los paréntesis es de otros trozos.
    let mut own = part.text.clone();
    // Los dobles de un puente no son del esqueleto: «pent[1]eno» cuenta como «pentano».
    while let Some(at) = own.char_indices().find_map(|(at, c)| (c == '[' && bridge(&own[at..])).then_some(at))
    {
        let end = own[at..].find("no").map_or(own.len(), |more| at + more);
        own.replace_range(at..end, "a");
    }
    own = outer(&own);
    // «Acetato de but-2-en-1-ilo»: el alcohol, que va delante, tiene su propia numeración.
    if let Some((alcohol, _)) = own.rsplit_once(' ').filter(|(_, last)| last.ends_with("ate")) {
        own = own[alcohol.len()..].to_owned();
    }
    let hung: BTreeSet<usize> = part.parts.iter().flat_map(|one| one.covers.iter().copied()).collect();
    let place = |label: &str| {
        let digits: String = label.chars().take_while(char::is_ascii_digit).collect();
        (digits.parse::<usize>().unwrap_or(0), label[digits.len()..].to_owned())
    };
    let ring = |atom: usize| m.rings().atom_in_ring[atom];
    let tokens: Vec<&str> = own.split('-').collect();
    let mut wrong = Vec::new();
    // Un hidrógeno indicado o añadido deja a su átomo sin dobles en el esqueleto.
    let flat = |label: &&&str| {
        let Some(atom) = places.get(**label) else { return false };
        let inside = |other: usize| part.atoms.iter().any(|(one, _)| *one == other);
        m.neighbors(*atom).iter().any(|near| m.order(near.bond) > 1 && inside(near.atom))
    };
    for pair in tokens.windows(2) {
        let word = pair[1].split(' ').next().unwrap_or_default();
        let list = pair[0].rsplit(' ').next().unwrap_or_default();
        let labels: Vec<&str> = list.split(',').collect();
        let indicated: Vec<&str> = labels.iter().filter_map(|one| one.strip_suffix('H')).collect();
        // Al quitar los paréntesis, «(…-4-il)oxano» parece «4-oxano».
        let adjacent = part.text.contains(&format!("{list}-{word}"));
        let added = adjacent
            && word.split_once("hydro").is_some_and(|(times, rest)| {
                multipliers().contains_key(times) && !rest.starts_with("xy") && !rest.starts_with("pero")
            });
        // Con «didehidro» se quitan otros: no se echan cuentas.
        let none = Vec::new();
        let bare = match (own.contains("dehydro"), added) {
            (true, _) => &none,
            (_, true) => &labels,
            _ => &indicated,
        };
        if let Some(bad) = bare.iter().find(flat) {
            wrong
                .push(format!("el átomo {bad} tiene un doble enlace y «{list}-{word}» le pone un hidrógeno"));
        }
        if !labels.iter().all(|one| places.contains_key(one)) {
            continue;
        }
        for label in &labels {
            // «Espiro[…-1,6'-[5λ⁵]isoquinolino…]-5'-ilio»: dentro del corchete va sin prima.
            let bound = |text: &str, sign: String| {
                let (_, rest) = text.split_once(&sign)?;
                "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|c| rest.starts_with(c))
            };
            let told = bound(&own, format!("{label}λ"));
            // Ese corchete puede ser de un sustituyente: entonces no se dice nada.
            if told.is_none() && part.text.contains(&format!("[{}λ", label.trim_end_matches('\''))) {
                continue;
            }
            // «-1,1-diuro»: las dos en el mismo átomo.
            let times = labels.iter().filter(|one| *one == label).count() as i32;
            wrong.extend(charged(m, places[label], word, told.map(|bound| bound as i32), times));
        }
        // «1,3-Tiazol»: en esas posiciones, esos átomos y en ese orden.
        let sure = |told: &Vec<u8>| {
            // «Butano-1,4-ditiol» son dos tioles; «1,4-dioxiranilo», dos oxiranilos; «6,13-diazano», un puente.
            let suffix = word.starts_with("dithiol") && labels.iter().all(|one| m.atom(places[*one]).z == 6);
            let other = ["iran", "iren", "azano", "iridin"].iter().any(|one| word.contains(one));
            adjacent
                && !suffix
                && !other
                && told.len() == labels.len()
                && (told.len() > 1 || word.starts_with("benzo"))
        };
        if let Some(told) = heteroatoms(word).filter(sure) {
            let once = labels.iter().collect::<BTreeSet<_>>().len() == labels.len();
            if !once || !labels.iter().zip(&told).all(|(label, z)| m.atom(places[label]).z == *z) {
                wrong.push(format!("los átomos de «{list}-{word}» no están en esas posiciones"));
            }
        }
        // «-2-enoico», «-2,4-dienamida», «-3-enonitrilo».
        let unsaturated = |word: &str| {
            let rest = word
                .strip_prefix("en")
                .map(|rest| (rest, 2))
                .or(word.strip_prefix("yn").map(|rest| (rest, 3)));
            rest.filter(|(rest, _)| rest.starts_with(['o', 'a', 'e'])).map(|(_, order)| ("en", 0, order))
        };
        let asked = |word: &str| ASKED.iter().find(|one| one.0 == word).copied().or(unsaturated(word));
        let times = multipliers();
        let found = asked(word).map(|one| (1, one)).or_else(|| {
            (1..word.len()).find_map(|at| Some((*times.get(word.get(..at)?)?, asked(word.get(at..)?)?)))
        });
        let Some((count, (_, z, order))) = found else { continue };
        // «3H-1,2-Ditiol-5-ilo» es un anillo con dos azufres, no dos tioles.
        if word.ends_with("thiol") && labels.iter().any(|one| m.atom(places[*one]).z != 6) {
            continue;
        }
        if count as usize != labels.len() {
            wrong.push(format!("«{list}-{word}» no lleva tantos localizadores como dice"));
            continue;
        }
        let good = |label: &&str| {
            let atom = places[*label];
            let asked = labels.iter().filter(|one| *one == label).count();
            let fitting = m.neighbors(atom).iter().filter(|near| {
                let right = m.order(near.bond) == order;
                match part.atoms.iter().find(|(one, _)| *one == near.atom) {
                    // «But-2-eno»: el doble va a otro átomo del esqueleto, y éste es el más bajo.
                    // En un anillo puede cerrar, o ser otro reparto de los mismos dobles.
                    Some((_, far)) => {
                        z == 0 && if ring(atom) { true } else { right && place(far) > place(label) }
                    }
                    // Lo que ya cuenta un sustituyente no es del sufijo.
                    None => z != 0 && m.atom(near.atom).z == z && right && !hung.contains(&near.atom),
                }
            });
            // «-3,3-dicarboxamida» pide dos en el mismo átomo.
            fitting.count() >= if z == 0 { 1 } else { asked }
        };
        if let Some(bad) = labels.iter().find(|label| !good(label)) {
            wrong.push(format!("en la posición {bad} no hay lo que dice «{word}»"));
        }
    }
    wrong
}

/// «-ilio» y «-uro» quitan un enlace al átomo; «-io» y «-uiuro» se lo añaden. Se cuentan los que tiene,
/// que es lo que distingue una cosa de otra cuando los hidrógenos del texto no se saben contar.
fn charged(m: &Molecule, atom: usize, word: &str, told: Option<i32>, times: i32) -> Option<String> {
    let count = (1..word.len()).find(|at| {
        // «λ⁵-…»: una palabra puede no ser de letras de un octeto.
        word.get(..*at).is_some_and(|times| multipliers().contains_key(times)) && word.len() - at > 2
    });
    let bare = [Some(word), count.map(|at| &word[at..])];
    let (ending, charge, more) = [("ylium", 1, -1), ("ium", 1, 1), ("ide", -1, -1), ("uide", -1, 1)]
        .into_iter()
        .find(|(ending, ..)| bare.contains(&Some(*ending)))?;
    let usual = told.or(match m.atom(atom).z {
        9 | 17 | 35 | 53 | 85 => Some(1),
        8 | 16 | 34 | 52 | 84 => Some(2),
        5 | 7 | 13 | 15 | 31 | 33 | 49 | 51 | 81 | 83 => Some(3),
        6 | 14 | 32 | 50 | 82 => Some(4),
        _ => None,
    })?;

    // Un hidrógeno dibujado ya va entre los implícitos.
    let heavy = m.neighbors(atom).iter().filter(|near| !m.is_drawn_hydrogen(near.atom));
    let bonds = heavy.map(|near| m.order(near.bond)).sum::<i32>() + m.implicit_hydrogens(atom);
    let fits = m.atom(atom).charge == charge * times && bonds == usual + more * times;
    (!fits).then(|| format!("el átomo no tiene los enlaces que pide «{ending}»"))
}

/// La lista de localizadores que hay delante de `text` dentro de `whole`, si aparece una sola vez.
fn written<'a>(whole: &'a str, text: &str, times: usize) -> Option<&'a str> {
    // «1-Metil-4-(fenoximetil)»: el segundo metilo es de otro trozo.
    let outside = |at: usize| {
        let front = whole[..at].trim_end_matches(['(', '[', '{']);
        let count = |signs: [char; 3]| front.matches(signs).count();
        count(['(', '[', '{']) == count([')', ']', '}'])
    };
    // Ni «etilo» está en «trimetilo».
    let whole_word = |at: usize| times > 1 || !whole[..at].ends_with(|c: char| c.is_ascii_lowercase());
    let mut found = whole.match_indices(text).filter(|(at, _)| outside(*at) && whole_word(*at));
    let (at, _) = found.next()?;
    if found.next().is_some() {
        return None;
    }
    let before = whole[..at].trim_end_matches(['(', '[', '{']);
    let word = |n: usize| (number(n), format!("{}kis", number(n)));
    let before = match times {
        1 => before,
        2 => before.strip_suffix("bis").or(before.strip_suffix("di"))?,
        3 => before.strip_suffix("tris").or(before.strip_suffix("tri"))?,
        n => before.strip_suffix(word(n).1.as_str()).or(before.strip_suffix(word(n).0.as_str()))?,
    };
    let before = before.strip_suffix('-')?;
    let from =
        before.rfind(|c: char| !(c.is_ascii_alphanumeric() || matches!(c, ',' | '\'' | '^' | '{' | '}')));
    let list = &before[from.map_or(0, |at| at + before[at..].chars().next().map_or(1, char::len_utf8))..];
    (!list.is_empty() && list.split(',').all(is_locant)).then_some(list)
}
