//! Los números que se siguen estorbando después de la búsqueda de [`crate::numbering`], resueltos juntos.
//!
//! Aquí no hay cajas: cada número lleva la tinta de sus cifras en una cuadrícula de un cuarto de punto, y sus
//! sitios son los de esa cuadrícula donde no toca lo dibujado y queda más cerca de su átomo que de otro. Los
//! choques se deshacen entre todos: quien choca va a donde menos estorba, y el choque que se repite pesa más
//! la próxima vez, así que al final se aparta quien tiene alternativa. El trabajo se cuenta, no se cronometra:
//! el mismo documento da siempre lo mismo.

use std::collections::BTreeMap;

use chemuson_document::Point;
use kurbo::{BezPath, Rect, Shape, Vec2};

/// El lado de la cuadrícula, en puntos.
const CELL: f64 = 0.25;
/// Lo que se ensancha lo dibujado para decir que un número lo toca, lo roza, está justo o respira.
const MARGINS: [f64; 4] = [0.0, 0.1, 0.25, 0.6];
/// Lo que cuesta quedarse en cada uno de los tres últimos. Rozar, sólo si no hay otra cosa.
const TIERS: [f64; 3] = [60.0, 4.0, 0.5];
/// Dos números cuyas cajas se montan sin tocarse la tinta: se leen peor.
const BOXED: f64 = 3.0;
const CLOSE: f64 = 0.3;
/// Lo que se separan, como poco, dos números: con menos, «4» y «5» se leen «45».
const AIR: f64 = 0.6;
/// Un número es de su átomo sin duda si su distancia a él no pasa de esta parte de la distancia al siguiente.
pub(crate) const CLEAR: f64 = 0.92;
/// Entre eso y esto se acepta si en otro sitio pisaría algo. Más allá, no es un sitio.
const OWN: f64 = 0.97;
/// Lo que cuesta quedarse en medio: más que cualquier gusto y menos que pisar.
const VAGUE: f64 = 50.0;
/// Lo que cuesta que dos números se lean como uno.
const MERGED: f64 = 20.0;
/// Lo que cuenta la duda, en celdas pisadas.
const DOUBTFUL: u32 = 400;
/// Sitios que se guardan de cada número, uno por punto cuadrado.
const SITES: usize = 400;
/// Parejas de sitios que se comparan como mucho en una hoja.
const WORK: usize = 200_000;

/// Lo que hace falta saber de un número.
pub(crate) struct Tag<'a> {
    pub origin: Point,
    /// Su tinta, con el centro en el origen de coordenadas.
    pub ink: BezPath,
    pub place: Point,
    pub usual: Point,
    pub least: f64,
    pub reach: f64,
    pub others: &'a [Point],
    /// Los tramos dibujados cerca: de dónde a dónde y la mitad de su grueso.
    pub lines: Vec<(Point, Point, f64)>,
    pub fills: Vec<&'a BezPath>,
    pub labels: &'a [Rect],
    /// Con la búsqueda de siempre no quedó bien.
    pub bad: bool,
}

/// Un trozo seguido de una fila de tinta.
#[derive(Clone, Copy)]
struct Run {
    row: i32,
    start: i32,
    length: i32,
}

/// Un trozo de cuadrícula, a bit por celda. La celda `i` tiene su centro en `(i + ½)·CELL`.
#[derive(Clone)]
struct Map {
    x: i32,
    y: i32,
    words: usize,
    rows: Vec<u64>,
}

impl Map {
    fn new(area: Rect) -> Map {
        let (x, y) = ((area.x0 / CELL).floor() as i32 - 1, (area.y0 / CELL).floor() as i32 - 1);
        let words = ((area.width() / CELL) as usize + 4).div_ceil(64) + 1;
        let high = (area.height() / CELL) as usize + 4;
        Map { x, y, words, rows: vec![0; words * high] }
    }

    fn high(&self) -> usize {
        self.rows.len() / self.words
    }

    /// Marca el interior de una figura: en cada fila, lo que queda entre sus cruces.
    fn fill(&mut self, path: &BezPath) {
        let (mut start, mut last) = (kurbo::Point::ZERO, kurbo::Point::ZERO);
        let mut lines = Vec::new();
        kurbo::flatten(path.iter(), 0.03, |element| match element {
            kurbo::PathEl::MoveTo(to) => {
                lines.push((last, start));
                (start, last) = (to, to);
            }
            kurbo::PathEl::LineTo(to) => {
                lines.push((last, to));
                last = to;
            }
            _ => {
                lines.push((last, start));
                last = start;
            }
        });
        lines.push((last, start));
        let mut cuts = vec![Vec::new(); self.high()];
        for (a, b) in lines {
            let (turn, top, bottom) = if a.y <= b.y { (1, a, b) } else { (-1, b, a) };
            for (row, cuts) in cuts.iter_mut().enumerate().take(self.row(bottom.y)).skip(self.row(top.y)) {
                let t = ((f64::from(self.y) + row as f64 + 0.5) * CELL - top.y) / (bottom.y - top.y);
                cuts.push((top.x + (bottom.x - top.x) * t, turn));
            }
        }
        for (row, mut cuts) in cuts.into_iter().enumerate() {
            cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut winding = 0;
            for pair in cuts.windows(2) {
                winding += pair[0].1;
                if winding != 0 {
                    self.run(row, pair[0].0, pair[1].0);
                }
            }
        }
    }

    fn square(&mut self, area: Rect) {
        for row in self.row(area.y0)..self.row(area.y1).min(self.high()) {
            self.run(row, area.x0, area.x1);
        }
    }

    /// La primera fila con el centro a esa altura o más abajo.
    fn row(&self, y: f64) -> usize {
        (y / CELL - 0.5 - f64::from(self.y)).ceil().max(0.0) as usize
    }

    /// Marca una fila de `from` a `to`, en puntos: las celdas que tienen el centro dentro.
    fn run(&mut self, row: usize, from: f64, to: f64) {
        let column = |v: f64| (v / CELL - 0.5 - f64::from(self.x)).ceil().max(0.0) as usize;
        let (start, end) = (column(from), column(to).min(self.words * 64));
        let line = &mut self.rows[row * self.words..][..self.words];
        let mut at = start;
        while at < end {
            let bit = at % 64;
            let many = (64 - bit).min(end - at);
            line[at / 64] |= (u64::MAX >> (64 - many)) << bit;
            at += many;
        }
    }

    /// Marca lo que queda a menos de `wide` de un tramo. Es convexo: en cada fila, un solo trozo.
    fn stroke(&mut self, a: Point, b: Point, wide: f64) {
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let long = dx.hypot(dy).max(1e-9);
        let side = (-dy / long * wide, dx / long * wide);
        let corners = [
            (a.x + side.0, a.y + side.1),
            (b.x + side.0, b.y + side.1),
            (b.x - side.0, b.y - side.1),
            (a.x - side.0, a.y - side.1),
        ];
        let (top, bottom) = (self.row(a.y.min(b.y) - wide), self.row(a.y.max(b.y) + wide).min(self.high()));
        for row in top..bottom {
            let y = (f64::from(self.y) + row as f64 + 0.5) * CELL;
            let (mut from, mut to) = (f64::MAX, f64::MIN);
            for end in [a, b] {
                let half = wide * wide - (y - end.y) * (y - end.y);
                if half >= 0.0 {
                    (from, to) = (from.min(end.x - half.sqrt()), to.max(end.x + half.sqrt()));
                }
            }
            for at in 0..4 {
                let (p, q) = (corners[at], corners[(at + 1) % 4]);
                if (p.1 <= y) != (q.1 <= y) {
                    let x = p.0 + (q.0 - p.0) * (y - p.1) / (q.1 - p.1);
                    (from, to) = (from.min(x), to.max(x));
                }
            }
            self.run(row, from, to);
        }
    }

    fn has(&self, cell: (i32, i32)) -> bool {
        let (column, row) = ((cell.0 - self.x) as usize, (cell.1 - self.y) as usize);
        self.rows.get(row * self.words + column / 64).is_some_and(|word| word >> (column % 64) & 1 == 1)
    }

    /// Las celdas donde no se puede poner `ink` sin tocar esto: todas a la vez.
    fn blocked(&self, runs: &[Run]) -> Map {
        let mut out = Map { rows: vec![0; self.rows.len()], ..*self };
        let (words, high) = (self.words, self.high() as i32);
        // Lo dibujado, alargado hacia la izquierda tanto como cada trozo: muchos miden lo mismo.
        let (mut wide, mut done) = (self.rows.clone(), 1);
        for run in runs {
            while done < run.length {
                let step = done.min(run.length - done);
                wide.chunks_exact_mut(words).for_each(|row| slide(row, step));
                done += step;
            }
            // La tinta que empieza en `start` cae aquí cuando el centro está `start` celdas antes.
            for line in (-run.row).max(0)..(high - run.row).min(high) {
                let source = &wide[(line + run.row) as usize * words..][..words];
                shifted(source, run.start, &mut out.rows[line as usize * words..][..words]);
            }
        }
        out
    }

    /// Un dibujo como trozos de fila, del más corto al más largo.
    fn pieces(&self) -> Vec<Run> {
        let row = |at: usize| {
            let run = move |(start, length)| Run { row: self.y + at as i32, start: self.x + start, length };
            self.runs(at).into_iter().map(run)
        };
        let mut out: Vec<Run> = (0..self.high()).flat_map(row).collect();
        out.sort_by_key(|run| (run.length, run.row, run.start));
        out
    }

    /// El mismo dibujo con una celda más por cada lado.
    fn fat(&self) -> Map {
        let (words, high) = (self.words + 1, self.high() + 2);
        let mut out = Map { x: self.x - 1, y: self.y - 1, words, rows: vec![0; words * high] };
        for (at, row) in self.rows.chunks_exact(self.words).enumerate() {
            for (down, by) in [(1, 0), (1, -1), (1, -2), (0, -1), (2, -1)] {
                shifted(row, by, &mut out.rows[(at + down) * words..][..words]);
            }
        }
        out
    }

    /// Los trozos seguidos de una fila.
    fn runs(&self, row: usize) -> Vec<(i32, i32)> {
        let line = &self.rows[row * self.words..][..self.words];
        let (mut out, mut from) = (Vec::new(), None);
        for column in 0..=(self.words * 64) as i32 {
            let set =
                (column as usize) < self.words * 64 && line[column as usize / 64] >> (column % 64) & 1 == 1;
            match (set, from) {
                (true, None) => from = Some(column),
                (false, Some(start)) => {
                    out.push((start, column - start));
                    from = None;
                }
                _ => {}
            }
        }
        out
    }

    /// Cuántas celdas comparten, con `other` corrido `(dx, dy)` celdas; se deja de contar en `most`.
    fn shared(&self, other: &Map, (dx, dy): (i32, i32), most: u32) -> u32 {
        let (left, top) = (other.x + dx - self.x, other.y + dy - self.y);
        let mut count = 0;
        for row in 0..other.high() {
            let at = top + row as i32;
            if at < 0 || at as usize >= self.high() {
                continue;
            }
            let mine = &self.rows[at as usize * self.words..][..self.words];
            for (word, bits) in other.rows[row * other.words..][..other.words].iter().enumerate() {
                if *bits == 0 {
                    continue;
                }
                let from = left + word as i32 * 64;
                let (index, shift) = (from.div_euclid(64), from.rem_euclid(64));
                let get = |i: i32| if i < 0 { 0 } else { mine.get(i as usize).copied().unwrap_or(0) };
                count += (get(index) & (bits << shift)).count_ones();
                if shift > 0 {
                    count += (get(index + 1) & (bits >> (64 - shift))).count_ones();
                }
            }
            if count >= most {
                return count;
            }
        }
        count
    }
}

/// Añade a cada bit los que tiene `by` celdas a la derecha; `by` es menos que una palabra.
fn slide(row: &mut [u64], by: i32) {
    let (words, by) = ((by / 64) as usize, by % 64);
    for at in 0..row.len() {
        let get = |i: usize| row.get(i).copied().unwrap_or(0);
        let high = if by > 0 { get(at + words + 1) << (64 - by) } else { 0 };
        row[at] |= get(at + words) >> by | high;
    }
}

/// Añade a `out` la fila `row` corrida `by` celdas a la izquierda, o a la derecha si es negativo.
fn shifted(row: &[u64], by: i32, out: &mut [u64]) {
    let (words, by) = (by.div_euclid(64), by.rem_euclid(64));
    let get = |i: i32| if i < 0 { 0 } else { row.get(i as usize).copied().unwrap_or(0) };
    let mut low = get(words);
    for (at, word) in out.iter_mut().enumerate() {
        let high = get(at as i32 + words + 1);
        *word |= if by > 0 { low >> by | high << (64 - by) } else { low };
        low = high;
    }
}

/// La tinta de un número, y la misma con una celda de holgura.
struct Ink {
    thin: Map,
    fat: Map,
}

/// La tinta de un número, con su centro en `offset`, que es menos que una celda.
fn glyphs(ink: &BezPath, offset: Vec2) -> Ink {
    let moved = kurbo::Affine::translate(offset) * ink;
    let area = moved.bounding_box();
    let mut map = Map::new(area);
    map.fill(&moved);
    Ink { fat: map.fat(), thin: map }
}

/// Un sitio: el centro del número, en celdas enteras salvo el que ya tenía.
#[derive(Clone, Copy)]
struct Site {
    center: Point,
    cell: (i32, i32),
    /// Con qué tinta: en la cuadrícula, la del sitio de partida, o corrida media celda.
    mask: usize,
    soft: f64,
    /// Celdas de tinta que pisa de lo dibujado.
    hits: u32,
}

impl Site {
    fn on(cell: (i32, i32), mask: usize) -> Site {
        let (x, y) = HALVES[mask];
        let center = Point::new((f64::from(cell.0) + x) * CELL, (f64::from(cell.1) + y) * CELL);
        Site { center, cell, mask, soft: 0.0, hits: 0 }
    }
}

/// Lo corrida que va cada tinta; la segunda es la del sitio de partida.
const HALVES: [(f64, f64); 5] = [(0.0, 0.0), (0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5)];

struct Piece<'a> {
    tag: &'a Tag<'a>,
    size: Vec2,
    at: Site,
    /// Su tinta: en la cuadrícula, en el sitio de partida y, si hace falta mirar más fino, entre celdas.
    inks: Vec<Ink>,
    /// No cabe en ningún sitio, ni aunque estuviera solo.
    hopeless: bool,
    around: Option<[Map; MARGINS.len()]>,
    sites: Option<Vec<Site>>,
    moved: usize,
}

impl<'a> Piece<'a> {
    fn new(tag: &'a Tag<'a>) -> Piece<'a> {
        let ink = tag.ink.bounding_box();
        let (x, y) = (tag.place.x / CELL, tag.place.y / CELL);
        let at = Site {
            center: tag.place,
            cell: (x.floor() as i32, y.floor() as i32),
            mask: 1,
            soft: 0.0,
            hits: 0,
        };
        let size = Vec2::new(ink.width(), ink.height());
        Piece { tag, size, at, inks: Vec::new(), hopeless: false, around: None, sites: None, moved: 0 }
    }

    /// La tinta de las cifras, en la cuadrícula.
    fn inked(&mut self) {
        if !self.inks.is_empty() {
            return;
        }
        let place = self.tag.place;
        let offset = |v: f64| v - (v / CELL).floor() * CELL;
        let first = Vec2::new(offset(place.x), offset(place.y));
        self.inks = vec![glyphs(&self.tag.ink, Vec2::ZERO), glyphs(&self.tag.ink, first)];
    }

    /// Lo dibujado a su alrededor. A quien ya estaba bien no le hace falta hasta que se mueve.
    fn ready(&mut self) {
        self.inked();
        if self.around.is_some() {
            return;
        }
        let far = self.tag.reach + self.size.hypot();
        let window = Rect::from_center_size((self.tag.origin.x, self.tag.origin.y), (2.0 * far, 2.0 * far));
        let blank = Map::new(window);
        let mut maps = MARGINS.map(|_| blank.clone());
        for (map, margin) in maps.iter_mut().zip(MARGINS) {
            for (a, b, half) in &self.tag.lines {
                map.stroke(*a, *b, half + margin);
            }
            for path in &self.tag.fills {
                if margin == MARGINS[0] {
                    map.fill(path);
                }
            }
            for label in self.tag.labels {
                map.square(label.inflate(margin, margin));
            }
        }
        // El relleno de una figura no se ensancha: su contorno ya está entre los tramos.
        let [solid, rest @ ..] = &mut maps;
        for map in rest {
            map.rows.iter_mut().zip(&solid.rows).for_each(|(word, more)| *word |= more);
        }
        self.around = Some(maps);
        self.at = self.weigh(self.at);
    }

    fn mask(&self, site: &Site) -> Option<&Ink> {
        self.inks.get(site.mask)
    }

    /// Lo que cuesta un sitio sin contar los otros números, y la tinta que pisa.
    fn weigh(&self, mut site: Site) -> Site {
        let (Some(ink), Some(around)) = (self.mask(&site), self.around.as_ref()) else { return site };
        site.hits = around[0].shared(&ink.thin, site.cell, u32::MAX);
        // No saber de quién es es un fallo tan malo como pisar algo.
        site.hits += if self.ours(site.center) { 0 } else { DOUBTFUL };
        let tier = (1..MARGINS.len()).find(|at| around[*at].shared(&ink.thin, site.cell, 1) > 0);
        self.taste(site, tier)
    }

    /// Lo que cuesta un sitio que no pisa nada, según lo justo que esté.
    fn taste(&self, mut site: Site, tier: Option<usize>) -> Site {
        let own = site.center.distance(self.tag.origin);
        let nearest =
            self.tag.others.iter().map(|other| other.distance(site.center)).fold(f64::MAX, f64::min);
        let size = self.size.hypot();
        // Del todo suyo hasta siete décimas; a partir de ahí, cada vez menos claro.
        site.soft = if own > CLEAR * nearest { VAGUE } else { 0.0 }
            + tier.map_or(0.0, |tier| TIERS[tier - 1])
            + 4.0 * (own / nearest - 0.7).max(0.0)
            + 0.5 * (own - self.tag.least).max(0.0) / size
            + 0.05 * site.center.distance(self.tag.usual) / size;
        site
    }

    /// Si un número puesto ahí es, sin duda, de su átomo.
    fn ours(&self, p: Point) -> bool {
        let far = |a: Point| (p.x - a.x) * (p.x - a.x) + (p.y - a.y) * (p.y - a.y);
        let own = far(self.tag.origin);
        self.tag.others.iter().all(|other| own <= OWN * OWN * far(*other))
    }

    /// Los sitios donde no pisa nada y es suyo, con esa tinta: el mejor de cada punto cuadrado.
    fn free(&self, squares: &[(f64, i32, i32)], mask: usize) -> Vec<Site> {
        let Some((ink, around)) = self.inks.get(mask).zip(self.around.as_ref()) else { return Vec::new() };
        let runs = ink.thin.pieces();
        // Con margen basta una fila de cada dos: lo ensanchado tapa las otras.
        let half: Vec<Run> = runs.iter().filter(|run| run.row % 2 == 0).copied().collect();
        let [solid, rest @ ..] = around;
        let solid = solid.blocked(&runs);
        let rest = rest.each_ref().map(|map| map.blocked(&half));
        let best = |(_, x, y): &(f64, i32, i32)| {
            let cells = (0..16).map(|step| (x * 4 + step % 4, y * 4 + step / 4));
            let free = cells.filter(|cell| !solid.has(*cell)).map(|cell| Site::on(cell, mask));
            let sites = free.filter(|site| self.ours(site.center)).map(|site| {
                let tier = rest.iter().position(|map| map.has(site.cell)).map(|at| at + 1);
                self.taste(site, tier)
            });
            sites.min_by(|a, b| a.soft.total_cmp(&b.soft))
        };
        squares.iter().filter_map(best).take(SITES).collect()
    }

    /// Sus sitios, del mejor al peor: el mejor de cada punto cuadrado. Si en ninguno cabe, los que menos pisan.
    fn sites(&mut self) -> &[Site] {
        self.ready();
        if self.sites.is_none() {
            let (origin, reach) = (self.tag.origin, self.tag.reach);
            let span = reach.ceil() as i32;
            let corner = (origin.x.floor() as i32, origin.y.floor() as i32);
            let mut squares: Vec<(f64, i32, i32)> = (-span..=span)
                .flat_map(|y| (-span..=span).map(move |x| (x, y)))
                .map(|(x, y)| (corner.0 + x, corner.1 + y))
                .map(|(x, y)| (origin.distance(Point::new(f64::from(x) + 0.5, f64::from(y) + 0.5)), x, y))
                .filter(|square| square.0 <= reach)
                .collect();
            squares.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
            let (mut free, mut taken) = (self.free(&squares, 0), Vec::new());
            // Un hueco tan justo que sólo se acierta entre celda y celda.
            for (mask, half) in HALVES.iter().enumerate().skip(2).filter(|_| free.is_empty()) {
                if self.inks.len() <= mask {
                    self.inks.push(glyphs(&self.tag.ink, Vec2::new(half.0 * CELL, half.1 * CELL)));
                }
                taken.extend(self.free(&squares, mask));
            }
            free.append(&mut taken);
            self.hopeless = free.is_empty();
            if self.hopeless {
                let cells = squares.iter().map(|(_, x, y)| (x * 4, y * 4)).map(|cell| Site::on(cell, 0));
                free = cells.filter(|site| self.ours(site.center)).map(|site| self.weigh(site)).collect();
                free.sort_by(|a, b| a.hits.cmp(&b.hits).then(a.soft.total_cmp(&b.soft)));
                free.truncate(SITES / 4);
            }
            free.push(self.weigh(Site { soft: 0.0, ..Piece::new(self.tag).at }));
            free.sort_by(|a, b| a.soft.total_cmp(&b.soft));
            self.sites = Some(free);
        }
        self.sites.as_deref().unwrap_or_default()
    }
}

/// Dos números en el mismo renglón con menos hueco que un espacio: «18» y «1» se leen «181».
pub(crate) fn merged(a: Point, a_size: Vec2, b: Point, b_size: Vec2) -> bool {
    let high = a_size.y.min(b_size.y);
    let gap = (a.x - b.x).abs() - (a_size.x + b_size.x) / 2.0;
    (a.y - b.y).abs() < 0.35 * high && gap < 0.4 * high
}

/// Cuánto se estorban dos números: si se tocan, y lo que molesta que estén cerca.
fn between(a: &Piece, here: &Site, b: &Piece, there: &Site) -> (bool, f64) {
    let across = (here.center.x - there.center.x).abs() - (a.size.x + b.size.x) / 2.0;
    let along = (here.center.y - there.center.y).abs() - (a.size.y + b.size.y) / 2.0;
    match across.max(along) {
        gap if gap >= 0.0 && merged(here.center, a.size, there.center, b.size) => return (false, MERGED),
        gap if gap >= AIR => return (false, 0.0),
        gap if gap >= 0.0 => return (false, CLOSE),
        _ => {}
    }
    let (Some(ink), Some(other)) = (a.mask(here), b.mask(there)) else { return (true, BOXED) };
    // Se tocan también si no queda ni una celda entre los dos.
    let apart = (there.cell.0 - here.cell.0, there.cell.1 - here.cell.1);
    let touch = ink.fat.shared(&other.thin, apart, 1) > 0;
    (touch, BOXED)
}

struct Sheet<'a> {
    pieces: Vec<Piece<'a>>,
    rivals: Vec<Vec<usize>>,
    /// Lo que pesa cada choque entre dos números: uno, y uno más cada vez que se atasca.
    weights: BTreeMap<(usize, usize), f64>,
    work: usize,
    /// Con quién se toca cada uno.
    touches: Vec<Vec<usize>>,
}

impl Sheet<'_> {
    fn touching(&self, one: usize) -> Vec<usize> {
        let piece = &self.pieces[one];
        let touches = |other: &usize| {
            let other = &self.pieces[*other];
            between(piece, &piece.at, other, &other.at).0
        };
        self.rivals[one].iter().copied().filter(touches).collect()
    }

    /// Con cuántos números se leería junto.
    fn merges(&self, one: usize) -> usize {
        let piece = &self.pieces[one];
        let near = self.rivals[one].iter().map(|other| &self.pieces[*other]);
        near.filter(|other| merged(piece.at.center, piece.size, other.at.center, other.size)).count()
    }

    /// Los que pisan algo.
    fn conflicts(&self) -> Vec<usize> {
        let wrong = |one: &usize| {
            let held = self.touches[*one].iter().any(|other| !self.pieces[*other].hopeless);
            !self.pieces[*one].hopeless && (self.pieces[*one].at.hits > 0 || held)
        };
        (0..self.pieces.len()).filter(wrong).collect()
    }

    /// Lleva un número a un sitio y apunta a quién toca ahora.
    fn put(&mut self, one: usize, site: Site) {
        self.pieces[one].at = site;
        for other in std::mem::take(&mut self.touches[one]) {
            self.touches[other].retain(|old| *old != one);
        }
        let now = self.touching(one);
        now.iter().for_each(|other| self.touches[*other].push(one));
        self.touches[one] = now;
    }

    fn weight(&self, one: usize, two: usize) -> f64 {
        self.weights.get(&(one.min(two), one.max(two))).copied().unwrap_or(1.0)
    }

    /// Prepara a un número y a los que podría tocar.
    fn open(&mut self, one: usize) {
        self.pieces[one].sites();
        for other in &self.rivals[one] {
            self.pieces[*other].inked();
        }
    }

    /// El sitio que menos cuesta con los demás quietos. Un choque cuenta mil veces lo que cuesta el gusto.
    fn best(&mut self, one: usize, anywhere: bool) -> Option<(f64, Site)> {
        const HARD: f64 = 1000.0;
        self.open(one);
        let piece = &self.pieces[one];
        let here = piece.at;
        let mut best: Option<(f64, Site)> = None;
        for site in piece.sites.as_deref().unwrap_or_default() {
            if best.as_ref().is_some_and(|(least, _)| site.soft >= *least) {
                break;
            }
            let same = site.cell == here.cell && site.mask == here.mask;
            if same && !anywhere {
                continue;
            }
            let mut cost =
                site.soft + if site.hits > 0 { HARD * (2.0 + f64::from(site.hits) / 50.0) } else { 0.0 };
            for other in &self.rivals[one] {
                if best.as_ref().is_some_and(|(least, _)| cost >= *least) {
                    break;
                }
                self.work = self.work.saturating_sub(1);
                let rival = &self.pieces[*other];
                let (touch, soft) = between(piece, site, rival, &rival.at);
                // A quien no cabe en ninguna parte no se le guarda el sitio: va el último.
                let lost = rival.hopeless && !piece.hopeless;
                // Y él, antes que estropear también a otro, pisa el dibujo.
                let hard = if piece.hopeless { 8.0 * HARD } else { HARD };
                cost += soft + if touch && !lost { hard * self.weight(one, *other) } else { 0.0 };
            }
            if best.as_ref().is_none_or(|(least, _)| cost < *least - 1e-9) {
                best = Some((cost, *site));
            }
        }
        best
    }

    fn solve(&mut self) {
        let start = self.conflicts();
        // Los sitios de cada uno no dependen de los demás: se buscan a la vez en varios hilos, y da lo mismo.
        let mut ready: Vec<&mut Piece> = (self.pieces.iter_mut().enumerate())
            .filter(|(one, _)| start.contains(one))
            .map(|(_, piece)| piece)
            .collect();
        let hands = std::thread::available_parallelism().map_or(1, |hands| hands.get().min(8));
        let share = ready.len().div_ceil(hands).max(1);
        std::thread::scope(|scope| {
            for part in ready.chunks_mut(share) {
                scope.spawn(move || {
                    for piece in part {
                        piece.sites();
                    }
                });
            }
        });
        let keep = |sheet: &Self| -> Vec<Site> { sheet.pieces.iter().map(|piece| piece.at).collect() };
        let (mut least, mut kept) = (start.len(), keep(self));
        for turn in 1..=40 * start.len() + 200 {
            let wrong = self.conflicts();
            if wrong.len() < least {
                (least, kept) = (wrong.len(), keep(self));
            }
            // Le toca a quien lleva más tiempo quieto.
            let next = wrong.iter().copied().min_by_key(|one| (self.pieces[*one].moved, *one));
            let Some(one) = next.filter(|_| self.work > 0) else { break };
            self.pieces[one].moved = turn;
            for other in self.touches[one].clone() {
                *self.weights.entry((one.min(other), one.max(other))).or_insert(1.0) += 1.0;
            }
            if let Some((_, site)) = self.best(one, false) {
                self.put(one, site);
            }
        }
        kept.into_iter().enumerate().for_each(|(one, site)| self.put(one, site));
        for one in 0..self.pieces.len() {
            if let Some((_, site)) = self.pieces[one].hopeless.then(|| self.best(one, true)).flatten() {
                self.put(one, site);
            }
        }
        // Ya sin choques, cada uno de los que se han movido vuelve a donde queda mejor.
        self.weights.clear();
        for _ in 0..3 {
            let mut still = true;
            for one in 0..self.pieces.len() {
                let piece = &self.pieces[one];
                let fine = piece.at.mask == 1 && piece.at.soft < VAGUE && self.merges(one) == 0;
                if fine || piece.at.hits > 0 {
                    continue;
                }
                self.work = self.work.max(1);
                let old = self.pieces[one].at;
                if let Some((_, site)) = self.best(one, true) {
                    still &= site.cell == old.cell && site.mask == old.mask;
                    self.put(one, site);
                }
            }
            if still {
                break;
            }
        }
    }
}

/// Dónde queda el centro de cada número, o `None` si no hay nada que mejorar.
pub(crate) fn places(tags: &[Tag]) -> Option<Vec<Point>> {
    if !tags.iter().any(|tag| tag.bad) {
        return None;
    }
    let pieces: Vec<Piece> = tags.iter().map(Piece::new).collect();
    let meets = |a: &Piece, b: &Piece| {
        let far = a.tag.reach + b.tag.reach + (a.size.hypot() + b.size.hypot()) / 2.0 + AIR;
        a.tag.origin.distance(b.tag.origin) < far
    };
    let rivals = (0..pieces.len())
        .map(|one| {
            (0..pieces.len()).filter(|two| *two != one && meets(&pieces[one], &pieces[*two])).collect()
        })
        .collect();
    let touches = vec![Vec::new(); pieces.len()];
    let mut sheet = Sheet { pieces, rivals, weights: BTreeMap::new(), work: WORK, touches };
    for one in (0..tags.len()).filter(|one| tags[*one].bad) {
        sheet.pieces[one].ready();
        for other in sheet.rivals[one].clone() {
            sheet.pieces[other].inked();
        }
        sheet.put(one, sheet.pieces[one].at);
    }
    // Primero, cuántos pisan algo; después, cuántos no se sabe de quién son o se leen juntos.
    let trouble = |sheet: &Sheet| {
        let wrong = |one: &usize| sheet.pieces[*one].at.hits > 0 || !sheet.touches[*one].is_empty();
        let vague = sheet.pieces.iter().filter(|piece| piece.at.soft >= VAGUE).count();
        let merges: usize = (0..sheet.pieces.len()).map(|one| sheet.merges(one)).sum();
        ((0..sheet.pieces.len()).filter(wrong).count(), vague + merges / 2)
    };
    let before = trouble(&sheet);
    sheet.solve();
    (trouble(&sheet) < before).then(|| sheet.pieces.iter().map(|piece| piece.at.center).collect())
}
