//! Proyecciones de Haworth y Fischer y conformaciones silla.
//!
//! Son dibujos convencionales: no llevan cuñas, así que no declaran R/S.

use chemuson_document::{Atom, AtomId, Bond, BondStyle, Document};

type Site = (f64, f64);

fn atom(d: &mut Document, label: &str, (x, y): Site) -> AtomId {
    let mut atom = Atom::new(label, x, y);
    atom.is_explicit = label != "C";
    d.add_atom(atom)
}

fn bond(d: &mut Document, a: AtomId, b: AtomId, bold: bool) {
    let mut bond = Bond::new(a, b);
    if bold {
        bond.style = BondStyle::Bold;
    }
    d.add_bond(bond);
}

fn ring(d: &mut Document, sites: &[Site], oxygen: bool, bold: &[usize]) -> Vec<AtomId> {
    let label = |i| if oxygen && i == 0 { "O" } else { "C" };
    let ids: Vec<AtomId> = sites.iter().enumerate().map(|(i, site)| atom(d, label(i), *site)).collect();
    for i in 0..ids.len() {
        bond(d, ids[i], ids[(i + 1) % ids.len()], bold.contains(&i));
    }
    ids
}

/// Contornos con el oxígeno arriba a la derecha; O, C1, C2…
const PYRANOSE: [Site; 6] =
    [(0.0, 0.0), (0.643, 0.766), (0.143, 1.632), (-0.857, 1.632), (-1.5, 0.866), (-1.0, 0.0)];
const FURANOSE: [Site; 5] = [(0.0, 0.0), (0.52, 0.85), (0.12, 1.80), (-0.84, 1.52), (-0.98, 0.50)];
/// Salida de cada sustituyente hacia arriba y hacia abajo, desde C1.
const OUTWARD: [[Site; 2]; 5] = [
    [(0.70, -0.714), (0.70, 0.714)],
    [(0.45, -0.893), (0.45, 0.893)],
    [(-0.985, -0.174), (-0.45, 0.893)],
    [(-0.70, -0.714), (-0.966, 0.259)],
    [(0.0, -1.0), (0.0, 1.0)],
];

/// Haworth de un anillo de 5 o 6 con sustituyentes `(carbono, etiqueta, arriba)`.
pub fn haworth(d: &mut Document, size: usize, groups: &[(usize, &str, bool)], length: f64) {
    let raw: &[Site] = if size == 5 { &FURANOSE } else { &PYRANOSE };
    let side = |i: usize| {
        let (a, b) = (raw[i], raw[(i + 1) % raw.len()]);
        (a.0 - b.0).hypot(a.1 - b.1)
    };
    let n = raw.len() as f64;
    let scale = length * n / (0..raw.len()).map(side).sum::<f64>();
    let center = raw.iter().fold((0.0, 0.0), |c, p| (c.0 + p.0 / n, c.1 + p.1 / n));
    let height = raw.iter().map(|p| p.1).fold(0.0, f64::max);
    let sites: Vec<Site> = raw
        .iter()
        .map(|(x, y)| {
            // Un poco más ancho por delante, como visto en perspectiva.
            let wide = 1.0 + 0.06 * (y - center.1) / height;
            ((x - center.0) * scale * wide, (y - center.1) * scale)
        })
        .collect();
    let ids = ring(d, &sites, true, &[1, 2, 3]);
    for (carbon, label, up) in groups {
        let (dx, dy) = OUTWARD[carbon - 1][usize::from(!up)];
        let far = length * 1.15;
        let end = atom(d, label, (sites[*carbon].0 + dx * far, sites[*carbon].1 + dy * far));
        bond(d, ids[*carbon], end, false);
    }
}

/// D-glucopiranosa; el anómero β lleva arriba el OH de C1.
pub fn glucose(d: &mut Document, beta: bool, length: f64) {
    let groups = [(1, "OH", beta), (2, "OH", false), (3, "OH", true), (4, "OH", false), (5, "CH2OH", true)];
    haworth(d, 6, &groups, length);
}

/// D-ribofuranosa β, el azúcar del ARN.
pub fn ribose(d: &mut Document, length: f64) {
    haworth(d, 5, &[(1, "OH", true), (2, "OH", false), (3, "OH", false), (4, "CH2OH", true)], length);
}

/// Ciclohexano en silla; `flipped` es la otra conformación.
pub fn chair(d: &mut Document, flipped: bool, length: f64) {
    let base = [(-1.35, 0.35), (-0.80, -0.55), (0.15, -0.25), (1.10, -0.55), (0.55, 0.35), (-0.35, 0.05)];
    let mirror = if flipped { -length } else { length };
    let sites = base.map(|(x, y)| (x * length, y * mirror));
    let middle = sites.iter().map(|p| p.1).sum::<f64>() / 6.0;
    let threshold = middle + 0.9 * length * 0.05;
    let front: Vec<usize> =
        (0..6).filter(|i| (sites[*i].1 + sites[(i + 1) % 6].1) / 2.0 > threshold).collect();
    ring(d, &sites, false, &front);
}

/// Cadena de Fischer: grupos de los extremos y lado del OH de cada carbono.
pub fn fischer(d: &mut Document, top: &str, right: &[bool], bottom: &str, length: f64) {
    let step = length * 1.6;
    let height = (right.len() + 1) as f64 * step;
    let mut previous = atom(d, top, (0.0, -height / 2.0));
    for (i, oh_right) in right.iter().enumerate() {
        let y = -height / 2.0 + (i + 1) as f64 * step;
        let center = atom(d, "C", (0.0, y));
        d.edit_atom(center, |atom| atom.is_explicit = true);
        bond(d, previous, center, false);
        for (label, sign) in [("OH", 1.0), ("H", -1.0)] {
            let sign: f64 = if *oh_right { sign } else { -sign };
            let end = atom(d, label, (sign * step, y));
            bond(d, center, end, false);
        }
        previous = center;
    }
    let last = atom(d, bottom, (0.0, height / 2.0));
    bond(d, previous, last, false);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projections_are_whole_molecules() {
        type Build = fn(&mut Document);
        let cases: [(Build, usize, usize); 5] = [
            (|d| glucose(d, true, 40.0), 11, 11),
            (|d| ribose(d, 40.0), 9, 9),
            (|d| chair(d, false, 40.0), 6, 6),
            (|d| fischer(d, "CHO", &[true, false, true, true], "CH2OH", 40.0), 14, 13),
            (|d| haworth(d, 5, &[], 40.0), 5, 5),
        ];
        for (build, atoms, bonds) in cases {
            let mut d = Document::new();
            d.begin("Plantilla");
            build(&mut d);
            d.commit();
            assert_eq!((d.graph().atoms().len(), d.graph().bonds().len()), (atoms, bonds));
            for a in d.graph().atoms() {
                for b in d.graph().atoms().filter(|b| b.id > a.id) {
                    assert!((a.x - b.x).hypot(a.y - b.y) > 15.0, "se solapan {} y {}", a.element, b.element);
                }
            }
        }
    }
}
