//! Diagramas de niveles construidos a partir de la química: configuración
//! electrónica, orbitales moleculares de diatómicas y campo ligando.

use chemuson_document::elements::atomic_number;
use serde_json::{json, Value};

const SEQUENCE: [&str; 19] = [
    "1s", "2s", "2p", "3s", "3p", "4s", "3d", "4p", "5s", "4d", "5p", "6s", "4f", "5d", "6p", "7s", "5f",
    "6d", "7p",
];

/// Átomos neutros que no siguen el orden de llenado: cuántos electrones pasan
/// de un subnivel a otro.
const EXCEPTIONS: [(&str, &str, &str, usize); 20] = [
    ("Cr", "4s", "3d", 1),
    ("Cu", "4s", "3d", 1),
    ("Nb", "5s", "4d", 1),
    ("Mo", "5s", "4d", 1),
    ("Ru", "5s", "4d", 1),
    ("Rh", "5s", "4d", 1),
    ("Pd", "5s", "4d", 2),
    ("Ag", "5s", "4d", 1),
    ("La", "4f", "5d", 1),
    ("Ce", "4f", "5d", 1),
    ("Gd", "4f", "5d", 1),
    ("Pt", "6s", "5d", 1),
    ("Au", "6s", "5d", 1),
    ("Ac", "5f", "6d", 1),
    ("Th", "5f", "6d", 2),
    ("Pa", "5f", "6d", 1),
    ("U", "5f", "6d", 1),
    ("Np", "5f", "6d", 1),
    ("Cm", "5f", "6d", 1),
    ("Lr", "6d", "7p", 1),
];

fn orbitals(subshell: &str) -> usize {
    match subshell.as_bytes()[1] {
        b's' => 1,
        b'p' => 3,
        b'd' => 5,
        _ => 7,
    }
}

/// Primero el número cuántico principal y después la forma.
fn shell_order(subshell: &str) -> (u8, usize) {
    (subshell.as_bytes()[0], orbitals(subshell))
}

/// Electrones de cada subnivel ocupado, en orden de energía.
pub fn configuration(symbol: &str, charge: i32) -> Option<Vec<(&'static str, usize)>> {
    let protons = atomic_number(symbol)?;
    let electrons = usize::try_from(protons - charge).ok()?;
    // Los cationes pierden electrones del átomo neutro; los aniones los ganan.
    let mut left = electrons.max(protons as usize).min(118);
    let mut shells: Vec<(&'static str, usize)> = SEQUENCE
        .iter()
        .map(|shell| {
            let taken = left.min(orbitals(shell) * 2);
            left -= taken;
            (*shell, taken)
        })
        .collect();
    let at = |shells: &[(&str, usize)], name: &str| shells.iter().position(|(shell, _)| *shell == name);
    if charge >= 0 {
        if let Some((_, from, to, count)) = EXCEPTIONS.iter().find(|entry| entry.0 == symbol) {
            let (from, to) = (at(&shells, from)?, at(&shells, to)?);
            shells[from].1 -= count;
            shells[to].1 += count;
        }
        for _ in 0..charge {
            let outer =
                shells.iter_mut().filter(|shell| shell.1 > 0).max_by_key(|shell| shell_order(shell.0))?;
            outer.1 -= 1;
        }
    }
    shells.retain(|shell| shell.1 > 0);
    Some(shells)
}

/// Un electrón por orbital antes de emparejar.
pub fn hund(electrons: usize, orbitals: usize) -> Vec<usize> {
    let electrons = electrons.min(orbitals * 2);
    (0..orbitals).map(|i| usize::from(i < electrons) + usize::from(i + orbitals < electrons)).collect()
}

fn superscript(value: usize) -> String {
    let digits = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'];
    value.to_string().bytes().map(|b| digits[usize::from(b - b'0')]).collect()
}

/// `Fe²⁺`, `O₂⁻`.
fn charged(name: &str, charge: i32) -> String {
    let sign = if charge > 0 { "⁺" } else { "⁻" };
    match charge.unsigned_abs() as usize {
        0 => name.to_owned(),
        1 => format!("{name}{sign}"),
        n => format!("{name}{}{sign}", superscript(n)),
    }
}

struct Level<'a> {
    id: String,
    lane: &'a str,
    energy: f64,
    label: &'a str,
    fill: Vec<usize>,
    metadata: Value,
}

fn level(item: Level<'_>, compact: bool) -> Value {
    json!({
        "id": item.id, "lane_id": item.lane, "energy": item.energy, "label": item.label,
        "representation": if compact { "bar" } else { "boxes" },
        "degeneracy": item.fill.len(), "occupancies": item.fill, "width": 96.0, "metadata": item.metadata,
    })
}

fn diagram(
    kind: &str,
    title: String,
    lanes: Value,
    levels: Vec<Value>,
    links: Value,
    metadata: Value,
) -> Value {
    let mut value = json!({
        "type": "CompositeDiagramItem",
        "semantic_diagram": {"kind": kind, "title": title, "lanes": lanes, "levels": levels,
                             "connectors": links, "metadata": metadata},
    });
    refresh(&mut value);
    value
}

/// Configuración electrónica de un átomo o ion.
pub fn atomic(symbol: &str, charge: i32, compact: bool) -> Option<Value> {
    let shells = configuration(symbol, charge)?;
    let places = [("s", 0.0), ("p", 132.0), ("d", 276.0), ("f", 444.0)];
    let used = places.iter().filter(|(family, _)| shells.iter().any(|(shell, _)| shell.ends_with(family)));
    let lanes: Vec<Value> =
        used.map(|(family, x)| json!({"id": format!("{family}_lane"), "title": family, "x": x})).collect();
    let levels = shells
        .iter()
        .enumerate()
        .map(|(index, (shell, electrons))| {
            let count = orbitals(shell);
            let item = Level {
                id: (*shell).to_owned(),
                lane: &format!("{}_lane", &shell[1..]),
                energy: index as f64,
                label: shell,
                fill: hund(*electrons, count),
                metadata: json!({"principal_quantum_number": shell.as_bytes()[0] - b'0',
                                 "subshell": &shell[1..], "electron_capacity": count * 2}),
            };
            level(item, compact && count > 1)
        })
        .collect();
    let builder = json!({"name": "build_atomic_species_diagram", "params": {
        "symbol": symbol, "charge": charge, "expanded_subshells": !compact, "title": null, "use_known_exceptions": true}});
    let metadata = json!({"symbol": symbol, "charge": charge, "builder": builder});
    let title = format!("Configuración electrónica de {}", charged(symbol, charge));
    Some(diagram("atomic", title, json!(lanes), levels, json!([]), metadata))
}

/// Elementos con los que se construyen moléculas diatómicas.
pub const FIRST_ROW: [&str; 2] = ["H", "He"];
pub const SECOND_ROW: [&str; 8] = ["Li", "Be", "B", "C", "N", "O", "F", "Ne"];

/// Qué orden se usa para los orbitales 2p de una diatómica del segundo
/// periodo. El σ2p sube por encima de los π2p cuando la mezcla s–p es
/// fuerte, que es lo que pasa hasta el nitrógeno; del oxígeno en adelante,
/// no. La regla se aplica sola, pero **no se impone**: quien dibuja puede
/// decir el orden que quiera, porque el orden de una diatómica concreta es
/// un resultado experimental y espectroscópico, no un dogma.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Ordering {
    /// Como dice la regla para esos dos átomos.
    #[default]
    Usual,
    /// σ2p por encima de los π2p: mezcla s–p fuerte, como en B₂, C₂ y N₂.
    SigmaAbove,
    /// σ2p por debajo: como en O₂, F₂ y Ne₂.
    SigmaBelow,
}

impl Ordering {
    pub fn name(self) -> &'static str {
        match self {
            Ordering::Usual => "El de la regla",
            Ordering::SigmaAbove => "σ2p encima",
            Ordering::SigmaBelow => "σ2p debajo",
        }
    }

    fn key(self) -> &'static str {
        match self {
            Ordering::Usual => "usual",
            Ordering::SigmaAbove => "light_2p",
            Ordering::SigmaBelow => "heavy_2p",
        }
    }

    pub fn of(key: &str) -> Ordering {
        match key {
            "light_2p" => Ordering::SigmaAbove,
            "heavy_2p" => Ordering::SigmaBelow,
            _ => Ordering::Usual,
        }
    }
}

/// Orbitales moleculares de una diatómica de la primera fila —H₂, He₂, HHe—,
/// que sólo tiene los dos orbitales del 1s.
fn molecular_first_row(left: &str, right: &str, charge: i32) -> Option<Value> {
    let valence = |symbol| FIRST_ROW.iter().position(|other| *other == symbol).map(|i| i as i32 + 1);
    let (a, b) = (valence(left)?, valence(right)?);
    let total = usize::try_from(a + b - charge).ok()?.min(4);
    let mut levels = Vec::new();
    let mut links = Vec::new();
    for (lane, count, own, other) in [("left_atom", a, a, b), ("right_atom", b, b, a)] {
        let shift = -0.12 * f64::from(own - other);
        let metadata = json!({"orbital_family": "1s", "orbital_origin": "atomic"});
        levels.push(level(
            Level {
                id: format!("{lane}_1s"),
                lane,
                energy: 3.5 + shift,
                label: "1s",
                fill: hund(count as usize, 1),
                metadata,
            },
            false,
        ));
        for target in ["sigma_1s", "sigma_star_1s"] {
            links.push(json!({"source_level_id": format!("{lane}_1s"),
                              "target_level_id": target, "style": "dashed"}));
        }
    }
    let mut rest = total;
    for (id, label, energy, bonding) in
        [("sigma_1s", "σ1s", 2.2_f64, true), ("sigma_star_1s", "σ*1s", 4.8, false)]
    {
        let fill = hund(rest, 1);
        rest -= fill.iter().sum::<usize>();
        levels.push(level(
            Level {
                id: id.to_owned(),
                lane: "molecule",
                energy,
                label,
                fill,
                metadata: json!({"orbital_origin": "molecular", "bonding": bonding}),
            },
            false,
        ));
    }
    let name = if left == right { format!("{left}₂") } else { format!("{left}{right}") };
    let name = charged(&name, charge);
    let lanes = json!([
        {"id": "left_atom", "title": left, "x": -190.0},
        {"id": "molecule", "title": name, "x": 0.0},
        {"id": "right_atom", "title": right, "x": 190.0},
    ]);
    let builder = json!({"name": "build_diatomic_mo_diagram", "params": {
        "left_label": left, "right_label": right, "total_electrons": total, "ordering": "first_row",
        "include_core_1s": true, "title": null}});
    let metadata = json!({"total_electrons": total, "ordering": "first_row", "builder": builder,
                          "left": left, "right": right, "charge": charge});
    Some(diagram(
        "molecular_orbital",
        format!("Orbitales moleculares de {name}"),
        lanes,
        levels,
        json!(links),
        metadata,
    ))
}

/// Orbitales moleculares de valencia de una molécula diatómica.
pub fn molecular(left: &str, right: &str, charge: i32) -> Option<Value> {
    molecular_as(left, right, charge, Ordering::Usual)
}

pub fn molecular_as(left: &str, right: &str, charge: i32, chosen: Ordering) -> Option<Value> {
    if FIRST_ROW.contains(&left) && FIRST_ROW.contains(&right) {
        return molecular_first_row(left, right, charge);
    }
    let valence = |symbol| SECOND_ROW.iter().position(|other| *other == symbol).map(|i| i as i32 + 1);
    let (a, b) = (valence(left)?, valence(right)?);
    let total = usize::try_from(a + b - charge).ok()?.min(16);
    // Hasta el nitrógeno, la mezcla s-p deja el σ2p por encima de los π2p.
    let mixed = match chosen {
        Ordering::Usual => a + b <= 11,
        Ordering::SigmaAbove => true,
        Ordering::SigmaBelow => false,
    };
    let (sigma, pi): (f64, f64) = if mixed { (4.8, 4.2) } else { (4.2, 4.8) };
    let mut orbitals = [
        ("sigma_2s", "σ2s", 2.2_f64, 1, true),
        ("sigma_star_2s", "σ*2s", 3.3, 1, false),
        ("sigma_2p", "σ2p", sigma, 1, true),
        ("pi_2p", "π2p", pi, 2, true),
        ("pi_star_2p", "π*2p", 5.9, 2, false),
        ("sigma_star_2p", "σ*2p", 6.6, 1, false),
    ];
    orbitals.sort_by(|a, b| a.2.total_cmp(&b.2));
    let mut levels = Vec::new();
    // La carga se reparte entre los dos átomos, empezando por el menos electronegativo
    // si faltan electrones y por el más electronegativo si sobran.
    let mut electrons = [a, b];
    for step in 0..charge.abs() {
        let other = usize::from((step % 2 == 0) == ((charge > 0) == (a > b)));
        electrons[other] = (electrons[other] - charge.signum()).clamp(0, 8);
    }
    let links_of = [
        ("2s", ["sigma_2s", "sigma_star_2s"].as_slice()),
        ("2p", &["sigma_2p", "pi_2p", "pi_star_2p", "sigma_star_2p"]),
    ];
    let mut links = Vec::new();
    for (lane, count, own, other) in [("left_atom", electrons[0], a, b), ("right_atom", electrons[1], b, a)] {
        // El átomo más electronegativo tiene sus orbitales más bajos.
        let shift = -0.12 * f64::from(own - other);
        let count = count as usize;
        for (shell, energy, fill) in
            [("2s", 2.8, hund(count.min(2), 1)), ("2p", 5.2, hund(count.saturating_sub(2), 3))]
        {
            let metadata = json!({"orbital_family": shell, "orbital_origin": "atomic"});
            let id = format!("{lane}_{shell}");
            levels
                .push(level(Level { id, lane, energy: energy + shift, label: shell, fill, metadata }, false));
        }
        for (shell, targets) in links_of {
            links.extend(targets.iter().map(|target| {
                json!({"source_level_id": format!("{lane}_{shell}"), "target_level_id": target, "style": "dashed"})
            }));
        }
    }
    let mut rest = total;
    for (id, label, energy, count, bonding) in orbitals {
        let fill = hund(rest, count);
        rest -= fill.iter().sum::<usize>();
        let metadata = json!({"orbital_origin": "molecular", "bonding": bonding});
        levels
            .push(level(Level { id: id.to_owned(), lane: "molecule", energy, label, fill, metadata }, false));
    }
    let name = if left == right { format!("{left}₂") } else { format!("{left}{right}") };
    let name = charged(&name, charge);
    let lanes = json!([
        {"id": "left_atom", "title": left, "x": -190.0},
        {"id": "molecule", "title": name, "x": 0.0},
        {"id": "right_atom", "title": right, "x": 190.0},
    ]);
    let ordering = if mixed { "light_2p" } else { "heavy_2p" };
    let chosen_key = chosen.key();
    let builder = json!({"name": "build_diatomic_mo_diagram", "params": {
        "left_label": left, "right_label": right, "total_electrons": total, "ordering": ordering,
        "include_core_1s": false, "title": null}});
    let metadata = json!({"total_electrons": total, "ordering": ordering, "chosen_ordering": chosen_key,
                          "left": left, "right": right, "charge": charge, "builder": builder});
    Some(diagram(
        "molecular_orbital",
        format!("Orbitales moleculares de {name}"),
        lanes,
        levels,
        json!(links),
        metadata,
    ))
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Geometry {
    #[default]
    Octahedral,
    Tetrahedral,
    SquarePlanar,
}

impl Geometry {
    fn key(self) -> &'static str {
        match self {
            Geometry::Octahedral => "octahedral",
            Geometry::Tetrahedral => "tetrahedral",
            Geometry::SquarePlanar => "square_planar",
        }
    }
}

fn geometry_name(key: &str) -> &'static str {
    match key {
        "tetrahedral" => "tetraédrico",
        "square_planar" => "plano cuadrado",
        _ => "octaédrico",
    }
}

/// Desdoblamiento de los orbitales d en un complejo.
pub fn ligand_field(electrons: usize, geometry: Geometry, low_spin: bool) -> Value {
    let electrons = electrons.min(10);
    let groups: &[(&str, &str, f64, usize)] = match geometry {
        Geometry::Octahedral => &[("t2g", "t<sub>2g</sub>", 0.0, 3), ("eg", "e<sub>g</sub>", 1.6, 2)],
        Geometry::Tetrahedral => &[("e", "e", 0.0, 2), ("t2", "t<sub>2</sub>", 1.2, 3)],
        Geometry::SquarePlanar => &[
            ("d_xz_d_yz", "d<sub>xz</sub>, d<sub>yz</sub>", 0.0, 2),
            ("d_z2", "d<sub>z²</sub>", 1.0, 1),
            ("d_xy", "d<sub>xy</sub>", 2.0, 1),
            ("d_x2_y2", "d<sub>x²−y²</sub>", 3.2, 1),
        ],
    };
    // Con espín bajo se llena cada nivel; con espín alto, los cinco a la vez.
    let all = hund(electrons, 5);
    let (mut rest, mut first) = (electrons, 0);
    let levels = groups
        .iter()
        .map(|(id, label, energy, count)| {
            let fill = if low_spin { hund(rest, *count) } else { all[first..first + count].to_vec() };
            rest -= fill.iter().sum::<usize>().min(rest);
            first += count;
            let mut value = level(
                Level {
                    id: (*id).to_owned(),
                    lane: "ligand_field",
                    energy: *energy,
                    label,
                    fill,
                    metadata: json!({"geometry": geometry.key()}),
                },
                false,
            );
            // El ancho automático contaría también las marcas de subíndice.
            let letters = label.replace("<sub>", "").replace("</sub>", "").chars().count() as f64;
            value["width"] = json!((22.0 * *count as f64 + letters * 7.0 + 26.0).round());
            value
        })
        .collect();
    let spin = if low_spin { "low" } else { "high" };
    let builder = json!({"name": "build_ligand_field_diagram", "params": {
        "d_electrons": electrons, "geometry": geometry.key(), "spin_mode": spin, "title": null}});
    let metadata =
        json!({"d_electrons": electrons, "geometry": geometry.key(), "spin_mode": spin, "builder": builder});
    let title = format!("Campo {}, d{}", geometry_name(geometry.key()), superscript(electrons));
    let lanes = json!([{"id": "ligand_field", "title": "", "x": 0.0}]);
    diagram("ligand_field", title, lanes, levels, json!([]), metadata)
}

fn fill_of(level: &Value) -> Vec<usize> {
    let occupancies = level["occupancies"].as_array().map(Vec::as_slice).unwrap_or_default();
    occupancies.iter().map(|v| v.as_u64().unwrap_or(0).min(2) as usize).collect()
}

pub fn electrons_of(level: &Value) -> usize {
    fill_of(level).iter().sum()
}

/// Cambia los electrones de un nivel y vuelve a calcular el resumen.
pub fn set_electrons(value: &mut Value, index: usize, electrons: usize) {
    let level = &mut value["semantic_diagram"]["levels"][index];
    let count = level["degeneracy"].as_u64().unwrap_or(1).clamp(1, 32) as usize;
    level["occupancies"] = json!(hund(electrons, count));
    refresh(value);
}

fn decimal(value: f64) -> String {
    // Sumar cero evita escribir «−0».
    let value = (value * 10.0).round() / 10.0 + 0.0;
    value.to_string().replace('.', ",").replace('-', "−")
}

// Mientras se recompone un diagrama para compararlo, no se vuelve a
// comparar: si no, construir llamaría a comparar y comparar a construir.
thread_local! {
    static COMPARING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// El diagrama que saldría de volver a construirlo con sus propios datos:
/// sirve para comparar lo que hay con el estado fundamental.
fn as_built(value: &Value) -> Option<Value> {
    if COMPARING.with(std::cell::Cell::get) {
        return None;
    }
    COMPARING.with(|flag| flag.set(true));
    let built = rebuilt(value);
    COMPARING.with(|flag| flag.set(false));
    built
}

fn rebuilt(value: &Value) -> Option<Value> {
    let data = &value["semantic_diagram"];
    let metadata = &data["metadata"];
    match data["kind"].as_str()? {
        "atomic" => atomic(
            metadata["symbol"].as_str()?,
            metadata["charge"].as_i64().unwrap_or(0) as i32,
            data["levels"][0]["representation"] == "bar",
        ),
        "molecular_orbital" => molecular_as(
            metadata["left"].as_str()?,
            metadata["right"].as_str()?,
            metadata["charge"].as_i64().unwrap_or(0) as i32,
            Ordering::of(metadata["chosen_ordering"].as_str().unwrap_or("usual")),
        ),
        "ligand_field" => Some(ligand_field(
            metadata["d_electrons"].as_u64().unwrap_or(0) as usize,
            match metadata["geometry"].as_str().unwrap_or("octahedral") {
                "tetrahedral" => Geometry::Tetrahedral,
                "square_planar" => Geometry::SquarePlanar,
                _ => Geometry::Octahedral,
            },
            metadata["spin_mode"] == "low",
        )),
        _ => None,
    }
}

/// ¿Las ocupaciones son las del estado fundamental?
///
/// Mover un electrón a mano es legítimo —un estado excitado se dibuja igual
/// que cualquier otro—, pero entonces el diagrama deja de ser el
/// fundamental y hay que decirlo: si no, un dibujo así se lee como si lo
/// fuera. Se compara con el diagrama que saldría de construirlo de nuevo con
/// los mismos datos, de modo que las excepciones conocidas —el cromo, el
/// cobre— no se señalan por serlo, y el espín alto o bajo tampoco.
pub fn is_ground_state(value: &Value) -> Option<bool> {
    let built = as_built(value)?;
    let of = |value: &Value| -> Vec<(String, Vec<usize>)> {
        value["semantic_diagram"]["levels"]
            .as_array()
            .map(Vec::as_slice)
            .unwrap_or_default()
            .iter()
            .map(|level| (level["id"].as_str().unwrap_or_default().to_owned(), fill_of(level)))
            .collect()
    };
    let (here, ground) = (of(value), of(&built));
    // Un nivel que ya no existe o que cambió de tamaño no se compara: eso es
    // otro diagrama, no un estado excitado.
    if here.len() != ground.len() {
        return None;
    }
    Some(here == ground)
}

/// Devuelve el diagrama a su estado fundamental, conservando lo que no son
/// electrones: el título, el resumen escondido o los colores.
pub fn reset_to_ground(value: &mut Value) {
    let Some(built) = as_built(value) else { return };
    let ground = built["semantic_diagram"]["levels"].clone();
    let levels = value["semantic_diagram"]["levels"].as_array_mut();
    let (Some(levels), Some(ground)) = (levels, ground.as_array()) else { return };
    if levels.len() != ground.len() {
        return;
    }
    for (level, ground) in levels.iter_mut().zip(ground) {
        level["occupancies"] = ground["occupancies"].clone();
    }
    refresh(value);
}

/// Resumen y magnitudes que se deducen de las ocupaciones.
pub fn refresh(value: &mut Value) {
    let data = &mut value["semantic_diagram"];
    let levels = data["levels"].as_array().cloned().unwrap_or_default();
    let kind = data["kind"].as_str().unwrap_or_default().to_owned();
    let metadata = &mut data["metadata"];
    if !metadata.is_object() {
        *metadata = json!({});
    }
    let molecular = |level: &&Value| level["metadata"]["orbital_origin"] == "molecular";
    let counted: Vec<&Value> = if kind == "molecular_orbital" {
        levels.iter().filter(molecular).collect()
    } else {
        levels.iter().collect()
    };
    let unpaired = counted.iter().flat_map(|l| fill_of(l)).filter(|n| *n == 1).count();
    let magnetic =
        if unpaired == 0 { ("diamagnetic", "diamagnético") } else { ("paramagnetic", "paramagnético") };
    let spins = format!("Electrones desapareados: {unpaired} ({})", magnetic.1);
    let total: usize = counted.iter().map(|l| electrons_of(l)).sum();
    let mut lines = Vec::new();
    match kind.as_str() {
        "atomic" => {
            let mut shells: Vec<(&str, usize)> =
                levels.iter().filter_map(|l| Some((l["id"].as_str()?, electrons_of(l)))).collect();
            shells.retain(|(id, n)| *n > 0 && id.len() == 2);
            shells.sort_by_key(|(id, _)| shell_order(id));
            let join = |write: &dyn Fn(usize) -> String| -> String {
                let parts: Vec<String> = shells.iter().map(|(id, n)| format!("{id}{}", write(*n))).collect();
                parts.join(" ")
            };
            metadata["configuration_string"] = json!(join(&|n| n.to_string()));
            metadata["electron_count"] = json!(total);
            lines.extend([join(&superscript), format!("Electrones: {total}"), spins]);
        }
        "molecular_orbital" => {
            let sum = |bonding: bool| -> usize {
                let of = |l: &&&Value| l["metadata"]["bonding"].as_bool().unwrap_or(false) == bonding;
                counted.iter().filter(of).map(|l| electrons_of(l)).sum()
            };
            let order = (sum(true) as f64 - sum(false) as f64) / 2.0;
            metadata["total_electrons"] = json!(total);
            metadata["bond_order"] = json!(order);
            lines.extend([format!("Orden de enlace: {}", decimal(order)), spins]);
        }
        _ => {
            let geometry = metadata["geometry"].as_str().unwrap_or("octahedral").to_owned();
            let count =
                |id: &str| levels.iter().find(|l| l["id"] == id).map_or(0.0, |l| electrons_of(l) as f64);
            let energy = match geometry.as_str() {
                "octahedral" => Some((count("eg") * 0.6 - count("t2g") * 0.4, "Δₒ")),
                "tetrahedral" => Some((count("t2") * 0.4 - count("e") * 0.6, "Δₜ")),
                _ => None,
            };
            metadata["d_electrons"] = json!(total);
            // Sólo se distinguen espín alto y bajo cuando cambia el resultado.
            let ambiguous = match geometry.as_str() {
                "octahedral" => (4..=7).contains(&total),
                "tetrahedral" => (3..=6).contains(&total),
                _ => false,
            };
            if ambiguous {
                let low = metadata["spin_mode"] == "low";
                lines.push(if low { "Espín bajo" } else { "Espín alto" }.to_owned());
            }
            lines.push(spins);
            if let Some((energy, unit)) = energy {
                lines.push(format!("EECC: {} {unit}", decimal(energy)));
                metadata["cfse"] = json!(energy);
            }
        }
    }
    metadata["unpaired_electrons"] = json!(unpaired);
    metadata["magnetic_behavior"] = json!(magnetic.0);
    metadata["summary_lines"] = json!(lines);
    // El aviso del estado excitado se decide con el diagrama ya recompuesto,
    // porque hace falta el resumen de arriba para compararlo.
    let ground = if COMPARING.with(std::cell::Cell::get) { None } else { is_ground_state(value) };
    let data = &mut value["semantic_diagram"];
    let metadata = &mut data["metadata"];
    metadata["ground_state"] = json!(ground);
    if ground == Some(false) {
        let mut lines = metadata["summary_lines"].as_array().cloned().unwrap_or_default();
        lines.push(json!("Estado excitado: no es el fundamental"));
        metadata["summary_lines"] = json!(lines);
    }
    if metadata["show_summary"].is_null() {
        metadata["show_summary"] = json!(true);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn text(symbol: &str, charge: i32) -> String {
        atomic(symbol, charge, false).unwrap()["semantic_diagram"]["metadata"]["configuration_string"]
            .as_str()
            .unwrap()
            .to_owned()
    }

    #[test]
    fn configurations_match_the_known_ones() {
        assert_eq!(text("O", 0), "1s2 2s2 2p4");
        assert_eq!(text("O", -2), "1s2 2s2 2p6");
        assert_eq!(text("Cr", 0), "1s2 2s2 2p6 3s2 3p6 3d5 4s1");
        // Los metales de transición pierden antes los electrones 4s.
        assert_eq!(text("Fe", 2), "1s2 2s2 2p6 3s2 3p6 3d6");
        assert_eq!(text("Cu", 2), "1s2 2s2 2p6 3s2 3p6 3d9");
        assert!(text("Pd", 0).ends_with("4s2 4p6 4d10"));
        assert!(text("Au", 0).ends_with("5d10 6s1"));
        assert!(text("Gd", 3).ends_with("4f7 5s2 5p6"));
        assert_eq!(text("H", 1), "");
        assert!(atomic("H", 2, false).is_none());
        for symbol in chemuson_document::elements::SYMBOLS {
            let total: usize = configuration(symbol, 0).unwrap().iter().map(|shell| shell.1).sum();
            assert_eq!(total as i32, atomic_number(symbol).unwrap(), "{symbol}");
        }
    }

    #[test]
    fn bond_orders_and_spins_are_right() {
        let cases = [
            ("N", "N", 0, 3.0, 0),
            ("O", "O", 0, 2.0, 2),
            ("O", "O", -1, 1.5, 1),
            ("O", "O", -2, 1.0, 0),
            ("B", "B", 0, 1.0, 2),
            ("C", "C", 0, 2.0, 0),
            ("F", "F", 0, 1.0, 0),
            ("C", "O", 0, 3.0, 0),
            ("N", "O", 0, 2.5, 1),
            ("N", "O", 1, 3.0, 0),
        ];
        for (a, b, charge, order, unpaired) in cases {
            let value = molecular(a, b, charge).unwrap();
            let metadata = &value["semantic_diagram"]["metadata"];
            assert_eq!(metadata["bond_order"], json!(order), "{a}{b} {charge}");
            assert_eq!(metadata["unpaired_electrons"], json!(unpaired), "{a}{b} {charge}");
            let atoms = value["semantic_diagram"]["levels"].as_array().unwrap();
            let own: usize =
                atoms.iter().filter(|l| l["metadata"]["orbital_origin"] == "atomic").map(electrons_of).sum();
            assert_eq!(own, metadata["total_electrons"].as_u64().unwrap() as usize, "{a}{b} {charge}");
        }
    }

    #[test]
    fn ligand_fields_distinguish_high_and_low_spin() {
        let of = |n, geometry, low| ligand_field(n, geometry, low)["semantic_diagram"]["metadata"].clone();
        let near = |v: &Value, expected: f64| (v["cfse"].as_f64().unwrap() - expected).abs() < 1e-9;
        let (high, low) = (of(6, Geometry::Octahedral, false), of(6, Geometry::Octahedral, true));
        assert!(near(&high, -0.4) && near(&low, -2.4));
        assert_eq!((&high["unpaired_electrons"], &low["unpaired_electrons"]), (&json!(4), &json!(0)));
        assert!(near(&of(7, Geometry::Tetrahedral, false), -1.2));
        assert_eq!(of(8, Geometry::SquarePlanar, true)["unpaired_electrons"], json!(0));
    }
}
