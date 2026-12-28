//! Una rejilla para no comparar cada cosa con todas las demás.
//!
//! Guarda cada cosa por la caja que ocupa y, dada otra caja, devuelve las que
//! podrían tocarla. **Nunca deja fuera una que la toque**: quien la usa
//! obtiene exactamente el mismo resultado que comparándolo todo, sólo que
//! antes. Las devuelve en el orden en que se guardaron, para que un cálculo
//! que dependa del orden tampoco cambie.

use std::collections::HashMap;

/// Izquierda, arriba, derecha, abajo.
pub type Box2 = (f64, f64, f64, f64);

pub struct Grid {
    cell: f64,
    cells: HashMap<(i64, i64), Vec<usize>>,
}

fn at(value: f64, cell: f64) -> i64 {
    // `floor` mantiene el signo: -0,5 cae en la celda -1, no en la 0.
    (value / cell).floor() as i64
}

impl Grid {
    /// `cell` es el lado de cada casilla. Conviene que sea del orden de la
    /// distancia que se vaya a consultar: más pequeña reparte en demasiadas
    /// casillas, más grande devuelve demasiados candidatos.
    pub fn new(cell: f64) -> Grid {
        Grid { cell: if cell.is_finite() && cell > 1e-9 { cell } else { 1.0 }, cells: HashMap::new() }
    }

    pub fn add(&mut self, index: usize, (left, top, right, bottom): Box2) {
        let (x0, x1) = (at(left.min(right), self.cell), at(left.max(right), self.cell));
        let (y0, y1) = (at(top.min(bottom), self.cell), at(top.max(bottom), self.cell));
        // Una caja enorme ocuparía media rejilla; con tantas casillas ya no
        // compensa, así que se deja en una sola lista aparte.
        if (x1 - x0 + 1).saturating_mul(y1 - y0 + 1) > 4096 {
            self.cells.entry((i64::MIN, i64::MIN)).or_default().push(index);
            return;
        }
        for x in x0..=x1 {
            for y in y0..=y1 {
                self.cells.entry((x, y)).or_default().push(index);
            }
        }
    }

    /// Las cosas que pueden tocar esta caja, en orden y sin repetir.
    pub fn near(&self, (left, top, right, bottom): Box2, out: &mut Vec<usize>) {
        out.clear();
        let (x0, x1) = (at(left.min(right), self.cell), at(left.max(right), self.cell));
        let (y0, y1) = (at(top.min(bottom), self.cell), at(top.max(bottom), self.cell));
        if (x1 - x0 + 1).saturating_mul(y1 - y0 + 1) > 4096 {
            out.extend(self.cells.values().flatten().copied());
        } else {
            for x in x0..=x1 {
                for y in y0..=y1 {
                    if let Some(list) = self.cells.get(&(x, y)) {
                        out.extend(list.iter().copied());
                    }
                }
            }
            if let Some(huge) = self.cells.get(&(i64::MIN, i64::MIN)) {
                out.extend(huge.iter().copied());
            }
        }
        out.sort_unstable();
        out.dedup();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Lo que cuenta: que no se pierda nada. Se compara con la fuerza bruta.
    #[test]
    fn the_grid_never_loses_anything() {
        let boxes: Vec<Box2> = (0..200)
            .map(|i| {
                let (x, y) = ((i % 17) as f64 * 7.3 - 40.0, (i / 17) as f64 * 11.1 - 30.0);
                let (w, h) = (1.0 + (i % 5) as f64 * 3.0, 1.0 + (i % 3) as f64 * 9.0);
                (x, y, x + w, y + h)
            })
            .collect();
        let mut grid = Grid::new(10.0);
        for (i, area) in boxes.iter().enumerate() {
            grid.add(i, *area);
        }
        let touches = |a: &Box2, b: &Box2| a.0 <= b.2 && b.0 <= a.2 && a.1 <= b.3 && b.1 <= a.3;
        let mut near = Vec::new();
        for area in &boxes {
            grid.near(*area, &mut near);
            let expected: Vec<usize> =
                boxes.iter().enumerate().filter(|(_, other)| touches(area, other)).map(|(i, _)| i).collect();
            for index in &expected {
                assert!(near.contains(index), "se perdió {index} para {area:?}");
            }
        }
    }

    #[test]
    fn a_huge_box_is_still_found() {
        let mut grid = Grid::new(0.001);
        grid.add(7, (-1000.0, -1000.0, 1000.0, 1000.0));
        grid.add(8, (0.0, 0.0, 0.001, 0.001));
        let mut near = Vec::new();
        grid.near((0.0, 0.0, 0.0, 0.0), &mut near);
        assert_eq!(near, [7, 8]);
        grid.near((-900.0, -900.0, 900.0, 900.0), &mut near);
        assert_eq!(near, [7, 8]);
    }
}
