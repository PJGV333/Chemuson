//! Operaciones con el mismo redondeo que CPython.
//!
//! El pulido repite decenas de pasos y amplifica cualquier diferencia: un solo
//! bit distinto puede acabar en otro dibujo. `math.hypot` y `sum` de CPython no
//! redondean como `f64::hypot` y una suma simple, así que se reproducen aquí.

/// Producto exacto como suma de dos números (Dekker), sin depender de FMA.
fn exact_product(x: f64, y: f64) -> (f64, f64) {
    fn split(value: f64) -> (f64, f64) {
        let shifted = value * 134_217_729.0; // 2^27 + 1
        let high = shifted - (shifted - value);
        (high, value - high)
    }
    let product = x * y;
    let ((xh, xl), (yh, yl)) = (split(x), split(y));
    (product, ((xh * yh - product) + xh * yl + xl * yh) + xl * yl)
}

/// `math.hypot(x, y)` de CPython 3.10 o posterior, en el intervalo normal.
pub fn hypot(x: f64, y: f64) -> f64 {
    let (x, y) = (x.abs(), y.abs());
    let largest = x.max(y);
    if !(1e-290..=1e290).contains(&largest) {
        return x.hypot(y); // Cero, infinito, NaN o extremos ajenos a un dibujo.
    }
    // Potencia de dos que lleva el mayor a [0,5, 1): el escalado es exacto.
    let exponent = ((largest.to_bits() >> 52) & 0x7FF) as i64 - 1022;
    let scale = f64::from_bits(((1023 - exponent) as u64) << 52);
    let (mut total, mut products, mut sums) = (1.0, 0.0, 0.0);
    let mut accumulate = |product: (f64, f64)| {
        let next = total + product.0;
        sums += (total - next) + product.0;
        products += product.1;
        total = next;
        total - 1.0 + (products + sums)
    };
    accumulate(exact_product(x * scale, x * scale));
    let root = accumulate(exact_product(y * scale, y * scale)).sqrt();
    let error = accumulate(exact_product(-root, root));
    (root + error / (2.0 * root)) / scale
}

/// Suma de una lista. CPython la compensa (Neumaier) desde la versión 3.12.
#[derive(Debug, Clone, Copy)]
pub struct Sum {
    total: f64,
    correction: f64,
    compensated: bool,
}

impl Sum {
    pub fn new(compensated: bool) -> Self {
        Self { total: 0.0, correction: 0.0, compensated }
    }

    pub fn add(&mut self, value: f64) {
        let next = self.total + value;
        if self.compensated {
            self.correction += if self.total.abs() >= value.abs() {
                (self.total - next) + value
            } else {
                (value - next) + self.total
            };
        }
        self.total = next;
    }

    pub fn value(&self) -> f64 {
        if self.correction != 0.0 && self.correction.is_finite() {
            self.total + self.correction
        } else {
            self.total
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hypot_of_exact_and_special_values() {
        assert_eq!(hypot(3.0, -4.0), 5.0);
        assert_eq!(hypot(0.0, -0.0), 0.0);
        assert_eq!(hypot(0.0, 7.25), 7.25);
        assert_eq!(hypot(3e200, 4e200), 4.9999999999999995e200); // Igual que CPython.
        assert!(hypot(f64::NAN, 1.0).is_nan());
        assert_eq!(hypot(f64::INFINITY, 1.0), f64::INFINITY);
    }

    #[test]
    fn compensated_sum_recovers_lost_digits() {
        let add = |compensated| {
            let mut sum = Sum::new(compensated);
            [1e16, 1.0, -1e16].into_iter().for_each(|value| sum.add(value));
            sum.value()
        };
        assert_eq!((add(false), add(true)), (0.0, 1.0));
    }
}
