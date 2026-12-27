//! Enlaces de Python. Sólo convierten y validan datos; el cálculo está en los
//! otros crates.

use chemuson_core::{cycle_basis, ring_edges, AtomId, Edge, Graph};
use chemuson_geometry::{polish, CrossingRule, Point, Segment};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyBytes;

/// Cambia cuando una función deja de ser compatible con el código Python.
const API_VERSION: u32 = 1;

fn check_indices(segments: &[Segment], points: usize) -> PyResult<()> {
    match segments.iter().find(|(a, b)| *a >= points || *b >= points) {
        Some(segment) => Err(PyValueError::new_err(format!(
            "el enlace {segment:?} no corresponde a ninguno de los {points} puntos"
        ))),
        None => Ok(()),
    }
}

fn crossing_rule(name: &str) -> PyResult<CrossingRule> {
    match name {
        "any_touch" => Ok(CrossingRule::AnyTouchExcluded),
        "endpoint" => Ok(CrossingRule::EndpointExcluded),
        "exact_endpoint" => Ok(CrossingRule::ExactEndpointExcluded),
        "strict_sides" => Ok(CrossingRule::StrictSides),
        _ => Err(PyValueError::new_err(format!("criterio de cruce desconocido: {name}"))),
    }
}

#[pymodule]
mod chemuson_native {
    use super::*;

    #[pymodule_init]
    fn init(module: &Bound<'_, PyModule>) -> PyResult<()> {
        module.add("__version__", env!("CARGO_PKG_VERSION"))?;
        module.add("API_VERSION", API_VERSION)?;
        module.add("BUILD_PROFILE", if cfg!(debug_assertions) { "debug" } else { "release" })
    }

    /// Para cada enlace, si pertenece a algún anillo.
    #[pyfunction(name = "ring_edges")]
    fn py_ring_edges(edges: Vec<Edge>) -> Vec<bool> {
        ring_edges(&edges)
    }

    /// Un ciclo mínimo por enlace, con los empates según el orden de los vecinos.
    #[pyfunction]
    fn cycles_for_edges(neighbors: Vec<(AtomId, Vec<AtomId>)>, edges: Vec<Edge>) -> Vec<Option<Vec<AtomId>>> {
        Graph::from_neighbors(&neighbors).cycles_for_edges(&edges)
    }

    /// Anillos de hasta `max_size` átomos, uno por enlace y sin repetir.
    #[pyfunction(name = "cycle_basis")]
    fn py_cycle_basis(edges: Vec<Edge>, max_size: usize) -> Vec<Vec<AtomId>> {
        cycle_basis(&edges, max_size)
    }

    #[pyfunction]
    #[pyo3(signature = (points, segments, rule, limit=None))]
    fn count_crossings(
        points: Vec<Point>,
        segments: Vec<Segment>,
        rule: &str,
        limit: Option<usize>,
    ) -> PyResult<usize> {
        check_indices(&segments, points.len())?;
        let limit = limit.unwrap_or(usize::MAX);
        Ok(chemuson_geometry::count_crossings(&points, &segments, crossing_rule(rule)?, limit))
    }

    #[pyfunction]
    fn min_nonbonded_distance(points: Vec<Point>, bonds: Vec<Segment>) -> PyResult<f64> {
        check_indices(&bonds, points.len())?;
        Ok(chemuson_geometry::min_nonbonded_distance(&points, &bonds))
    }

    /// Recibe y devuelve los datos sin calcular: mide el coste del paso de Python a Rust.
    #[pyfunction]
    fn exchange(points: Vec<Point>, segments: Vec<Segment>) -> (Vec<Point>, Vec<Segment>) {
        (points, segments)
    }

    /// `math.hypot` de CPython, para comprobar que el redondeo coincide.
    #[pyfunction]
    fn hypot(x: f64, y: f64) -> f64 {
        chemuson_geometry::rounding::hypot(x, y)
    }

    /// PNG de una imagen RGBA de 8 bits sin premultiplicar.
    #[pyfunction]
    fn encode_png<'py>(
        py: Python<'py>,
        rgba: &[u8],
        width: u32,
        height: u32,
        stride: usize,
        dots_per_meter: (u32, u32),
    ) -> PyResult<Bound<'py, PyBytes>> {
        let image = chemuson_io::Image { rgba, width, height, stride, dots_per_meter };
        let data = py
            .detach(|| chemuson_io::encode_png(&image))
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(PyBytes::new(py, &data))
    }

    /// Pulido de Clean 2D.
    ///
    /// Átomo: `(id, x, y, es C, es H, es aromático)`. Enlace: `(a, b, orden, es
    /// aromático)` con índices de la lista de átomos.
    #[pyfunction]
    #[allow(clippy::too_many_arguments)]
    fn optimize_positions(
        py: Python<'_>,
        atoms: Vec<(AtomId, f64, f64, bool, bool, bool)>,
        bonds: Vec<(usize, usize, i64, bool)>,
        components: Vec<Vec<usize>>,
        iterations: usize,
        target_length: f64,
        weights: (f64, f64, f64, f64),
        damping: f64,
        max_step: f64,
        max_component_scale: f64,
        compensated_sum: bool,
    ) -> PyResult<Vec<Point>> {
        let segments: Vec<Segment> = bonds.iter().map(|bond| (bond.0, bond.1)).collect();
        check_indices(&segments, atoms.len())?;
        let mut covered: Vec<usize> = components.iter().flatten().copied().collect();
        covered.sort_unstable();
        if !covered.into_iter().eq(0..atoms.len()) {
            return Err(PyValueError::new_err("las componentes no cubren cada átomo una sola vez"));
        }
        if atoms.iter().any(|atom| !atom.1.is_finite() || !atom.2.is_finite()) {
            return Err(PyValueError::new_err("hay coordenadas que no son números finitos"));
        }
        let atoms: Vec<polish::Atom> = atoms
            .into_iter()
            .map(|(id, x, y, is_carbon, is_hydrogen, is_aromatic)| polish::Atom {
                id,
                position: (x, y),
                is_carbon,
                is_hydrogen,
                is_aromatic,
            })
            .collect();
        let bonds: Vec<polish::Bond> = bonds
            .into_iter()
            .map(|(a, b, order, is_aromatic)| polish::Bond { a, b, order, is_aromatic })
            .collect();
        let parameters = polish::Parameters {
            iterations,
            target_length,
            length_weight: weights.0,
            angle_weight: weights.1,
            collision_weight: weights.2,
            label_bond_weight: weights.3,
            damping,
            max_step,
            max_component_scale,
            compensated_sum,
        };
        Ok(py.detach(|| polish::optimize(&atoms, &bonds, &components, &parameters)))
    }
}
