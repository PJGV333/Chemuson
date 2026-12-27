//! Placas de TLC y geles de electroforesis.

use chemuson_document::{Point, Rect};
use kurbo::{Affine, Shape};
use serde_json::Value;

use crate::font::Font;
use crate::scene::{polygon, polyline, Color, Paint, Prim};

const FRAME: Color = Color::rgb(0x1e, 0x29, 0x3b);
const TICK: Color = Color::rgb(0x64, 0x74, 0x8b);
const GEL_FRAME: Color = Color::rgb(0x47, 0x55, 0x69);
const WELL_Y: f64 = 22.0;

/// Mancha o banda que se puede arrastrar a lo largo de su calle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mark {
    pub lane: usize,
    pub index: usize,
    /// Centro respecto a la esquina de la placa.
    pub center: Point,
    pub width: f64,
    pub height: f64,
}

/// Medidas de la placa, deducidas de sus datos guardados.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plate {
    pub gel: bool,
    pub width: f64,
    pub height: f64,
    pub lanes: usize,
}

fn number(value: &Value, key: &str, default: f64) -> f64 {
    value.get(key).and_then(Value::as_f64).filter(|v| v.is_finite()).unwrap_or(default)
}

fn flag(value: &Value, key: &str) -> bool {
    value.get(key).and_then(Value::as_bool).unwrap_or(true)
}

impl Plate {
    pub fn read(value: &Value) -> Plate {
        let gel = value.get("type").and_then(Value::as_str) == Some("GelElectrophoresisItem");
        let (width, height, lanes) = if gel { (280.0, 320.0, 5.0) } else { (180.0, 220.0, 3.0) };
        Plate {
            gel,
            width: number(value, "width", width).max(1.0),
            height: number(value, "height", height).max(1.0),
            lanes: number(value, "lanes", lanes).clamp(1.0, 64.0) as usize,
        }
    }

    /// Recorrido de las muestras: frente y línea base, o pocillo y fondo.
    pub fn run(&self) -> (f64, f64) {
        if self.gel {
            (WELL_Y, self.height - 5.0)
        } else {
            (self.height * 0.15, self.height * 0.85)
        }
    }

    pub fn lane_center(&self, lane: usize) -> f64 {
        self.width / self.lanes as f64 * (lane as f64 + 0.5)
    }

    pub fn lane_at(&self, x: f64) -> Option<usize> {
        let lane = (x / (self.width / self.lanes as f64)).floor();
        (lane >= 0.0 && lane < self.lanes as f64).then_some(lane as usize)
    }

    pub fn mark_key(&self) -> &'static str {
        if self.gel {
            "bands"
        } else {
            "spots"
        }
    }

    /// Valor que representa una altura: Rf, distancia relativa, masa o logaritmo.
    pub fn value_at(&self, value: &Value, y: f64) -> f64 {
        if !self.gel {
            let (front, base) = self.run();
            return ((base - y) / (base - front)).clamp(0.0, 1.0);
        }
        let t = ((y - WELL_Y) / (self.height - WELL_Y)).clamp(0.0, 1.0);
        let scale = Scale::read(value);
        match scale.unit.as_str() {
            "Mass(kDa)" => 10f64.powf(scale.max - t * (scale.max - scale.min)),
            "log(Mass/kDa)" => scale.max - t * (scale.max - scale.min),
            _ => t,
        }
    }

    /// Altura que corresponde a un valor de la escala.
    pub fn y_for(&self, value: &Value, target: f64) -> f64 {
        if !self.gel {
            let (front, base) = self.run();
            return base - target.clamp(0.0, 1.0) * (base - front);
        }
        let scale = Scale::read(value);
        let span = scale.max - scale.min;
        let ratio = |log: f64| if span == 0.0 { 0.0 } else { (scale.max - log) / span };
        let t = match scale.unit.as_str() {
            "Mass(kDa)" if target <= 0.0 => 1.0,
            "Mass(kDa)" => ratio(target.log10()),
            "log(Mass/kDa)" => ratio(target),
            _ => target,
        };
        WELL_Y + t.clamp(0.0, 1.0) * (self.height - WELL_Y)
    }
}

/// Escala de un gel, con los límites de masa en logaritmos.
struct Scale {
    unit: String,
    min: f64,
    max: f64,
}

impl Scale {
    fn read(value: &Value) -> Scale {
        let log = |key, default| {
            let mass: f64 = number(value, key, default);
            if mass > 0.0 {
                mass.log10()
            } else {
                0.0
            }
        };
        Scale {
            unit: value.get("scale_unit").and_then(Value::as_str).unwrap_or("Distance").to_owned(),
            min: log("mass_min_kda", 10.0),
            max: log("mass_max_kda", 250.0),
        }
    }

    fn ticks(&self) -> Vec<f64> {
        match self.unit.as_str() {
            "log(Mass/kDa)" => {
                let first = (self.max / 0.5).ceil() * 0.5;
                (0..200).map(|i| first - f64::from(i) * 0.5).take_while(|v| *v >= self.min - 0.001).collect()
            }
            "Mass(kDa)" => {
                let (low, high) = (10f64.powf(self.min), 10f64.powf(self.max));
                (self.min.floor() as i32..=self.max.ceil() as i32)
                    .flat_map(|e| [1.0, 2.0, 5.0].map(|m| m * 10f64.powi(e)))
                    .filter(|v| *v >= low - 0.001 && *v <= high + 0.001)
                    .collect()
            }
            _ => (0..=6).map(|i| f64::from(i) / 6.0).collect(),
        }
    }

    fn format(&self, value: f64) -> String {
        if self.unit == "Mass(kDa)" {
            format!("{value:.0}")
        } else {
            format!("{value:.2}")
        }
    }
}

pub fn marks(value: &Value) -> Vec<Mark> {
    let plate = Plate::read(value);
    let mut result = Vec::new();
    let lanes = value.get("lanes_data").and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
    for (lane, data) in lanes.iter().enumerate().take(plate.lanes) {
        let items =
            data.get(plate.mark_key()).and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default();
        for (index, item) in items.iter().enumerate() {
            let size = if plate.gel { (32.0, 7.0) } else { (18.0, 10.0) };
            let x = plate.lane_center(lane) + number(item, "x", 0.0);
            result.push(Mark {
                lane,
                index,
                center: Point::new(x, number(item, "y", 0.0)),
                width: number(item, "width", size.0),
                height: number(item, "height", size.1),
            });
        }
    }
    result
}

fn mark_value<'a>(value: &'a Value, plate: &Plate, mark: &Mark) -> &'a Value {
    &value["lanes_data"][mark.lane][plate.mark_key()][mark.index]
}

pub fn draw(value: &Value) -> Vec<Prim> {
    let plate = Plate::read(value);
    let frame = Rect::new(0.0, 0.0, plate.width, plate.height);
    let mut prims = Vec::new();
    if plate.gel {
        gel_outline(&plate, &mut prims);
    } else {
        let paper = polygon(&frame.corners());
        prims.push(Prim::fill(paper.clone(), Color { a: 240, ..Color::WHITE }));
        prims.push(Prim::stroke(paper, 1.5, FRAME));
        for y in [plate.run().0, plate.run().1] {
            let line = polyline(&[Point::new(8.0, y), Point::new(plate.width - 8.0, y)]);
            prims.push(Prim::dashed(line, 1.0, TICK, &[3.0, 3.0]));
        }
    }
    let labels = flag(value, "show_labels");
    if if plate.gel { flag(value, "show_scale") } else { labels } {
        axis(value, &plate, &mut prims);
    }
    for mark in marks(value) {
        let data = mark_value(value, &plate, &mark);
        let default = if plate.gel { "#b4282832" } else { "#a05082be" };
        let color =
            Color::or(data.get("color").and_then(Value::as_str), Color::or(Some(default), Color::BLACK));
        let (c, w, h) = (mark.center, mark.width.max(4.0), mark.height.max(2.0));
        if plate.gel {
            let band = Rect::new(c.x - w / 2.0, c.y - h / 2.0, w, h);
            prims.push(Prim::fill(polygon(&band.corners()), color));
        } else {
            let ellipse = kurbo::Ellipse::new((c.x, c.y), (w / 2.0, h / 2.0), 0.0);
            prims.push(Prim::Fill {
                path: ellipse.to_path(0.01),
                paint: Paint::Radial {
                    place: Affine::translate((c.x, c.y)) * Affine::scale_non_uniform(w / 2.0, h / 2.0),
                    stops: vec![(0.0, color), (0.6, color.with_alpha(0.6)), (1.0, color.with_alpha(0.0))],
                },
            });
        }
        let own = data.get(if plate.gel { "show_label" } else { "show_rf_label" });
        if labels && own.and_then(Value::as_bool).unwrap_or(false) {
            let reading = plate.value_at(value, c.y);
            let label = if plate.gel { Scale::read(value).format(reading) } else { format!("{reading:.2}") };
            let font = Font::resolve("Arial", 8.0, false, false);
            let x = c.x - font.advance(&label) / 2.0;
            put(&mut prims, font, &label, Affine::translate((x, c.y - h / 2.0 - 3.0)));
        }
    }
    prims
}

fn gel_outline(plate: &Plate, prims: &mut Vec<Prim>) {
    let half = plate.width / plate.lanes as f64 * 0.65 / 2.0;
    let mut points = vec![Point::new(0.0, 0.0)];
    for lane in 0..plate.lanes {
        let x = plate.lane_center(lane);
        points.extend(
            [(x - half, 0.0), (x - half, 14.0), (x + half, 14.0), (x + half, 0.0)]
                .map(|(x, y)| Point::new(x, y)),
        );
    }
    points.extend(
        [(plate.width, 0.0), (plate.width, plate.height), (0.0, plate.height)].map(|(x, y)| Point::new(x, y)),
    );
    let shape = polygon(&points);
    prims.push(Prim::fill(shape.clone(), Color::WHITE));
    prims.push(Prim::stroke(shape, 1.5, GEL_FRAME));
}

fn axis(value: &Value, plate: &Plate, prims: &mut Vec<Prim>) {
    let font = Font::resolve("Arial", 8.0, false, false);
    let scale = Scale::read(value);
    let ticks: Vec<(f64, String)> = if plate.gel {
        scale.ticks().into_iter().map(|v| (plate.y_for(value, v), scale.format(v))).collect()
    } else {
        (0..=5).map(|i| f64::from(i) / 5.0).map(|rf| (plate.y_for(value, rf), format!("{rf:.2}"))).collect()
    };
    let mut widest: f64 = 0.0;
    for (y, label) in ticks {
        prims.push(Prim::line(Point::new(-8.0, y), Point::new(-2.0, y), 1.0, TICK));
        let width = font.advance(&label);
        widest = widest.max(width);
        put(prims, font, &label, Affine::translate((-12.0 - width, y + font.cap_height() / 2.0)));
    }
    let title = match scale.unit.as_str() {
        _ if !plate.gel => "Rf",
        "Distance" => "Distancia",
        "Mass(kDa)" => "Masa (kDa)",
        "log(Mass/kDa)" => "log(masa/kDa)",
        other => other,
    };
    let bold = Font { bold: true, ..font };
    let (top, bottom) = plate.run();
    let place = Affine::translate((-20.0 - widest, (top + bottom) / 2.0))
        * Affine::rotate(-std::f64::consts::FRAC_PI_2)
        * Affine::translate((-bold.advance(title) / 2.0, 0.0));
    put(prims, bold, title, place);
}

fn put(prims: &mut Vec<Prim>, font: Font, text: &str, place: Affine) {
    prims.push(Prim::fill(place * font.outline(text), FRAME));
}
