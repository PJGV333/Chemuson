//! Marcas que se pintan sobre el documento: selección, asas, guías y cursor.

use chemuson_document::{Point, Rect};
use chemuson_render::{annotations, bond, ObjectRef};

use crate::editor::{Editor, Gesture, Handle};
use crate::placement::position;

/// Papel de una marca; la interfaz decide el color según el tema.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tint {
    Selection,
    Hover,
    Handle,
    Guide,
    Caret,
    TextRange,
    Error,
    Pivot,
}

/// Marca en coordenadas de pantalla.
#[derive(Clone, Debug, PartialEq)]
pub enum Mark {
    /// Resalte translúcido alrededor de un trazo.
    Band {
        from: Point,
        to: Point,
        width: f64,
        tint: Tint,
    },
    Disc {
        center: Point,
        radius: f64,
        tint: Tint,
    },
    Outline {
        points: Vec<Point>,
        tint: Tint,
        dashed: bool,
        filled: bool,
    },
    Ring {
        center: Point,
        radius: f64,
        tint: Tint,
    },
    Grip {
        at: Point,
        handle: Handle,
    },
    Label {
        at: Point,
        text: String,
    },
}

impl Editor {
    pub fn overlay(&mut self) -> Vec<Mark> {
        let mut marks = Vec::new();
        let scene = self.scene();
        let view = self.view;
        let screen = |p: Point| view.to_screen(p);
        let quad = |r: Rect, margin: f64| {
            let r = r.grown(margin / view.scale);
            r.corners().map(screen).to_vec()
        };
        if self.show_issues && !self.is_busy() {
            for issue in self.issues().iter() {
                if let Some(p) = position(self.document.graph(), issue.atom) {
                    marks.push(Mark::Ring {
                        center: screen(p),
                        radius: 13.0 * view.scale.max(0.6),
                        tint: Tint::Error,
                    });
                }
            }
        }
        if let Some(object) =
            self.hover.filter(|o| !self.is_selected(*o) && matches!(self.gesture, Gesture::None))
        {
            self.highlight(object, Tint::Hover, &mut marks);
        }
        for id in &self.selection.bonds {
            self.highlight(ObjectRef::Bond(*id), Tint::Selection, &mut marks);
        }
        for id in &self.selection.atoms {
            self.highlight(ObjectRef::Atom(*id), Tint::Selection, &mut marks);
        }
        for id in &self.selection.annotations {
            let Some(annotation) = self.document.annotation(*id) else { continue };
            if let Some(frame) = annotations::frame(annotation) {
                let points = frame.corners().map(screen).to_vec();
                marks.push(Mark::Outline { points, tint: Tint::Selection, dashed: false, filled: false });
            } else if let Some(node) = scene.node(ObjectRef::Annotation(*id)) {
                let points = quad(node.bounds, 3.0);
                marks.push(Mark::Outline { points, tint: Tint::Selection, dashed: false, filled: false });
            }
        }
        if let Some(p) = self.pivot.and_then(|id| position(self.document.graph(), id)) {
            marks.push(Mark::Ring { center: screen(p), radius: 9.0, tint: Tint::Pivot });
        }
        let still = matches!(self.gesture, Gesture::None);
        let handles = if still { self.handles() } else { Vec::new() };
        if handles.iter().any(|(h, _)| *h == Handle::Rotate) {
            if let Some(corners) = self.selection_box() {
                let top = Point::new((corners[0].x + corners[1].x) / 2.0, corners[0].y);
                marks.push(Mark::Outline {
                    points: corners.to_vec(),
                    tint: Tint::Guide,
                    dashed: true,
                    filled: false,
                });
                let knob = Point::new(top.x, top.y - crate::editor::ROTATE_OFFSET);
                marks.push(Mark::Outline {
                    points: vec![top, knob],
                    tint: Tint::Guide,
                    dashed: false,
                    filled: false,
                });
            }
        }
        marks.extend(handles.into_iter().map(|(handle, at)| Mark::Grip { at, handle }));
        let near = |p: Point| Point::new(screen(p).x + 18.0, screen(p).y - 18.0);
        match &self.gesture {
            Gesture::Marquee { path, lasso: true, .. } if path.len() > 1 => marks.push(Mark::Outline {
                points: path.iter().map(|p| screen(*p)).collect(),
                tint: Tint::Selection,
                dashed: true,
                filled: true,
            }),
            Gesture::Marquee { start, now, lasso: false, .. } => {
                if let Some(rect) = Rect::from_points([screen(*start), screen(*now)]) {
                    marks.push(Mark::Outline {
                        points: rect.corners().to_vec(),
                        tint: Tint::Selection,
                        dashed: true,
                        filled: true,
                    });
                }
            }
            Gesture::Rotate { center, turned, .. } => {
                marks.push(Mark::Ring { center: screen(*center), radius: 4.0, tint: Tint::Guide });
                marks.push(Mark::Label { at: near(self.pointer()), text: format!("{:.0}°", -turned) });
            }
            Gesture::Scale { factor, .. } => {
                marks
                    .push(Mark::Label { at: near(self.pointer()), text: format!("{:.0} %", factor * 100.0) });
            }
            Gesture::Tilt { angles, .. } => {
                let text = format!("{:.0}° · {:.0}°", angles.0, angles.1);
                marks.push(Mark::Label { at: near(self.pointer()), text });
            }
            Gesture::Chain { count, .. } if *count > 0 => {
                marks.push(Mark::Label { at: near(self.pointer()), text: count.to_string() });
            }
            _ => {}
        }
        if let Some(points) = self.active_slot() {
            let points = points.map(screen).to_vec();
            marks.push(Mark::Outline { points, tint: Tint::Selection, dashed: false, filled: true });
        }
        self.text_marks(&mut marks);
        marks
    }

    fn highlight(&self, object: ObjectRef, tint: Tint, marks: &mut Vec<Mark>) {
        let graph = self.document.graph();
        let view = self.view;
        match object {
            ObjectRef::Atom(id) => {
                let Some(atom) = graph.atom(id) else { return };
                let center = view.to_screen(Point::new(atom.x, atom.y));
                let radius =
                    if atom.is_coordination_center { atom.sphere_radius.unwrap_or(16.0) } else { 8.5 };
                marks.push(Mark::Disc { center, radius: (radius * view.scale).max(4.0), tint });
            }
            ObjectRef::Bond(id) => {
                let ends = graph
                    .bond(id)
                    .and_then(|b| bond::endpoints(b, graph.atom(b.a1_id)?, graph.atom(b.a2_id)?));
                if let Some((a, b, _)) = ends {
                    let width = (11.0 * view.scale).max(5.0);
                    marks.push(Mark::Band { from: view.to_screen(a), to: view.to_screen(b), width, tint });
                }
            }
            ObjectRef::Annotation(id) => {
                let Some(annotation) = self.document.annotation(id) else { return };
                let points = match annotations::frame(annotation) {
                    Some(frame) => frame.corners().to_vec(),
                    None => match crate::transform::annotation_bounds(annotation) {
                        Some(bounds) => bounds.grown(6.0).corners().to_vec(),
                        None => return,
                    },
                };
                let points = points.into_iter().map(|p| view.to_screen(p)).collect();
                marks.push(Mark::Outline { points, tint, dashed: false, filled: false });
            }
            ObjectRef::Ring(_) | ObjectRef::Number(_) => {}
        }
    }

    fn text_marks(&self, marks: &mut Vec<Mark>) {
        let Some(edit) = &self.text else { return };
        let Some(frame) = self.document.annotation(edit.id).and_then(annotations::frame) else { return };
        let place = frame.place();
        let screen =
            |x: f64, y: f64| self.view.to_screen(chemuson_render::scene::apply(place, Point::new(x, y)));
        let quad = |x0: f64, y0: f64, x1: f64, y1: f64| {
            vec![screen(x0, y0), screen(x1, y0), screen(x1, y1), screen(x0, y1)]
        };
        let points = quad(0.0, 0.0, frame.rect.w, frame.rect.h);
        marks.push(Mark::Outline { points, tint: Tint::Guide, dashed: false, filled: false });
        let range = edit.selection();
        for line in &edit.layout().lines {
            let last = line.start + line.carets.len() - 1;
            let (from, to) = (range.start.max(line.start), range.end.min(last));
            if from < to {
                let (x0, x1) = (line.carets[from - line.start], line.carets[to - line.start]);
                marks.push(Mark::Outline {
                    points: quad(x0, line.top, x1, line.bottom),
                    tint: Tint::TextRange,
                    dashed: false,
                    filled: true,
                });
            }
        }
        let (at, height) = edit.layout().caret(edit.caret);
        marks.push(Mark::Outline {
            points: vec![screen(at.x, at.y), screen(at.x, at.y + height)],
            tint: Tint::Caret,
            dashed: false,
            filled: false,
        });
    }
}
