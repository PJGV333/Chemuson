//! Composición de texto con formato en líneas.

use chemuson_document::{Align, Point, RichText, Run, Script, TextStyle};
use kurbo::{Affine, Shape};

use crate::font::Font;
use crate::scene::{Color, Prim};

/// Margen alrededor del texto, el mismo de los documentos históricos.
pub const MARGIN: f64 = 4.0;

const SCRIPT: f64 = 0.68;
const SUB_DROP: f64 = 0.16;
const SUPER_RISE: f64 = 0.34;

#[derive(Clone, Debug, PartialEq)]
pub struct Line {
    pub top: f64,
    pub bottom: f64,
    /// Índice, en caracteres, del primer signo de la línea.
    pub start: usize,
    /// Posición del cursor antes de cada signo y tras el último.
    pub carets: Vec<f64>,
}

/// Texto compuesto con el origen en su esquina superior izquierda.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TextLayout {
    pub prims: Vec<Prim>,
    pub width: f64,
    pub height: f64,
    pub lines: Vec<Line>,
}

pub fn font_of(style: &TextStyle) -> Font {
    Font::resolve(&style.family, style.size_pt, style.bold, style.italic)
}

struct Glyph<'a> {
    c: char,
    run: &'a Run,
    advance: f64,
}

fn drawn(style: &TextStyle) -> (Font, f64) {
    let font = font_of(style);
    match style.script {
        Script::Normal => (font, 0.0),
        Script::Sub => (font.scaled(SCRIPT), font.size * SUB_DROP),
        Script::Super => (font.scaled(SCRIPT), -font.size * SUPER_RISE),
    }
}

/// Parte un párrafo en líneas que caben en `limit`, por los espacios.
fn wrap<'a, 'b>(glyphs: &'b [Glyph<'a>], limit: Option<f64>) -> Vec<&'b [Glyph<'a>]> {
    let Some(limit) = limit else { return vec![glyphs] };
    let mut lines = Vec::new();
    let (mut start, mut space, mut width) = (0, None, 0.0);
    let mut i = 0;
    while i < glyphs.len() {
        width += glyphs[i].advance;
        if glyphs[i].c.is_whitespace() {
            space = Some(i + 1);
        } else if width > limit && i > start {
            let cut = space.filter(|cut| *cut > start).unwrap_or(i);
            lines.push(&glyphs[start..cut]);
            start = cut;
            space = None;
            width = glyphs[start..=i].iter().map(|g| g.advance).sum();
        }
        i += 1;
    }
    lines.push(&glyphs[start..]);
    lines
}

/// Compone el texto; `width` es el ancho total fijado, o negativo si es libre.
pub fn layout(content: &RichText, width: f64) -> TextLayout {
    let limit = (width > 0.0).then_some((width - 2.0 * MARGIN).max(1.0));
    let paragraphs: Vec<Vec<Glyph<'_>>> = content
        .paragraphs
        .iter()
        .map(|paragraph| {
            let glyphs = paragraph.runs.iter().flat_map(|run| {
                let font = drawn(&run.style).0;
                run.text.chars().map(move |c| {
                    let advance = if c == '\t' {
                        font.advance(" ") * 8.0
                    } else {
                        font.advance(c.encode_utf8(&mut [0; 4]))
                    };
                    Glyph { c, run, advance }
                })
            });
            glyphs.collect()
        })
        .collect();
    let wrapped: Vec<Vec<&[Glyph<'_>]>> = paragraphs.iter().map(|glyphs| wrap(glyphs, limit)).collect();
    let line_width = |line: &[Glyph<'_>]| -> f64 {
        let end = line.iter().rposition(|g| !g.c.is_whitespace()).map_or(0, |i| i + 1);
        line[..end].iter().map(|g| g.advance).sum()
    };
    let natural = wrapped.iter().flatten().map(|line| line_width(line)).fold(0.0, f64::max);
    let inner = limit.unwrap_or(natural).max(natural);
    let mut result = TextLayout { width: inner + 2.0 * MARGIN, ..TextLayout::default() };
    let (mut y, mut index) = (MARGIN, 0);
    for (paragraph, lines) in content.paragraphs.iter().zip(&wrapped) {
        for (number, line) in lines.iter().enumerate() {
            let fonts = || {
                line.iter()
                    .map(|g| font_of(&g.run.style))
                    .chain(line.is_empty().then(|| font_of(&content.base)))
            };
            let ascent = fonts().map(Font::ascent).fold(0.0, f64::max);
            let descent = fonts().map(Font::descent).fold(0.0, f64::max);
            let free = inner - line_width(line);
            let mut gap = 0.0;
            let mut x = MARGIN
                + match paragraph.align {
                    Align::Left => 0.0,
                    Align::Center => free / 2.0,
                    Align::Right => free,
                    Align::Justify => {
                        let trimmed = line.iter().rposition(|g| !g.c.is_whitespace()).map_or(0, |i| i + 1);
                        let spaces = line[..trimmed].iter().filter(|g| g.c == ' ').count();
                        if number + 1 < lines.len() && spaces > 0 {
                            gap = free / spaces as f64;
                        }
                        0.0
                    }
                };
            let baseline = y + ascent;
            let mut carets = vec![x];
            let mut i = 0;
            while i < line.len() {
                let run = line[i].run;
                let end =
                    line[i..].iter().position(|g| !std::ptr::eq(g.run, run)).map_or(line.len(), |n| i + n);
                put(&mut result.prims, &line[i..end], &mut x, baseline, gap, &mut carets);
                i = end;
            }
            result.lines.push(Line { top: y, bottom: baseline + descent, start: index, carets });
            index += line.len();
            y = baseline + descent;
        }
        index += 1;
    }
    result.height = y + MARGIN;
    result
}

fn put(
    prims: &mut Vec<Prim>,
    glyphs: &[Glyph<'_>],
    x: &mut f64,
    baseline: f64,
    gap: f64,
    carets: &mut Vec<f64>,
) {
    let style = &glyphs[0].run.style;
    let (font, shift) = drawn(style);
    let color = Color::or(Some(&style.color), Color::BLACK);
    let from = *x;
    let mut path = kurbo::BezPath::new();
    for glyph in glyphs {
        if !glyph.c.is_whitespace() {
            let mut outline = font.outline(glyph.c.encode_utf8(&mut [0; 4]));
            outline.apply_affine(Affine::translate((*x, baseline + shift)));
            path.extend(outline);
        }
        *x += glyph.advance + if glyph.c == ' ' { gap } else { 0.0 };
        carets.push(*x);
    }
    if style.underline {
        let top = baseline + shift + font.size * 0.09;
        path.extend(kurbo::Rect::new(from, top, *x, top + (font.size * 0.055).max(0.6)).to_path(0.1));
    }
    if !path.is_empty() {
        prims.push(Prim::fill(path, color));
    }
}

impl TextLayout {
    /// Rectángulo del cursor situado antes del signo `index`.
    pub fn caret(&self, index: usize) -> (Point, f64) {
        let line = self.lines.iter().rev().find(|line| line.start <= index).or(self.lines.first());
        let Some(line) = line else { return (Point::new(MARGIN, MARGIN), 12.0) };
        let at = (index - line.start.min(index)).min(line.carets.len() - 1);
        (Point::new(line.carets[at], line.top), line.bottom - line.top)
    }

    /// Posición del cursor más cercana a un punto.
    pub fn index_at(&self, p: Point) -> usize {
        let Some(line) = self.lines.iter().find(|line| p.y < line.bottom).or(self.lines.last()) else {
            return 0;
        };
        let nearest = line
            .carets
            .iter()
            .enumerate()
            .min_by(|a, b| (a.1 - p.x).abs().total_cmp(&(b.1 - p.x).abs()))
            .map_or(0, |(i, _)| i);
        line.start + nearest
    }
}
