//! Edición de texto con formato dentro del lienzo.

use std::ops::Range;

use chemuson_document::{Align, AnnotationId, Paragraph, RichText, Run, Script, TextStyle};
use chemuson_render::text::{layout, TextLayout};

#[derive(Clone, Debug)]
struct Snapshot {
    content: RichText,
    caret: usize,
    anchor: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Burst {
    Typing,
    Deleting,
    Other,
}

/// Texto que se está editando. Las posiciones cuentan signos y saltos de párrafo.
#[derive(Clone, Debug)]
pub struct TextEdit {
    pub id: AnnotationId,
    pub width: f64,
    content: RichText,
    pub caret: usize,
    pub anchor: usize,
    /// Estilo elegido para lo próximo que se escriba.
    pending: Option<TextStyle>,
    undo: Vec<Snapshot>,
    redo: Vec<Snapshot>,
    burst: Burst,
    layout: TextLayout,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Motion {
    Left,
    Right,
    WordLeft,
    WordRight,
    Up,
    Down,
    Home,
    End,
    Start,
    Finish,
}

/// Cada signo con su estilo; `None` separa párrafos.
type Glyph = Option<(char, TextStyle)>;

fn flatten(content: &RichText) -> Vec<Glyph> {
    let mut result = Vec::new();
    for (i, paragraph) in content.paragraphs.iter().enumerate() {
        if i > 0 {
            result.push(None);
        }
        for run in &paragraph.runs {
            result.extend(run.text.chars().map(|c| Some((c, run.style.clone()))));
        }
    }
    result
}

fn assemble(base: TextStyle, glyphs: &[Glyph], aligns: &[Align]) -> RichText {
    let paragraphs = glyphs
        .split(Option::is_none)
        .enumerate()
        .map(|(i, line)| {
            let mut runs: Vec<Run> = Vec::new();
            for (c, style) in line.iter().flatten() {
                match runs.last_mut() {
                    Some(run) if run.style == *style => run.text.push(*c),
                    _ => runs.push(Run { text: c.to_string(), style: style.clone() }),
                }
            }
            let align = aligns.get(i).or(aligns.last()).copied().unwrap_or_default();
            Paragraph { align, runs }
        })
        .collect();
    RichText { base, paragraphs }
}

impl TextEdit {
    pub fn new(id: AnnotationId, mut content: RichText, width: f64) -> TextEdit {
        if content.paragraphs.is_empty() {
            content.set_plain("");
        }
        let layout = layout(&content, width);
        let caret = flatten(&content).len();
        TextEdit {
            id,
            width,
            content,
            caret,
            anchor: caret,
            pending: None,
            undo: Vec::new(),
            redo: Vec::new(),
            burst: Burst::Other,
            layout,
        }
    }

    pub fn content(&self) -> &RichText {
        &self.content
    }
    pub fn layout(&self) -> &TextLayout {
        &self.layout
    }
    pub fn selection(&self) -> Range<usize> {
        self.caret.min(self.anchor)..self.caret.max(self.anchor)
    }
    fn len(&self) -> usize {
        self.content
            .paragraphs
            .iter()
            .map(|p| p.runs.iter().map(|r| r.text.chars().count()).sum::<usize>() + 1)
            .sum::<usize>()
            - 1
    }

    fn remember(&mut self, burst: Burst) {
        if self.burst != burst || burst == Burst::Other {
            self.undo.push(Snapshot {
                content: self.content.clone(),
                caret: self.caret,
                anchor: self.anchor,
            });
        }
        self.burst = burst;
        self.redo.clear();
    }

    fn set(&mut self, content: RichText) {
        self.layout = layout(&content, self.width);
        self.content = content;
        let end = self.len();
        self.caret = self.caret.min(end);
        self.anchor = self.anchor.min(end);
    }

    fn swap(&mut self, back: bool) -> bool {
        let Some(state) = (if back { self.undo.pop() } else { self.redo.pop() }) else {
            return false;
        };
        let now = Snapshot { content: self.content.clone(), caret: self.caret, anchor: self.anchor };
        if back { &mut self.redo } else { &mut self.undo }.push(now);
        (self.caret, self.anchor) = (state.caret, state.anchor);
        self.set(state.content);
        self.burst = Burst::Other;
        self.pending = None;
        true
    }
    pub fn undo(&mut self) -> bool {
        self.swap(true)
    }
    pub fn redo(&mut self) -> bool {
        self.swap(false)
    }

    /// Estilo en el cursor o al principio de lo marcado.
    pub fn style(&self) -> TextStyle {
        if let Some(style) = &self.pending {
            return style.clone();
        }
        let glyphs = flatten(&self.content);
        let range = self.selection();
        let inside = glyphs.get(range.clone()).and_then(|part| part.iter().flatten().next());
        let before = glyphs[..range.start.min(glyphs.len())].last().and_then(Option::as_ref);
        let after = glyphs.get(range.start).and_then(Option::as_ref);
        inside.or(before).or(after).map_or_else(|| self.content.base.clone(), |(_, style)| style.clone())
    }

    fn paragraph_at(&self, index: usize) -> usize {
        flatten(&self.content)[..index].iter().filter(|g| g.is_none()).count()
    }

    fn splice(&mut self, range: Range<usize>, new: Vec<Glyph>) {
        let mut glyphs = flatten(&self.content);
        let mut aligns: Vec<Align> = self.content.paragraphs.iter().map(|p| p.align).collect();
        let first = self.paragraph_at(range.start);
        let removed = glyphs[range.clone()].iter().filter(|g| g.is_none()).count();
        let added = new.iter().filter(|g| g.is_none()).count();
        aligns.splice(first + 1..first + 1 + removed, vec![aligns[first]; added]);
        let end = range.start + new.len();
        glyphs.splice(range, new);
        let base = self.content.base.clone();
        (self.caret, self.anchor) = (end, end);
        self.set(assemble(base, &glyphs, &aligns));
    }

    pub fn insert(&mut self, text: &str) {
        let clean: Vec<char> = text
            .replace("\r\n", "\n")
            .chars()
            .map(|c| if matches!(c, '\r' | '\u{2028}' | '\u{2029}') { '\n' } else { c })
            .filter(|c| *c == '\n' || !c.is_control())
            .collect();
        if clean.is_empty() {
            return;
        }
        let typed = clean.len() == 1 && !clean[0].is_whitespace() && self.selection().is_empty();
        self.remember(if typed { Burst::Typing } else { Burst::Other });
        let style = self.style();
        let glyphs = clean.into_iter().map(|c| (c != '\n').then(|| (c, style.clone()))).collect();
        self.splice(self.selection(), glyphs);
        if self.pending.is_some() {
            self.pending = Some(style);
        }
    }

    /// Pega texto conservando su formato.
    pub fn insert_rich(&mut self, text: &RichText) {
        self.remember(Burst::Other);
        self.splice(self.selection(), flatten(text));
    }

    /// Fragmento marcado, con su formato.
    pub fn selected(&self) -> Option<RichText> {
        let range = self.selection();
        (!range.is_empty()).then(|| assemble(self.content.base.clone(), &flatten(&self.content)[range], &[]))
    }

    pub fn delete(&mut self, motion: Motion) {
        let mut range = self.selection();
        if range.is_empty() {
            let to = self.target(motion);
            range = self.caret.min(to)..self.caret.max(to);
        }
        if !range.is_empty() {
            self.remember(Burst::Deleting);
            let style = self.style();
            self.splice(range, Vec::new());
            if flatten(&self.content).is_empty() {
                self.pending = Some(style);
            }
        }
    }

    fn target(&self, motion: Motion) -> usize {
        let glyphs = flatten(&self.content);
        let word = |i: usize| glyphs[i].as_ref().is_some_and(|(c, _)| c.is_alphanumeric());
        let line = self.layout.lines.iter().rposition(|l| l.start <= self.caret).unwrap_or(0);
        let ends = |line: usize| {
            let line = &self.layout.lines[line];
            (line.start, line.start + line.carets.len() - 1)
        };
        match motion {
            Motion::Left => self.caret.saturating_sub(1),
            Motion::Right => (self.caret + 1).min(glyphs.len()),
            Motion::WordLeft => {
                let mut i = self.caret;
                while i > 0 && !word(i - 1) {
                    i -= 1;
                }
                while i > 0 && word(i - 1) {
                    i -= 1;
                }
                i
            }
            Motion::WordRight => {
                let mut i = self.caret;
                while i < glyphs.len() && word(i) {
                    i += 1;
                }
                while i < glyphs.len() && !word(i) {
                    i += 1;
                }
                i
            }
            Motion::Up | Motion::Down => {
                let next = if motion == Motion::Up { line.checked_sub(1) } else { Some(line + 1) };
                match next.and_then(|i| self.layout.lines.get(i)) {
                    Some(next) => {
                        let (at, _) = self.layout.caret(self.caret);
                        let y = (next.top + next.bottom) / 2.0;
                        self.layout.index_at(chemuson_document::Point::new(at.x, y))
                    }
                    None if motion == Motion::Up => 0,
                    None => glyphs.len(),
                }
            }
            Motion::Home => ends(line).0,
            Motion::End => ends(line).1.min(glyphs.len()),
            Motion::Start => 0,
            Motion::Finish => glyphs.len(),
        }
    }

    pub fn motion(&mut self, motion: Motion, extend: bool) {
        let range = self.selection();
        self.caret = match motion {
            Motion::Left if !extend && !range.is_empty() => range.start,
            Motion::Right if !extend && !range.is_empty() => range.end,
            _ => self.target(motion),
        };
        if !extend {
            self.anchor = self.caret;
        }
        self.pending = None;
        self.burst = Burst::Other;
    }

    pub fn place(&mut self, index: usize, extend: bool) {
        self.caret = index.min(self.len());
        if !extend {
            self.anchor = self.caret;
        }
        self.pending = None;
        self.burst = Burst::Other;
    }

    pub fn select_all(&mut self) {
        (self.anchor, self.caret) = (0, self.len());
    }

    pub fn select_word(&mut self, index: usize) {
        let glyphs = flatten(&self.content);
        let word = |i: usize| glyphs[i].as_ref().is_some_and(|(c, _)| c.is_alphanumeric());
        let (mut from, mut to) = (index.min(glyphs.len()), index.min(glyphs.len()));
        while from > 0 && word(from - 1) {
            from -= 1;
        }
        while to < glyphs.len() && word(to) {
            to += 1;
        }
        (self.anchor, self.caret) = (from, to);
    }

    /// Cambia el formato de lo marcado o de lo próximo que se escriba.
    pub fn restyle(&mut self, change: impl Fn(&mut TextStyle)) {
        let range = self.selection();
        if range.is_empty() {
            let mut style = self.style();
            change(&mut style);
            if self.len() == 0 {
                self.content.base = style.clone();
            }
            self.pending = Some(style);
            return;
        }
        self.remember(Burst::Other);
        let mut glyphs = flatten(&self.content);
        for (_, style) in glyphs[range].iter_mut().flatten() {
            change(style);
        }
        let aligns: Vec<Align> = self.content.paragraphs.iter().map(|p| p.align).collect();
        self.set(assemble(self.content.base.clone(), &glyphs, &aligns));
    }

    pub fn toggle_script(&mut self, script: Script) {
        let now = self.style().script;
        self.restyle(|style| style.script = if now == script { Script::Normal } else { script });
    }

    pub fn align(&mut self, align: Align) {
        self.remember(Burst::Other);
        let range = self.selection();
        let (from, to) = (self.paragraph_at(range.start), self.paragraph_at(range.end));
        let mut content = self.content.clone();
        for paragraph in &mut content.paragraphs[from..=to] {
            paragraph.align = align;
        }
        self.set(content);
    }
}
