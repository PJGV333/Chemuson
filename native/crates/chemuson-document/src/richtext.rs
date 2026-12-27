//! Texto con formato: lectura y escritura del HTML que guarda ChemUSON.
//!
//! Los documentos históricos contienen el HTML de `QTextDocument`. Aquí se
//! interpreta el subconjunto que produce el editor y se vuelve a escribir de
//! forma que la aplicación histórica también lo entienda.

use std::fmt::Write;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Script {
    #[default]
    Normal,
    Sub,
    Super,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Align {
    #[default]
    Left,
    Center,
    Right,
    Justify,
}

#[derive(Clone, Debug, PartialEq)]
pub struct TextStyle {
    pub family: String,
    pub size_pt: f64,
    pub bold: bool,
    pub italic: bool,
    pub underline: bool,
    pub script: Script,
    /// Color `#rrggbb`.
    pub color: String,
}

impl Default for TextStyle {
    fn default() -> Self {
        TextStyle {
            family: "Arial".into(),
            size_pt: 11.0,
            bold: false,
            italic: false,
            underline: false,
            script: Script::Normal,
            color: "#000000".into(),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Run {
    pub text: String,
    pub style: TextStyle,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Paragraph {
    pub align: Align,
    pub runs: Vec<Run>,
}

impl Paragraph {
    pub fn text(&self) -> String {
        self.runs.iter().map(|run| run.text.as_str()).collect()
    }
    fn push(&mut self, text: &str, style: &TextStyle) {
        if text.is_empty() {
            return;
        }
        match self.runs.last_mut() {
            Some(run) if run.style == *style => run.text.push_str(text),
            _ => self.runs.push(Run { text: text.to_owned(), style: style.clone() }),
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct RichText {
    /// Estilo del texto nuevo y de los párrafos vacíos.
    pub base: TextStyle,
    pub paragraphs: Vec<Paragraph>,
}

impl RichText {
    pub fn plain(text: &str, base: TextStyle) -> Self {
        let mut result = RichText { base, paragraphs: Vec::new() };
        result.set_plain(text);
        result
    }

    pub fn set_plain(&mut self, text: &str) {
        let align = self.paragraphs.first().map(|p| p.align).unwrap_or_default();
        self.paragraphs = text
            .split(['\n', '\u{2029}', '\u{2028}'])
            .map(|line| {
                let mut paragraph = Paragraph { align, runs: Vec::new() };
                paragraph.push(line, &self.base);
                paragraph
            })
            .collect();
    }

    pub fn text(&self) -> String {
        let lines: Vec<String> = self.paragraphs.iter().map(Paragraph::text).collect();
        lines.join("\n")
    }

    pub fn is_blank(&self) -> bool {
        self.paragraphs.iter().all(|p| p.runs.iter().all(|run| run.text.trim().is_empty()))
    }

    /// Cambia el estilo de todo el texto y del texto que se escriba después.
    pub fn restyle(&mut self, mut change: impl FnMut(&mut TextStyle)) {
        change(&mut self.base);
        for run in self.paragraphs.iter_mut().flat_map(|p| &mut p.runs) {
            change(&mut run.style);
        }
    }

    /// Texto plano con marcas `_{…}` y `^{…}` para editarlo en una caja simple.
    pub fn to_markup(&self) -> String {
        let mut out = String::new();
        for (index, paragraph) in self.paragraphs.iter().enumerate() {
            if index > 0 {
                out.push('\n');
            }
            for run in &paragraph.runs {
                let escaped = run.text.replace('\\', "\\\\").replace('_', "\\_").replace('^', "\\^");
                match run.style.script {
                    Script::Normal => out.push_str(&escaped),
                    Script::Sub => _ = write!(out, "_{{{escaped}}}"),
                    Script::Super => _ = write!(out, "^{{{escaped}}}"),
                }
            }
        }
        out
    }

    /// Interpreta las marcas de [`Self::to_markup`]; `_2` y `^+` valen sin llaves.
    /// Conserva el estilo de los tramos que no cambian.
    pub fn from_markup(&self, markup: &str) -> RichText {
        let align =
            |i: usize| self.paragraphs.get(i).or(self.paragraphs.last()).map(|p| p.align).unwrap_or_default();
        let mut paragraphs = Vec::new();
        for (index, line) in markup.split('\n').enumerate() {
            let mut paragraph = Paragraph { align: align(index), runs: Vec::new() };
            let chars: Vec<char> = line.chars().collect();
            let mut i = 0;
            while i < chars.len() {
                let mut style = self.base.clone();
                style.script = Script::Normal;
                match chars[i] {
                    '\\' if i + 1 < chars.len() => {
                        paragraph.push(&chars[i + 1].to_string(), &style);
                        i += 2;
                    }
                    mark @ ('_' | '^') if i + 1 < chars.len() => {
                        style.script = if mark == '_' { Script::Sub } else { Script::Super };
                        if chars[i + 1] == '{' {
                            let mut text = String::new();
                            i += 2;
                            while i < chars.len() && chars[i] != '}' {
                                if chars[i] == '\\' && i + 1 < chars.len() {
                                    i += 1;
                                }
                                text.push(chars[i]);
                                i += 1;
                            }
                            i += 1;
                            paragraph.push(&text, &style);
                        } else {
                            paragraph.push(&chars[i + 1].to_string(), &style);
                            i += 2;
                        }
                    }
                    c => {
                        paragraph.push(&c.to_string(), &style);
                        i += 1;
                    }
                }
            }
            paragraphs.push(paragraph);
        }
        let mut result = RichText { base: self.base.clone(), paragraphs };
        result.recover_styles(self);
        result
    }

    /// Copia familia, tamaño, color y énfasis de los caracteres comunes al
    /// principio y al final de cada párrafo.
    fn recover_styles(&mut self, old: &RichText) {
        let flat = |paragraph: &Paragraph| -> Vec<(char, TextStyle)> {
            paragraph.runs.iter().flat_map(|run| run.text.chars().map(|c| (c, run.style.clone()))).collect()
        };
        for (new, old) in self.paragraphs.iter_mut().zip(&old.paragraphs) {
            let (mut chars, before) = (flat(new), flat(old));
            let limit = chars.len().min(before.len());
            let same = |a: &(char, TextStyle), b: &(char, TextStyle)| a.0 == b.0 && a.1.script == b.1.script;
            let head = (0..limit).take_while(|i| same(&chars[*i], &before[*i])).count();
            let tail = (1..=limit - head)
                .take_while(|i| same(&chars[chars.len() - i], &before[before.len() - i]))
                .count();
            for i in 0..head {
                chars[i].1 = before[i].1.clone();
            }
            for i in 1..=tail {
                let position = chars.len() - i;
                chars[position].1 = before[before.len() - i].1.clone();
            }
            let mut rebuilt = Paragraph { align: new.align, runs: Vec::new() };
            for (c, style) in chars {
                rebuilt.push(&c.to_string(), &style);
            }
            *new = rebuilt;
        }
    }

    pub fn from_html(html: &str, base: TextStyle) -> RichText {
        Parser::new(base).run(html)
    }

    pub fn to_html(&self) -> String {
        let mut out =
            String::from("<!DOCTYPE HTML><html><head><meta charset=\"utf-8\" /></head><body style=\"");
        write_style(&mut out, &self.base);
        out.push_str("\">");
        for paragraph in &self.paragraphs {
            let align = match paragraph.align {
                Align::Left => "",
                Align::Center => " align=\"center\"",
                Align::Right => " align=\"right\"",
                Align::Justify => " align=\"justify\"",
            };
            let empty = if paragraph.runs.is_empty() { "-qt-paragraph-type:empty; " } else { "" };
            _ = write!(
                out,
                "<p{align} style=\"{empty}margin-top:0px; margin-bottom:0px; margin-left:0px; margin-right:0px;\">"
            );
            for run in &paragraph.runs {
                out.push_str("<span style=\"");
                write_style(&mut out, &run.style);
                match run.style.script {
                    Script::Normal => {}
                    Script::Sub => out.push_str(" vertical-align:sub;"),
                    Script::Super => out.push_str(" vertical-align:super;"),
                }
                out.push_str("\">");
                escape(&mut out, &run.text);
                out.push_str("</span>");
            }
            if paragraph.runs.is_empty() {
                out.push_str("<br />");
            }
            out.push_str("</p>");
        }
        out.push_str("</body></html>");
        out
    }
}

fn write_style(out: &mut String, style: &TextStyle) {
    _ = write!(
        out,
        "font-family:'{}'; font-size:{}pt; font-weight:{}; font-style:{};{} color:{};",
        style.family.replace(['\'', '"', '<', '>'], ""),
        style.size_pt,
        if style.bold { 700 } else { 400 },
        if style.italic { "italic" } else { "normal" },
        if style.underline { " text-decoration: underline;" } else { "" },
        style.color
    );
}

fn escape(out: &mut String, text: &str) {
    let mut previous_space = false;
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            ' ' if previous_space => out.push_str("&nbsp;"),
            c => out.push(c),
        }
        previous_space = c == ' ';
    }
}

/// Fuente guardada con `QFont::toString`.
pub fn apply_qfont(description: &str, style: &mut TextStyle) {
    let fields: Vec<&str> = description.split(',').collect();
    if let Some(family) = fields.first().filter(|f| !f.trim().is_empty()) {
        style.family = family.trim().to_owned();
    }
    let number = |i: usize| fields.get(i).and_then(|f| f.trim().parse::<f64>().ok());
    if let Some(size) = number(1).filter(|size| *size > 0.0) {
        style.size_pt = size;
    }
    // Qt 5 guarda el peso de 0 a 99 (75 es negrita); Qt 6, de 1 a 1000.
    if let Some(weight) = number(4) {
        style.bold = if fields.len() > 11 { weight >= 600.0 } else { weight >= 63.0 };
    }
    style.italic = number(5).is_some_and(|v| v != 0.0);
    style.underline = number(6).is_some_and(|v| v != 0.0);
}

pub fn qfont_string(style: &TextStyle) -> String {
    format!(
        "{},{},-1,5,{},{},{},0,0,0,0,0,0,0,0,1",
        style.family.replace(',', " "),
        style.size_pt,
        if style.bold { 700 } else { 400 },
        i32::from(style.italic),
        i32::from(style.underline)
    )
}

struct Parser {
    stack: Vec<(String, TextStyle)>,
    current: TextStyle,
    result: RichText,
    open: bool,
    /// Etiqueta cuyo contenido no se muestra (`head`, `style`…).
    skip: Option<String>,
}

impl Parser {
    fn new(base: TextStyle) -> Self {
        Parser {
            stack: Vec::new(),
            current: base.clone(),
            result: RichText { base, paragraphs: Vec::new() },
            open: false,
            skip: None,
        }
    }

    fn paragraph(&mut self) -> &mut Paragraph {
        if !self.open || self.result.paragraphs.is_empty() {
            self.result.paragraphs.push(Paragraph::default());
            self.open = true;
        }
        self.result.paragraphs.last_mut().expect("recién creado")
    }

    fn run(mut self, html: &str) -> RichText {
        let mut rest = html;
        while !rest.is_empty() {
            if let Some(after) = rest.strip_prefix("<!--") {
                rest = after.find("-->").map_or("", |end| &after[end + 3..]);
            } else if rest.starts_with('<') {
                let end = rest.find('>').unwrap_or(rest.len() - 1);
                self.tag(&rest[1..end]);
                rest = &rest[end + 1..];
            } else {
                let end = rest.find('<').unwrap_or(rest.len());
                self.text(&rest[..end]);
                rest = &rest[end..];
            }
        }
        // El cierre del cuerpo no añade un párrafo vacío.
        if self.result.paragraphs.is_empty() {
            self.result.paragraphs.push(Paragraph::default());
        }
        self.result
    }

    fn text(&mut self, raw: &str) {
        if self.skip.is_some() {
            return;
        }
        let mut text = String::new();
        let mut space = false;
        for c in raw.chars() {
            // Qt envuelve las líneas largas del HTML: un salto es un espacio.
            if matches!(c, ' ' | '\n' | '\r' | '\t') {
                space = true;
            } else {
                if space {
                    text.push(' ');
                    space = false;
                }
                text.push(c);
            }
        }
        if space {
            text.push(' ');
        }
        if text.trim_matches(' ').is_empty() && (!self.open || raw.contains('\n')) {
            return;
        }
        let text = unescape(&text);
        let style = self.current.clone();
        let paragraph = self.paragraph();
        let text = if paragraph.runs.is_empty() { text.trim_start_matches(' ') } else { &text };
        paragraph.push(text, &style);
    }

    fn tag(&mut self, tag: &str) {
        let tag = tag.trim().trim_end_matches('/');
        let (closing, tag) = match tag.strip_prefix('/') {
            Some(rest) => (true, rest),
            None => (false, tag),
        };
        let (name, attributes) = tag.split_once(char::is_whitespace).unwrap_or((tag, ""));
        let name = name.to_ascii_lowercase();
        if let Some(skipped) = &self.skip {
            if closing && *skipped == name {
                self.skip = None;
            }
            return;
        }
        if closing {
            if name == "p" || name == "div" {
                self.open = false;
            }
            if let Some(position) = self.stack.iter().rposition(|(open, _)| *open == name) {
                self.current = self.stack[position].1.clone();
                self.stack.truncate(position);
            }
            return;
        }
        match name.as_str() {
            "head" | "style" | "script" | "title" => {
                self.skip = Some(name);
                return;
            }
            "br" => {
                // Qt marca con <br /> los párrafos vacíos; ahí no hay salto.
                if self.open && !self.result.paragraphs.last().is_some_and(|p| p.runs.is_empty()) {
                    let align = self.paragraph().align;
                    self.result.paragraphs.push(Paragraph { align, runs: Vec::new() });
                }
                return;
            }
            "!doctype" | "meta" | "img" | "hr" => return,
            _ => {}
        }
        self.stack.push((name.clone(), self.current.clone()));
        match name.as_str() {
            "b" | "strong" => self.current.bold = true,
            "i" | "em" => self.current.italic = true,
            "u" => self.current.underline = true,
            "sub" => self.current.script = Script::Sub,
            "sup" => self.current.script = Script::Super,
            "p" | "div" => {
                self.open = false;
                self.paragraph().align = match attribute(attributes, "align").as_deref() {
                    Some("center") => Align::Center,
                    Some("right") => Align::Right,
                    Some("justify") => Align::Justify,
                    _ => Align::Left,
                };
            }
            _ => {}
        }
        if let Some(color) = attribute(attributes, "color").filter(|_| name == "font") {
            self.current.color = normalize_color(&color).unwrap_or(self.current.color.clone());
        }
        if let Some(css) = attribute(attributes, "style") {
            self.css(&css);
        }
        if name == "body" {
            self.result.base = self.current.clone();
        }
    }

    fn css(&mut self, css: &str) {
        for declaration in css.split(';') {
            let Some((key, value)) = declaration.split_once(':') else {
                continue;
            };
            let value = value.trim();
            match key.trim() {
                "font-family" => {
                    let family = value.split(',').next().unwrap_or(value).trim_matches(['\'', '"', ' ']);
                    if !family.is_empty() {
                        self.current.family = family.to_owned();
                    }
                }
                "font-size" => {
                    let (number, factor) = if let Some(n) = value.strip_suffix("pt") {
                        (n, 1.0)
                    } else if let Some(n) = value.strip_suffix("px") {
                        (n, 0.75)
                    } else {
                        ("", 1.0)
                    };
                    if let Some(size) = number.trim().parse::<f64>().ok().filter(|v| *v > 0.0) {
                        self.current.size_pt = size * factor;
                    }
                }
                "font-weight" => {
                    self.current.bold = value == "bold" || value.parse::<f64>().is_ok_and(|w| w >= 600.0);
                }
                "font-style" => self.current.italic = matches!(value, "italic" | "oblique"),
                "text-decoration" => self.current.underline = value.contains("underline"),
                "vertical-align" => {
                    self.current.script = match value {
                        "sub" => Script::Sub,
                        "super" => Script::Super,
                        _ => Script::Normal,
                    }
                }
                "color" => {
                    if let Some(color) = normalize_color(value) {
                        self.current.color = color;
                    }
                }
                _ => {}
            }
        }
    }
}

/// `#rrggbb` a partir de las formas de color que escribe Qt.
pub fn normalize_color(value: &str) -> Option<String> {
    let value = value.trim();
    if let Some(hex) = value.strip_prefix('#') {
        if !hex.chars().all(|c| c.is_ascii_hexdigit()) {
            return None;
        }
        return match hex.len() {
            3 => Some(format!("#{}", hex.chars().flat_map(|c| [c, c]).collect::<String>())),
            6 => Some(value.to_ascii_lowercase()),
            // Qt guarda #aarrggbb.
            8 => Some(format!("#{}", &hex[2..]).to_ascii_lowercase()),
            _ => None,
        };
    }
    let named = match value.to_ascii_lowercase().as_str() {
        "black" => "#000000",
        "white" => "#ffffff",
        "red" => "#ff0000",
        "blue" => "#0000ff",
        "green" => "#008000",
        "gray" | "grey" => "#808080",
        _ => return None,
    };
    Some(named.to_owned())
}

fn attribute(attributes: &str, name: &str) -> Option<String> {
    let mut rest = attributes.trim_start();
    while !rest.is_empty() {
        let equals = rest.find('=')?;
        let key = rest[..equals].trim();
        rest = rest[equals + 1..].trim_start();
        let (value, after) = match rest.chars().next()? {
            quote @ ('"' | '\'') => {
                let end = rest[1..].find(quote)?;
                (&rest[1..=end], &rest[end + 2..])
            }
            _ => {
                let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
                (&rest[..end], &rest[end..])
            }
        };
        if key.eq_ignore_ascii_case(name) {
            return Some(unescape(value));
        }
        rest = after.trim_start();
    }
    None
}

fn unescape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(start) = rest.find('&') {
        out.push_str(&rest[..start]);
        rest = &rest[start..];
        let entity = rest.find(';').filter(|end| *end <= 10);
        let decoded = entity.and_then(|end| {
            let name = &rest[1..end];
            match name {
                "amp" => Some('&'),
                "lt" => Some('<'),
                "gt" => Some('>'),
                "quot" => Some('"'),
                "apos" => Some('\''),
                "nbsp" => Some(' '),
                _ => {
                    let code = name.strip_prefix('#')?;
                    let number = match code.strip_prefix(['x', 'X']) {
                        Some(hex) => u32::from_str_radix(hex, 16).ok()?,
                        None => code.parse().ok()?,
                    };
                    char::from_u32(number)
                }
            }
        });
        match (decoded, entity) {
            (Some(c), Some(end)) => {
                out.push(c);
                rest = &rest[end + 1..];
            }
            _ => {
                out.push('&');
                rest = &rest[1..];
            }
        }
    }
    out.push_str(rest);
    out.replace('\u{a0}', " ")
}
