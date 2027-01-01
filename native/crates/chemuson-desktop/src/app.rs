//! Estado de la aplicación y sus operaciones.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use chemuson_document::{Document, Selection, Settings};
use chemuson_editor::{DrawOptions, Editor, Request, Tool};
use egui::{Context, TextureHandle, TextureId, Vec2};

use crate::canvas::{self, Canvas};
use crate::dialogs::Dialog;
use crate::files::{self, AfterSave, Chooser, Folders, Purpose, Question};
use crate::prefs::{Panel, Prefs};
use crate::theme::{self, Appearance, Palette};
use crate::toolbox::LastTools;

pub struct Tab {
    pub id: u64,
    pub editor: Editor,
    pub path: Option<PathBuf>,
    pub name: String,
    pub canvas: Canvas,
    pub sync: crate::review::Sync,
    pub proposals: crate::clean::Proposals,
    /// Se encaja en cuanto se conoce el tamaño de la ventana.
    fit: bool,
    /// Revisión guardada en la copia de recuperación.
    recovered: Option<u64>,
}

impl Tab {
    pub fn is_modified(&self) -> bool {
        self.editor.document.is_modified()
    }
}

pub struct Toast {
    pub text: String,
    pub error: bool,
    pub until: Instant,
}

pub struct App {
    pub folders: Folders,
    pub prefs: Prefs,
    saved_prefs: Prefs,
    pub palette: Palette,
    applied: Option<(Palette, f32)>,
    pub system_dark: Option<bool>,
    pub tabs: Vec<Tab>,
    pub active: usize,
    next_tab: u64,
    untitled: u32,
    pub options: DrawOptions,
    pub last: LastTools,
    pub board: crate::clipboard::Board,
    pub jobs: crate::jobs::Jobs,
    pub analysis: crate::analysis::Analysis,
    /// La numeración que se ve encima del dibujo sin estar en él.
    pub guide: crate::guide::Guide,
    /// La ventana de análisis elemental, que vive aunque se cierre.
    pub elemental: crate::elemental::Elemental,
    /// La muestra del aspecto del trazo, con la clave de lo que enseña.
    pub sample: Option<(String, egui::TextureHandle)>,
    pub viewer: crate::viewer3d::Viewer,
    pub library: crate::templates::Library,
    pub dialog: Option<Dialog>,
    /// Lo que se sabe de una versión nueva, si alguien lo ha preguntado.
    pub updates: Option<crate::updates::Found>,
    pub search: Option<crate::shell::Search>,
    pub toast: Option<Toast>,
    pub menu: Option<(chemuson_document::Point, bool)>,
    pub label: Option<crate::dialogs::LabelEdit>,
    chooser: Chooser,
    pub keeper: files::Keeper,
    ctx: Option<Context>,
    title: String,
    shown_title: String,
    fullscreen: (bool, bool),
    quitting: bool,
    finished: bool,
    last_autosave: Instant,
    thumbnails: std::cell::RefCell<HashMap<(String, u32, u32), TextureHandle>>,
    /// Duración de los últimos fotogramas, en milisegundos.
    pub frames: Vec<f32>,
}

impl App {
    pub fn new(folders: Folders) -> App {
        let prefs = folders.load_prefs();
        // El aspecto del dibujo se aplica antes de que se dibuje nada.
        chemuson_render::use_style(prefs.pen.style(&prefs.drawing));
        let options = DrawOptions {
            fixed_angles: prefs.fixed_angles,
            fixed_lengths: prefs.fixed_lengths,
            angle_step: prefs.angle_step,
            ..DrawOptions::default()
        };
        App {
            keeper: files::Keeper::new(&folders),
            folders,
            saved_prefs: prefs.clone(),
            prefs,
            palette: theme::LIGHT,
            applied: None,
            system_dark: None,
            tabs: Vec::new(),
            active: 0,
            next_tab: 1,
            untitled: 0,
            options,
            last: LastTools::default(),
            board: Default::default(),
            jobs: Default::default(),
            analysis: Default::default(),
            guide: Default::default(),
            elemental: Default::default(),
            sample: None,
            viewer: Default::default(),
            library: Default::default(),
            dialog: None,
            updates: None,
            search: None,
            toast: None,
            menu: None,
            label: None,
            chooser: Chooser::default(),
            ctx: None,
            title: String::new(),
            shown_title: String::new(),
            fullscreen: (false, false),
            quitting: false,
            finished: false,
            last_autosave: Instant::now(),
            thumbnails: Default::default(),
            frames: Vec::new(),
        }
    }

    pub fn start(&mut self, ctx: &Context) {
        theme::install_fonts(ctx);
        ctx.options_mut(|o| {
            // Ctrl + y Ctrl − amplían la hoja, no la interfaz.
            o.zoom_with_keyboard = false;
            o.input_options.line_scroll_speed = 48.0;
        });
        self.ctx = Some(ctx.clone());
        if self.tabs.is_empty() {
            self.new_tab();
        }
        let lost = self.folders.recoverable();
        if !lost.is_empty() && self.dialog.is_none() {
            self.dialog = Some(Dialog::Recovery(lost));
        }
        self.update_theme(ctx);
    }

    pub fn frame(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        self.update_theme(&ctx);
        self.receive_paths();
        self.receive_files(&ctx);
        self.receive_clipboard();
        self.receive_jobs();
        crate::shell::show(self, ui);
        self.handle_requests();
        self.follow_drawing();
        self.autosave(&ctx);
        self.update_title();
    }

    fn update_theme(&mut self, ctx: &Context) {
        let dark = match self.prefs.appearance {
            Appearance::Dark => true,
            Appearance::Light => false,
            Appearance::System => self.system_dark.unwrap_or(false),
        };
        self.palette = if dark { theme::DARK } else { theme::LIGHT };
        let wanted = (self.palette, self.prefs.interface_scale);
        if self.applied != Some(wanted) {
            self.applied = Some(wanted);
            theme::apply(ctx, &self.palette);
            ctx.set_zoom_factor(self.prefs.interface_scale.clamp(0.75, 2.0));
        }
    }

    // --- Documentos ----------------------------------------------------

    pub fn tab(&self) -> Option<&Tab> {
        self.tabs.get(self.active)
    }
    pub fn tab_mut(&mut self) -> Option<&mut Tab> {
        self.tabs.get_mut(self.active)
    }

    pub fn blank_document(&self) -> Document {
        let mut document = Document::new();
        let s = self.prefs.sheet.clone();
        document.edit_settings(|to| {
            to.paper_width = s.width;
            to.paper_height = s.height;
            to.bond_length = s.bond_length;
            to.font_family = s.font_family;
            to.font_size = s.font_size;
            to.use_element_colors = s.element_colors;
            to.show_carbons = s.show_carbons;
            to.show_hydrogens = s.show_hydrogens;
        });
        document.clear_history();
        document.mark_saved();
        document
    }

    pub fn new_tab(&mut self) -> &mut Tab {
        self.untitled += 1;
        let name =
            if self.untitled == 1 { "Sin título".into() } else { format!("Sin título {}", self.untitled) };
        let document = self.blank_document();
        self.add_tab(document, None, name)
    }

    pub fn add_tab(&mut self, document: Document, path: Option<PathBuf>, name: String) -> &mut Tab {
        let tool = self.tool();
        self.leave_tab();
        let mut editor = Editor::new(document);
        if !matches!(tool, Tool::Place(_)) {
            editor.set_tool(tool);
        }
        let id = self.next_tab;
        self.next_tab += 1;
        self.tabs.push(Tab {
            id,
            editor,
            path,
            name,
            canvas: Canvas::default(),
            sync: Default::default(),
            proposals: Default::default(),
            fit: true,
            recovered: None,
        });
        self.active = self.tabs.len() - 1;
        let last = self.tabs.len() - 1;
        &mut self.tabs[last]
    }

    /// Cierra lo que esté a medias antes de mirar otro documento.
    fn leave_tab(&mut self) {
        self.label = None;
        self.menu = None;
        if let Some(tab) = self.tab_mut() {
            tab.editor.finish();
        }
    }

    pub fn activate(&mut self, index: usize) {
        if index < self.tabs.len() && index != self.active {
            let tool = self.tool();
            self.leave_tab();
            self.active = index;
            self.editor(|e| e.set_tool(tool));
        }
    }

    pub fn step_tab(&mut self, step: i32) {
        if !self.tabs.is_empty() {
            let count = self.tabs.len() as i32;
            self.activate((self.active as i32 + step).rem_euclid(count) as usize);
        }
    }

    pub fn open_path(&mut self, path: &Path) {
        let path = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
        if let Some(i) = self.tabs.iter().position(|t| t.path.as_deref() == Some(&*path)) {
            self.activate(i);
            return;
        }
        if crate::chemistry::is_chemical(&path) {
            return self.open_chemical(path);
        }
        match chemuson_document::load_file(&path) {
            Ok(document) => {
                let name = file_name(&path);
                self.replace_blank();
                self.add_tab(document, Some(path.clone()), name);
                self.prefs.remember(path);
            }
            Err(error) => {
                self.prefs.recent.retain(|p| *p != path);
                self.fail(format!("No se pudo abrir «{}»: {error}", file_name(&path)));
            }
        }
    }

    /// Un documento vacío sin tocar deja su sitio al que se abre.
    pub(crate) fn replace_blank(&mut self) {
        if let [only] = &self.tabs[..] {
            if only.path.is_none() && !only.is_modified() && only.editor.document.is_empty() {
                self.tabs.clear();
                self.active = 0;
            }
        }
    }

    pub fn save(&mut self, choose: bool) {
        self.save_then(choose, AfterSave::Nothing);
    }

    pub fn save_then(&mut self, choose: bool, then: AfterSave) {
        self.editor(|e| e.finish());
        self.settle_stereo(self.active);
        let Some(tab) = self.tab() else { return };
        match tab.path.clone().filter(|p| !choose && p.extension().is_some_and(|e| e == "cmsn")) {
            Some(path) => _ = self.write(tab.id, &path, then),
            None => {
                let name = Path::new(&tab.name).with_extension("cmsn").to_string_lossy().into_owned();
                let purpose = Purpose::SaveAs { tab: tab.id, then };
                self.choose(
                    purpose,
                    "Guardar documento",
                    vec![("Documento de ChemUSON", &["cmsn"])],
                    Some(name),
                );
            }
        }
    }

    fn write(&mut self, id: u64, path: &Path, then: AfterSave) -> bool {
        let Some(index) = self.tabs.iter().position(|t| t.id == id) else { return false };
        let tab = &mut self.tabs[index];
        if let Err(error) = chemuson_document::save_file(path, &tab.editor.document) {
            self.fail(format!("No se pudo guardar en «{}»: {error}", path.display()));
            self.quitting = false;
            return false;
        }
        tab.editor.document.mark_saved();
        tab.name = file_name(path);
        tab.path = Some(path.to_path_buf());
        self.drop_recovery(index);
        self.prefs.remember(path.to_path_buf());
        self.say(format!("Guardado en {}", path.display()));
        match then {
            AfterSave::Nothing => {}
            AfterSave::CloseTab => self.close_tab(index),
            AfterSave::Quit => self.continue_quit(),
        }
        true
    }

    fn drop_recovery(&mut self, index: usize) {
        let tab = &mut self.tabs[index];
        if tab.recovered.take().is_some() {
            self.keeper.discard(self.folders.recovery_file(tab.id));
        }
    }

    pub fn ask_close(&mut self, index: usize) {
        let Some(tab) = self.tabs.get_mut(index) else { return };
        tab.editor.finish();
        if tab.is_modified() {
            self.activate(index);
            self.dialog = Some(Dialog::Unsaved { then: AfterSave::CloseTab });
        } else {
            self.close_tab(index);
        }
    }

    pub fn close_tab(&mut self, index: usize) {
        if index >= self.tabs.len() {
            return;
        }
        self.label = None;
        self.menu = None;
        self.drop_recovery(index);
        let tool = self.tool();
        self.tabs.remove(index);
        if self.active > index || self.active >= self.tabs.len() {
            self.active = self.active.saturating_sub(1);
        }
        if self.tabs.is_empty() {
            self.untitled = 0;
            self.new_tab();
        }
        self.editor(|e| e.set_tool(tool));
    }

    pub fn ask_quit(&mut self) {
        self.editor(|e| e.finish());
        self.quitting = true;
        self.continue_quit();
    }

    pub fn cancel_quit(&mut self) {
        self.quitting = false;
    }

    /// Pregunta por cada documento sin guardar y termina cuando no queda ninguno.
    pub fn continue_quit(&mut self) {
        if !self.quitting {
            return;
        }
        match self.tabs.iter().position(Tab::is_modified) {
            Some(index) => {
                self.activate(index);
                self.dialog = Some(Dialog::Unsaved { then: AfterSave::Quit });
            }
            None => self.finished = true,
        }
    }

    pub fn discard_current(&mut self, then: AfterSave) {
        let index = self.active;
        match then {
            AfterSave::Quit => {
                self.tabs[index].editor.document.mark_saved();
                self.drop_recovery(index);
                self.continue_quit();
            }
            _ => self.close_tab(index),
        }
    }

    pub fn restore(&mut self, copy: &files::Recovery) {
        match chemuson_document::load_file(&copy.file) {
            Ok(mut document) => {
                document.mark_unsaved();
                self.replace_blank();
                let name = if copy.name.is_empty() { "Recuperado".to_owned() } else { copy.name.clone() };
                self.add_tab(document, copy.original.clone(), name);
                copy.discard();
            }
            Err(error) => self.fail(format!("No se pudo recuperar «{}»: {error}", copy.name)),
        }
    }

    fn autosave(&mut self, ctx: &Context) {
        let period = Duration::from_secs(self.prefs.autosave_seconds.max(5));
        if self.prefs.autosave_seconds == 0 || !self.tabs.iter().any(Tab::is_modified) {
            return;
        }
        if self.last_autosave.elapsed() < period {
            ctx.request_repaint_after(period.saturating_sub(self.last_autosave.elapsed()));
            return;
        }
        if self.tabs.iter().any(|t| t.editor.is_busy() || t.canvas.is_dragging()) {
            return;
        }
        self.last_autosave = Instant::now();
        self.write_recovery();
    }

    /// Escribe en otro hilo una copia de lo que no está guardado.
    pub fn write_recovery(&mut self) {
        for tab in &mut self.tabs {
            let revision = tab.editor.document.revisions().content;
            if tab.is_modified() && tab.recovered != Some(revision) {
                tab.recovered = Some(revision);
                let text = chemuson_document::persistence::to_string(&tab.editor.document);
                self.keeper.write(
                    self.folders.recovery_file(tab.id),
                    tab.name.clone(),
                    tab.path.clone(),
                    text,
                );
            }
        }
    }

    // --- Archivos ------------------------------------------------------

    pub(crate) fn choose(
        &mut self,
        purpose: Purpose,
        title: &'static str,
        filters: Vec<files::Filter>,
        name: Option<String>,
    ) {
        if let Some(ctx) = &self.ctx {
            let folder = self.prefs.folder.clone();
            self.chooser.ask(Question { purpose, title, filters, folder, name }, ctx);
        }
    }

    pub fn ask_open(&mut self) {
        let filters: Vec<files::Filter> = vec![
            (
                "Documentos y estructuras",
                &["cmsn", "json", "mol", "sdf", "sd", "smi", "smiles", "cml", "cdx", "cdxml", "inchi"],
            ),
            ("Todos los archivos", &["*"]),
        ];
        self.choose(Purpose::Open, "Abrir", filters, None);
    }

    pub fn ask_export(&mut self, format: &'static str) {
        self.editor(|e| e.finish());
        let Some(tab) = self.tab() else { return };
        let (id, name) = (tab.id, Path::new(&tab.name).with_extension(format).to_string_lossy().into_owned());
        let filter: files::Filter = match format {
            "png" => ("Imagen PNG", &["png"]),
            "svg" => ("Dibujo SVG", &["svg"]),
            "pdf" => ("Documento PDF", &["pdf"]),
            "mol" => ("Molfile", &["mol"]),
            "sdf" => ("Estructuras SDF", &["sdf"]),
            "cml" => ("Chemical Markup Language", &["cml"]),
            "smi" => ("SMILES", &["smi"]),
            "inchi" => ("InChI", &["inchi"]),
            _ => ("Metaarchivo EMF", &["emf"]),
        };
        self.choose(Purpose::Export { tab: id, format }, "Exportar", vec![filter], Some(name));
    }

    pub fn ask_templates(&mut self, export: bool) {
        let filter = vec![("Biblioteca de plantillas", &["json"][..])];
        if export {
            let name = Some("plantillas.json".to_owned());
            self.choose(Purpose::ExportTemplates, "Exportar plantillas", filter, name);
        } else {
            self.choose(Purpose::ImportTemplates, "Importar plantillas", filter, None);
        }
    }

    fn receive_paths(&mut self) {
        while let Ok((purpose, paths)) = self.chooser.chosen.try_recv() {
            self.chooser.busy = false;
            if paths.is_empty() {
                self.quitting = false;
                continue;
            }
            self.use_paths(purpose, paths);
        }
    }

    pub fn use_paths(&mut self, purpose: Purpose, paths: Vec<PathBuf>) {
        match purpose {
            Purpose::Open => paths.iter().for_each(|p| self.open_path(p)),
            Purpose::SaveAs { tab, then } => {
                let path = with_extension(&paths[0], "cmsn");
                self.write(tab, &path, then);
            }
            Purpose::Export { tab, format } => {
                let path = with_extension(&paths[0], format);
                self.export(tab, format, &path);
            }
            Purpose::Image => paths.iter().for_each(|p| self.insert_image(p)),
            Purpose::Model { format } => self.export_model(format, &paths[0]),
            Purpose::ImportTemplates => self.import_templates(&paths[0]),
            Purpose::ExportTemplates => self.export_templates(&with_extension(&paths[0], "json")),
        }
    }

    /// Exporta la selección o, si no hay, todo lo dibujado.
    pub fn export(&mut self, id: u64, format: &'static str, path: &Path) {
        if matches!(format, "mol" | "sdf" | "cml" | "smi" | "inchi") {
            if let Some(index) = self.tabs.iter().position(|t| t.id == id) {
                self.export_chemical(index, format, path.to_path_buf());
            }
            return;
        }
        let dpi = self.prefs.image_dpi;
        let clear = self.prefs.transparent_images;
        let Some(tab) = self.tabs.iter_mut().find(|t| t.id == id) else { return };
        let result = export_bytes(&mut tab.editor, format, dpi, clear, &tab.name)
            .and_then(|bytes| files_write(path, &bytes).map_err(|e| e.to_string()));
        match result {
            Ok(()) => self.say(format!("Exportado a {}", path.display())),
            Err(error) => self.fail(format!("No se pudo exportar: {error}")),
        }
    }

    pub fn insert_image(&mut self, path: &Path) {
        let mime = match path.extension().and_then(|e| e.to_str()).map(str::to_lowercase).as_deref() {
            Some("png") => "image/png",
            Some("jpg" | "jpeg") => "image/jpeg",
            Some("svg") => "image/svg+xml",
            _ => return self.fail("Formato de imagen no admitido. Usa PNG, JPEG o SVG.".into()),
        };
        match std::fs::read(path) {
            Ok(data) => {
                let name = file_name(path);
                self.place_image(data, mime, Some(name));
            }
            Err(error) => self.fail(format!("No se pudo leer la imagen: {error}")),
        }
    }

    pub fn place_image(&mut self, data: Vec<u8>, mime: &str, name: Option<String>) {
        let mut placed = false;
        self.editor(|e| {
            let at = e.insertion_point();
            let s = e.document.settings();
            let limit = (s.paper_width * 0.6, s.paper_height * 0.6);
            let id = e.edit(|d, _| chemuson_editor::insert::image(d, data, mime, name, at, limit));
            if let Some(id) = id {
                placed = true;
                e.set_tool(Tool::Select);
                e.select(Selection { annotations: [id].into(), ..Selection::default() });
            }
        });
        if !placed {
            self.fail("La imagen está dañada o tiene un formato no admitido.".into());
        }
    }

    fn receive_files(&mut self, ctx: &Context) {
        let dropped = ctx.input(|i| i.raw.dropped_files.clone());
        for file in dropped {
            let path = file.path().to_path_buf();
            let extension = path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_lowercase();
            if matches!(&*extension, "png" | "jpg" | "jpeg" | "svg") {
                self.insert_image(&path);
            } else {
                self.open_path(&path);
            }
        }
    }

    // --- Edición -------------------------------------------------------

    pub fn editor(&mut self, action: impl FnOnce(&mut Editor)) {
        let options = self.options.clone();
        if let Some(tab) = self.tabs.get_mut(self.active) {
            tab.editor.options = options;
            action(&mut tab.editor);
        }
    }

    pub fn change<T>(&mut self, action: impl FnOnce(&mut Document, &Selection) -> T) {
        self.editor(|e| _ = e.edit(action));
    }

    pub fn attempt(&mut self, action: impl FnOnce(&mut Document, &Selection) -> Result<(), &'static str>) {
        self.editor(|e| _ = e.attempt(action));
    }

    pub fn tool(&self) -> Tool {
        self.tab().map_or(Tool::Select, |t| t.editor.tool().clone())
    }

    pub fn editing_text(&self) -> bool {
        self.tab().is_some_and(|t| t.editor.is_editing_text())
    }

    pub fn set_tool(&mut self, tool: Tool) {
        match &tool {
            Tool::Arrow(kind) => self.last.arrow = kind.clone(),
            Tool::Bracket(kind) => self.last.bracket = kind.clone(),
            Tool::Orbital(kind) => self.last.orbital = kind.clone(),
            Tool::Energy(kind) => self.last.energy = kind.clone(),
            Tool::Charge(mode) => self.last.charge = *mode,
            Tool::Symbol(symbol) => self.last.symbol = *symbol,
            _ => {}
        }
        self.editor(|e| e.set_tool(tool));
    }

    pub fn setting(&self, read: impl FnOnce(&Settings) -> bool) -> bool {
        self.tab().is_some_and(|t| read(t.editor.document.settings()))
    }

    pub fn toggle_setting(&mut self, field: impl Fn(&mut Settings) -> &mut bool) {
        self.change(|d, _| {
            d.edit_settings(|s| {
                let value = field(s);
                *value = !*value;
            });
        });
    }

    pub fn set_numbering(&mut self, mode: chemuson_document::numbering::Numbering) {
        self.change(|d, _| d.edit_settings(|s| s.numbering = mode));
    }

    pub(crate) fn context(&self) -> Context {
        self.ctx.clone().unwrap_or_default()
    }

    pub fn show_panel(&mut self, panel: Panel) {
        self.prefs.panel = panel;
        self.prefs.inspector = true;
    }

    pub fn open_search(&mut self) {
        self.search = Some(Default::default());
    }

    pub fn say(&mut self, text: impl Into<String>) {
        self.toast =
            Some(Toast { text: text.into(), error: false, until: Instant::now() + Duration::from_secs(4) });
    }

    pub fn fail(&mut self, text: String) {
        self.toast = Some(Toast { text, error: true, until: Instant::now() + Duration::from_secs(12) });
    }

    pub(crate) fn handle_requests(&mut self) {
        let Some(tab) = self.tab_mut() else { return };
        for request in tab.editor.take_requests() {
            match request {
                Request::Menu(at) => self.menu = Some((at, true)),
                Request::Label { atom, text } => {
                    self.label = Some(crate::dialogs::LabelEdit::new(atom, text))
                }
                Request::BondLength(bond) => {
                    let length =
                        self.tab().and_then(|t| crate::inspector::bond_length(&t.editor.document, bond));
                    if let Some(length) = length {
                        self.dialog = Some(Dialog::BondLength { bond, length });
                    }
                }
                Request::Status(text) => self.say(text),
                Request::ToolChanged => {}
            }
        }
    }

    /// Prepara la pestaña activa antes de dibujarla.
    pub(crate) fn prepare(&mut self, size: Vec2) {
        let (options, issues) = (self.options.clone(), self.prefs.show_issues);
        let Some(tab) = self.tab_mut() else { return };
        tab.editor.options = options;
        tab.editor.show_issues = issues;
        if std::mem::take(&mut tab.fit) {
            tab.editor.size = (f64::from(size.x), f64::from(size.y));
            tab.editor.fit(1.0);
        }
    }

    // --- Ventana -------------------------------------------------------

    pub fn window_size(&self) -> ((f64, f64), bool) {
        (self.prefs.window, self.prefs.maximized)
    }

    pub fn take_title(&mut self) -> Option<String> {
        (self.title != self.shown_title).then(|| {
            self.shown_title = self.title.clone();
            self.title.clone()
        })
    }

    fn update_title(&mut self) {
        self.title = match self.tab() {
            Some(tab) => format!("{}{} — ChemUSON", if tab.is_modified() { "• " } else { "" }, tab.name),
            None => "ChemUSON".into(),
        };
    }

    pub fn toggle_fullscreen(&mut self) {
        self.fullscreen.0 = !self.fullscreen.0;
    }

    pub fn take_fullscreen(&mut self) -> Option<bool> {
        let (wanted, shown) = self.fullscreen;
        self.fullscreen.1 = wanted;
        (wanted != shown).then_some(wanted)
    }

    /// Resumen del estado visible, para el diario de pruebas.
    pub fn describe(&self) -> String {
        let Some(tab) = self.tab() else { return "sin documento".into() };
        let (graph, s) = (tab.editor.document.graph(), &tab.editor.selection);
        let sum = graph.atoms().fold((0.0, 0.0), |sum, a| (sum.0 + a.x, sum.1 + a.y));
        let n = graph.atoms().len().max(1) as f64;
        format!(
            "pestaña {}/{} átomos {} enlaces {} objetos {} selección {} centro {:.1},{:.1} herramienta {:?} modificado {}",
            self.active + 1,
            self.tabs.len(),
            graph.atoms().len(),
            graph.bonds().len(),
            tab.editor.document.annotations().len(),
            s.len(),
            sum.0 / n,
            sum.1 / n,
            tab.editor.tool(),
            tab.is_modified()
        )
    }

    pub fn is_finished(&self) -> bool {
        self.finished
    }

    pub fn close(&mut self, size: (f64, f64), maximized: bool) {
        self.prefs.maximized = maximized;
        if !maximized {
            self.prefs.window = size;
        }
        self.store_prefs();
    }

    /// Vuelve a aplicar el aspecto del dibujo y borra lo ya dibujado para que
    /// se vuelva a construir con él.
    pub fn apply_pen(&mut self) {
        chemuson_render::use_style(self.prefs.pen.style(&self.prefs.drawing));
        for tab in &mut self.tabs {
            tab.editor.invalidate_scene();
        }
    }

    pub fn store_prefs(&mut self) {
        self.prefs.fixed_angles = self.options.fixed_angles;
        self.prefs.fixed_lengths = self.options.fixed_lengths;
        self.prefs.angle_step = self.options.angle_step;
        if self.prefs != self.saved_prefs {
            match self.folders.save_prefs(&self.prefs) {
                Ok(()) => self.saved_prefs = self.prefs.clone(),
                Err(error) => eprintln!("No se pudieron guardar las preferencias: {error}"),
            }
        }
    }

    pub fn frame_time(&mut self, time: Duration) {
        if self.frames.len() >= 600 {
            self.frames.drain(..300);
        }
        self.frames.push(time.as_secs_f32() * 1000.0);
    }

    pub fn thumbnail(
        &self,
        ctx: &Context,
        key: &str,
        size: Vec2,
        build: impl FnOnce(&mut Document),
    ) -> Option<TextureId> {
        let scale = ctx.pixels_per_point();
        let (w, h) = ((size.x * scale).round() as u32, (size.y * scale).round() as u32);
        let mut cache = self.thumbnails.borrow_mut();
        if let Some(found) = cache.get(&(key.to_owned(), w, h)) {
            return Some(found.id());
        }
        let mut document = Document::new();
        build(&mut document);
        let image = canvas::preview(&document, w, h, f64::from(3.0 * scale))?;
        let image = egui::ColorImage::from_rgba_unmultiplied([w as usize, h as usize], &image.rgba);
        let texture = ctx.load_texture(format!("miniatura-{key}"), image, egui::TextureOptions::LINEAR);
        let id = texture.id();
        cache.insert((key.to_owned(), w, h), texture);
        Some(id)
    }
}

pub fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(|| path.display().to_string(), |n| n.to_string_lossy().into_owned())
}

fn with_extension(path: &Path, extension: &str) -> PathBuf {
    if path.extension().is_some_and(|e| e.eq_ignore_ascii_case(extension)) {
        path.to_path_buf()
    } else {
        let mut name = path.file_name().unwrap_or_default().to_os_string();
        name.push(format!(".{extension}"));
        path.with_file_name(name)
    }
}

pub(crate) fn files_write(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    chemuson_document::persistence::write_atomic(path, bytes)
}

pub fn export_bytes(
    editor: &mut Editor,
    format: &str,
    dpi: f64,
    clear: bool,
    title: &str,
) -> Result<Vec<u8>, String> {
    let scene = match editor.capture() {
        Some(part) => std::sync::Arc::new(chemuson_render::build(part.document())),
        None => editor.scene(),
    };
    render_bytes(&scene, format, dpi, clear, title)
}

pub fn render_bytes(
    scene: &chemuson_render::scene::Scene,
    format: &str,
    dpi: f64,
    clear: bool,
    title: &str,
) -> Result<Vec<u8>, String> {
    use chemuson_render::{emf, pdf, png, scene::Color, svg};
    let area = scene.bounds().ok_or("no hay nada dibujado")?.grown(6.0);
    let white = (!clear).then_some(Color { r: 255, g: 255, b: 255, a: 255 });
    Ok(match format {
        "png" => {
            let scale = png::fitting_scale(area, dpi / 96.0);
            let image = png::image(scene, area, scale, white).ok_or("la imagen es demasiado grande")?;
            png::encode(&image, scale)?
        }
        "svg" => svg::write(scene, area, white).into_bytes(),
        "pdf" => pdf::write(scene, &[pdf::Page::fitted(area)], None, title),
        "emf" => emf::write(scene, area),
        other => return Err(format!("formato desconocido: {other}")),
    })
}
