//! Todas las órdenes de la aplicación: menús, atajos y buscador salen de aquí.

use chemuson_chemistry::redraw::Aim;
use chemuson_document::Selection;
use chemuson_editor::transform::{self, Align, Axis};
use chemuson_editor::{projections, Tool};
use egui::{Key, KeyboardShortcut, Modifiers};

use crate::app::App;
use crate::dialogs::Dialog;
use crate::prefs::Panel;
use chemuson_document::numbering::Numbering;

use crate::guide::Mode;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Need {
    Nothing,
    /// Un documento abierto.
    Sheet,
    /// Algo dibujado.
    Content,
    Structure,
    Selection,
    Atoms,
    /// Dos o más objetos.
    Several,
    Bond,
    Undo,
    Redo,
}

pub struct Command {
    pub id: &'static str,
    pub name: &'static str,
    pub help: &'static str,
    pub icon: &'static str,
    /// Atajos separados por espacios; el primero es el que se muestra.
    pub keys: &'static str,
    pub need: Need,
    pub run: fn(&mut App),
    pub checked: Option<fn(&App) -> bool>,
}

const fn command(
    id: &'static str,
    name: &'static str,
    help: &'static str,
    icon: &'static str,
    keys: &'static str,
    need: Need,
    run: fn(&mut App),
) -> Command {
    Command { id, name, help, icon, keys, need, run, checked: None }
}

const fn toggle(
    id: &'static str,
    name: &'static str,
    help: &'static str,
    keys: &'static str,
    run: fn(&mut App),
    checked: fn(&App) -> bool,
) -> Command {
    Command { id, name, help, icon: "", keys, need: Need::Sheet, run, checked: Some(checked) }
}

use Need::{Atoms, Content, Nothing, Several, Sheet, Structure};

pub static COMMANDS: &[Command] = &[
    // Archivo
    command(
        "file.new",
        "Nuevo",
        "Abre una hoja en blanco en otra pestaña.",
        "doc-new",
        "Ctrl+N",
        Nothing,
        |a| {
            a.new_tab();
        },
    ),
    command(
        "file.open",
        "Abrir…",
        "Abre documentos de ChemUSON y archivos químicos.",
        "doc-open",
        "Ctrl+O",
        Nothing,
        App::ask_open,
    ),
    command(
        "file.save",
        "Guardar",
        "Guarda el documento en su archivo.",
        "doc-save",
        "Ctrl+S Ctrl+G",
        Sheet,
        |a| a.save(false),
    ),
    command(
        "file.save_as",
        "Guardar como…",
        "Guarda una copia con otro nombre.",
        "",
        "Ctrl+Shift+S",
        Sheet,
        |a| a.save(true),
    ),
    command(
        "file.print",
        "Imprimir…",
        "Imprime la hoja, lo dibujado o la selección.",
        "printer",
        "Ctrl+Alt+P",
        Content,
        App::ask_print,
    ),
    command(
        "file.recover",
        "Recuperar documentos…",
        "Copias automáticas de sesiones interrumpidas.",
        "history",
        "",
        Nothing,
        |a| {
            a.dialog = Some(Dialog::Recovery(a.folders.recoverable()));
        },
    ),
    command(
        "export.png",
        "Imagen PNG…",
        "Exporta a la resolución de las preferencias.",
        "",
        "",
        Content,
        |a| a.ask_export("png"),
    ),
    command("export.svg", "Dibujo SVG…", "Exporta trazos vectoriales editables.", "", "", Content, |a| {
        a.ask_export("svg")
    }),
    command("export.pdf", "Documento PDF…", "Exporta la hoja en vectores.", "", "", Content, |a| {
        a.ask_export("pdf")
    }),
    command("export.emf", "Metaarchivo EMF…", "Vectores para Office.", "", "", Content, |a| {
        a.ask_export("emf")
    }),
    command(
        "export.mol",
        "Molfile…",
        "Estructura con coordenadas y estereoquímica.",
        "",
        "",
        Structure,
        |a| a.ask_export("mol"),
    ),
    command("export.sdf", "SDF…", "Un registro por molécula.", "", "", Structure, |a| a.ask_export("sdf")),
    command("export.cml", "CML…", "Chemical Markup Language.", "", "", Structure, |a| a.ask_export("cml")),
    command("export.smi", "SMILES…", "Una línea de texto con la estructura.", "", "", Structure, |a| {
        a.ask_export("smi")
    }),
    command("export.inchi", "InChI…", "Identificador normalizado de la IUPAC.", "", "", Structure, |a| {
        a.ask_export("inchi")
    }),
    command("tab.close", "Cerrar pestaña", "Cierra el documento actual.", "x", "Ctrl+W", Sheet, |a| {
        a.ask_close(a.active)
    }),
    command("tab.next", "Pestaña siguiente", "", "", "Ctrl+Tab Ctrl+PageDown", Nothing, |a| a.step_tab(1)),
    command("tab.previous", "Pestaña anterior", "", "", "Ctrl+Shift+Tab Ctrl+PageUp", Nothing, |a| {
        a.step_tab(-1)
    }),
    command("app.quit", "Salir", "", "", "Ctrl+Q", Nothing, App::ask_quit),
    // Editar
    command("edit.undo", "Deshacer", "Deshace el último cambio.", "undo", "Ctrl+Z", Need::Undo, |a| {
        a.editor(|e| _ = e.undo());
    }),
    command(
        "edit.redo",
        "Rehacer",
        "Repite el cambio deshecho.",
        "redo",
        "Ctrl+Shift+Z Ctrl+Y",
        Need::Redo,
        |a| {
            a.editor(|e| _ = e.redo());
        },
    ),
    command("edit.cut", "Cortar", "", "cut", "Ctrl+X", Need::Selection, |a| a.copy(true)),
    command(
        "edit.copy",
        "Copiar",
        "Copia la selección, o la hoja entera si no hay nada seleccionado.",
        "copy",
        "Ctrl+C",
        Content,
        |a| a.copy(false),
    ),
    command("copy.smi", "Copiar como SMILES", "", "", "", Structure, |a| a.copy_as("smi")),
    command("copy.inchi", "Copiar como InChI", "", "", "", Structure, |a| a.copy_as("inchi")),
    command("copy.inchikey", "Copiar como InChIKey", "", "", "", Structure, |a| a.copy_as("inchikey")),
    command("copy.mol", "Copiar como Molfile", "", "", "", Structure, |a| a.copy_as("mol")),
    command("copy.cml", "Copiar como CML", "", "", "", Structure, |a| a.copy_as("cml")),
    command("copy.png", "Copiar como PNG", "Una imagen y nada más, a 300 ppp.", "", "", Content, |a| {
        a.copy_image("image/png", "png", "PNG")
    }),
    command("copy.svg", "Copiar como SVG", "Una imagen y nada más, en vectorial.", "", "", Content, |a| {
        a.copy_image("image/svg+xml", "svg", "SVG")
    }),
    command("copy.emf", "Copiar como EMF", "Una imagen y nada más, para Office.", "", "", Content, |a| {
        a.copy_image("image/x-emf", "emf", "EMF")
    }),
    command(
        "structure.import",
        "Insertar desde texto…",
        "Lee SMILES, InChI, MOL o CML y dibuja la estructura.",
        "",
        "Ctrl+I",
        Sheet,
        |a| a.dialog = Some(Dialog::Import { text: String::new(), error: None }),
    ),
    command(
        "edit.paste",
        "Pegar",
        "Pega estructuras, texto o imágenes.",
        "paste",
        "Ctrl+V",
        Sheet,
        App::paste,
    ),
    command(
        "edit.duplicate",
        "Duplicar",
        "Copia la selección al lado, sin usar el portapapeles.",
        "duplicate",
        "Ctrl+D",
        Need::Selection,
        |a| {
            a.editor(|e| _ = e.duplicate());
        },
    ),
    command("edit.delete", "Eliminar", "", "trash", "Delete", Need::Selection, |a| {
        a.editor(|e| _ = e.delete_selection());
    }),
    command("edit.select_all", "Seleccionar todo", "", "", "Ctrl+A Ctrl+E", Content, |a| {
        a.editor(|e| e.select_all())
    }),
    command(
        "edit.select_molecule",
        "Extender a la molécula",
        "Selecciona las moléculas completas.",
        "",
        "",
        Atoms,
        |a| {
            a.editor(|e| e.select_molecules());
        },
    ),
    command("app.preferences", "Preferencias…", "", "settings", "Ctrl+,", Nothing, |a| {
        a.dialog = Some(Dialog::Preferences)
    }),
    command(
        "app.search",
        "Buscar una orden…",
        "Encuentra y ejecuta cualquier orden.",
        "search",
        "Ctrl+P Ctrl+Shift+P",
        Nothing,
        App::open_search,
    ),
    // Organizar
    command("arrange.left_90", "Girar 90° a la izquierda", "", "rotate-left", "", Need::Selection, |a| {
        a.turn(-90.0)
    }),
    command("arrange.right_90", "Girar 90° a la derecha", "", "rotate-right", "", Need::Selection, |a| {
        a.turn(90.0)
    }),
    command(
        "arrange.flip_h",
        "Voltear horizontalmente",
        "Conserva la configuración de los centros.",
        "flip-horizontal",
        "",
        Need::Selection,
        |a| {
            a.attempt(|d, s| transform::flip(d, s, Axis::Horizontal));
        },
    ),
    command(
        "arrange.flip_v",
        "Voltear verticalmente",
        "Conserva la configuración de los centros.",
        "flip-vertical",
        "",
        Need::Selection,
        |a| {
            a.attempt(|d, s| transform::flip(d, s, Axis::Vertical));
        },
    ),
    command("arrange.align_left", "Alinear a la izquierda", "", "align-objects-left", "", Several, |a| {
        a.align(Align::Left)
    }),
    command(
        "arrange.align_center",
        "Centrar en vertical",
        "Alinea los centros en una columna.",
        "align-objects-center",
        "",
        Several,
        |a| a.align(Align::CenterX),
    ),
    command("arrange.align_right", "Alinear a la derecha", "", "align-objects-right", "", Several, |a| {
        a.align(Align::Right)
    }),
    command("arrange.align_top", "Alinear arriba", "", "align-objects-top", "", Several, |a| {
        a.align(Align::Top)
    }),
    command(
        "arrange.align_middle",
        "Centrar en horizontal",
        "Alinea los centros en una fila, como una reacción.",
        "align-objects-middle",
        "",
        Several,
        |a| a.align(Align::CenterY),
    ),
    command("arrange.align_bottom", "Alinear abajo", "", "align-objects-bottom", "", Several, |a| {
        a.align(Align::Bottom)
    }),
    command(
        "arrange.distribute_h",
        "Repartir en horizontal",
        "Iguala los huecos.",
        "distribute-h",
        "",
        Several,
        |a| {
            a.attempt(|d, s| transform::keeping(d, "Distribuir", |d| transform::distribute(d, s, Axis::Horizontal)));
        },
    ),
    command(
        "arrange.distribute_v",
        "Repartir en vertical",
        "Iguala los huecos.",
        "distribute-v",
        "",
        Several,
        |a| {
            a.attempt(|d, s| transform::keeping(d, "Distribuir", |d| transform::distribute(d, s, Axis::Vertical)));
        },
    ),
    command(
        "arrange.scale",
        "Cambiar tamaño…",
        "Escala la selección un porcentaje exacto.",
        "",
        "Ctrl+Alt+S",
        Need::Selection,
        |a| {
            a.dialog = Some(Dialog::Scale { percent: 100.0, styles: false });
        },
    ),
    command("arrange.thicker", "Trazo más grueso", "", "", "Ctrl+Shift+Up", Need::Selection, |a| {
        a.change(|d, s| transform::thickness(d, s, Some(0.25)));
    }),
    command("arrange.thinner", "Trazo más fino", "", "", "Ctrl+Shift+Down", Need::Selection, |a| {
        a.change(|d, s| transform::thickness(d, s, Some(-0.25)));
    }),
    command("arrange.thickness_reset", "Grosor normal", "", "", "Ctrl+Shift+0", Need::Selection, |a| {
        a.change(|d, s| transform::thickness(d, s, None));
    }),
    command(
        "branch.left",
        "Girar rama a la izquierda",
        "Gira la parte menor a un lado del enlace seleccionado.",
        "",
        "Ctrl+Alt+Left",
        Need::Bond,
        |a| a.branch(-1),
    ),
    command(
        "branch.right",
        "Girar rama a la derecha",
        "Gira la parte menor a un lado del enlace seleccionado.",
        "",
        "Ctrl+Alt+Right",
        Need::Bond,
        |a| a.branch(1),
    ),
    command(
        "branch.invert",
        "Reflejar rama",
        "Refleja la rama sobre su enlace.",
        "",
        "Ctrl+Alt+I",
        Need::Bond,
        App::invert_branch,
    ),
    command(
        "branch.arrange",
        "Colocar rama automáticamente",
        "Busca la orientación con menos choques.",
        "branch",
        "Ctrl+Alt+A",
        Need::Bond,
        App::arrange_branch,
    ),
    // Ver
    command("view.zoom_in", "Ampliar", "", "zoom-in", "Ctrl+Plus Ctrl+Equals", Sheet, |a| {
        a.editor(|e| e.zoom(1.2))
    }),
    command("view.zoom_out", "Reducir", "", "zoom-out", "Ctrl+Minus", Sheet, |a| {
        a.editor(|e| e.zoom(1.0 / 1.2))
    }),
    command("view.zoom_reset", "Tamaño real", "", "", "Ctrl+0", Sheet, |a| {
        a.editor(|e| e.zoom(1.0 / e.view.scale));
    }),
    command("view.fit", "Ajustar la hoja", "", "fit", "Ctrl+1", Sheet, |a| a.editor(|e| e.fit(4.0))),
    command(
        "view.fit_content",
        "Ajustar al contenido",
        "Amplía lo seleccionado o todo lo dibujado.",
        "",
        "Ctrl+2",
        Content,
        App::fit_content,
    ),
    toggle(
        "view.carbons",
        "Mostrar carbonos",
        "Escribe C en todos los vértices.",
        "",
        |a| a.toggle_setting(|s| &mut s.show_carbons),
        |a| a.setting(|s| s.show_carbons),
    ),
    toggle(
        "view.hydrogens",
        "Mostrar hidrógenos",
        "Muestra los hidrógenos implícitos de los heteroátomos.",
        "",
        |a| a.toggle_setting(|s| &mut s.show_hydrogens),
        |a| a.setting(|s| s.show_hydrogens),
    ),
    toggle(
        "view.circles",
        "Círculos aromáticos",
        "Dibuja un círculo en los anillos aromáticos.",
        "",
        |a| a.toggle_setting(|s| &mut s.use_aromatic_circles),
        |a| a.setting(|s| s.use_aromatic_circles),
    ),
    toggle(
        "number.off",
        "Sin números",
        "",
        "",
        |a| a.set_numbering(Numbering::Off),
        |a| a.setting(|s| s.numbering == Numbering::Off),
    ),
    toggle(
        "number.atoms",
        "Numerar átomos",
        "Un número junto a cada átomo; se copian y exportan con el dibujo. Por          posición, de izquierda a derecha y de abajo arriba, salvo que se haya          puesto una numeración química o propia.",
        "",
        |a| a.set_numbering(Numbering::Atoms),
        |a| a.setting(|s| s.numbering == Numbering::Atoms),
    ),
    toggle(
        "guide.parent",
        "Ver la numeración del nombre",
        "Los localizadores del progenitor encima del dibujo, sin escribirlos en él.",
        "",
        |a| a.toggle_guide(Mode::Parent),
        |a| a.guide.on && a.guide.mode == Mode::Parent,
    ),
    toggle(
        "guide.levels",
        "Ver la numeración por niveles",
        "Cada trozo del nombre con su propia numeración y su color: el progenitor, lo que cuelga de él y lo que cuelga de eso. No cambia el documento.",
        "",
        |a| a.toggle_guide(Mode::Levels),
        |a| a.guide.on && a.guide.mode == Mode::Levels,
    ),
    toggle(
        "guide.custom",
        "Numerar a mano",
        "Pulsa los átomos en el orden que quieras. Intro lo fija en el dibujo, Retroceso quita el último y Escape lo deja.",
        "",
        |a| a.toggle_guide(Mode::Custom),
        |a| a.guide.is_picking(),
    ),
    command(
        "guide.fix",
        "Fijar la numeración a la vista",
        "Escribe en el documento los números que se están viendo: desde entonces se guardan y se exportan.",
        "",
        "",
        Content,
        |a| a.fix_guide(),
    ),
    command(
        "number.chemical",
        "Numerar por el nombre (IUPAC)",
        "Pone en cada átomo el número que tiene en el nombre sistemático: el \
         nitrógeno de la piridina es el uno. Los números quedan escritos en el \
         documento, así que se guardan y se deshacen. Las estructuras cuyo \
         nombre el motor no sabe dar se quedan sin número.",
        "",
        "",
        Content,
        |a| a.number_chemically(),
    ),
    command(
        "number.written_off",
        "Quitar los números escritos",
        "Vuelve a la numeración por posición.",
        "",
        "",
        Content,
        |a| a.clear_written_numbers(),
    ),
    toggle(
        "number.structures",
        "Numerar estructuras",
        "Un número en negrita debajo de cada estructura.",
        "",
        |a| a.set_numbering(Numbering::Structures),
        |a| a.setting(|s| s.numbering == Numbering::Structures),
    ),
    toggle(
        "number.both",
        "Numerar átomos y estructuras",
        "",
        "",
        |a| a.set_numbering(Numbering::Both),
        |a| a.setting(|s| s.numbering == Numbering::Both),
    ),
    toggle(
        "view.colors",
        "Colores por elemento",
        "",
        "",
        |a| a.toggle_setting(|s| &mut s.use_element_colors),
        |a| a.setting(|s| s.use_element_colors),
    ),
    toggle(
        "view.grid",
        "Cuadrícula",
        "",
        "Ctrl+'",
        |a| a.toggle_setting(|s| &mut s.show_grid),
        |a| a.setting(|s| s.show_grid),
    ),
    toggle(
        "view.rulers",
        "Reglas",
        "",
        "",
        |a| a.toggle_setting(|s| &mut s.show_rulers),
        |a| a.setting(|s| s.show_rulers),
    ),
    toggle(
        "view.issues",
        "Marcar errores de valencia",
        "Rodea los átomos con una valencia imposible.",
        "",
        |a| {
            a.prefs.show_issues = !a.prefs.show_issues;
        },
        |a| a.prefs.show_issues,
    ),
    toggle(
        "view.inspector",
        "Panel lateral",
        "",
        "F4",
        |a| a.prefs.inspector = !a.prefs.inspector,
        |a| a.prefs.inspector,
    ),
    command("view.fullscreen", "Pantalla completa", "", "", "F11", Nothing, App::toggle_fullscreen),
    command(
        "panel.properties",
        "Propiedades",
        "Panel con lo que hay seleccionado.",
        "sliders",
        "",
        Sheet,
        |a| a.show_panel(Panel::Properties),
    ),
    command(
        "panel.templates",
        "Plantillas",
        "Anillos, aminoácidos, azúcares y las tuyas.",
        "template",
        "F7",
        Sheet,
        |a| a.show_panel(Panel::Templates),
    ),
    command(
        "panel.analysis",
        "Análisis",
        "Fórmula, masas, análisis elemental, SMILES e InChI.",
        "flask",
        "F6",
        Sheet,
        |a| a.show_panel(Panel::Analysis),
    ),
    command(
        "analysis.elemental",
        "Análisis elemental…",
        "Porcentajes calculados, los encontrados en el laboratorio y los hidratos o solvatos que los explicarían.",
        "flask",
        "",
        Sheet,
        App::open_elemental,
    ),
    command(
        "panel.spectra",
        "Espectros",
        "Desplazamientos típicos de ¹H y ¹³C y los picos de masas, estimados.",
        "spectrum",
        "",
        Sheet,
        |a| a.show_panel(Panel::Spectra),
    ),
    command(
        "panel.model",
        "Modelo 3D",
        "Forma de la molécula en el espacio, medidas y energía.",
        "cube",
        "F9",
        Sheet,
        |a| a.show_panel(Panel::Model),
    ),
    command(
        "panel.issues",
        "Avisos",
        "Errores de valencia y estereoquímica por decidir.",
        "check",
        "",
        Sheet,
        |a| a.show_panel(Panel::Issues),
    ),
    command("panel.sheet", "Hoja", "Panel con los ajustes del documento.", "doc", "", Sheet, |a| {
        a.show_panel(Panel::Sheet)
    }),
    // Estructura
    command(
        "structure.clean",
        "Limpiar dibujo",
        "Redibuja con anillos y ángulos regulares, sin tocar la estereoquímica.",
        "clean",
        "Ctrl+K",
        Structure,
        |a| a.clean(Aim::Clean),
    ),
    command(
        "structure.tidy",
        "Retocar dibujo",
        "Iguala longitudes y ángulos conservando la disposición.",
        "",
        "Ctrl+Shift+K",
        Structure,
        |a| a.clean(Aim::Tidy),
    ),
    command(
        "structure.another",
        "Proponer otro dibujo",
        "Cada vez muestra otra forma de dibujar la misma molécula.",
        "",
        "Ctrl+Alt+K",
        Structure,
        |a| a.clean(Aim::Another),
    ),
    command(
        "structure.fischer",
        "Leer como proyección de Fischer",
        "Los enlaces verticales se alejan y los horizontales se acercan. Otra vez, deja de leerse así.",
        "",
        "",
        Structure,
        |a| {
            a.editor(|e| {
                let atoms = e.selection.covered_atoms(e.document.graph());
                match e.edit(|d, _| projections::read_as_fischer(d, &atoms)) {
                    Ok(told) => e.status(told),
                    Err(why) => e.status(why),
                }
            });
        },
    ),
    command(
        "structure.validate",
        "Revisar la estructura",
        "Busca valencias imposibles y estereoquímica dudosa.",
        "check",
        "Ctrl+Shift+V",
        Structure,
        |a| a.show_panel(Panel::Issues),
    ),
    command("structure.next_issue", "Aviso siguiente", "", "", "F8", Structure, |a| a.step_issue(1)),
    command("structure.previous_issue", "Aviso anterior", "", "", "Shift+F8", Structure, |a| {
        a.step_issue(-1)
    }),
    command(
        "structure.name",
        "Nombre a estructura…",
        "Dibuja un compuesto a partir de su nombre.",
        "name",
        "",
        Sheet,
        App::ask_name,
    ),
    command(
        "structure.assistant",
        "Asistente molecular…",
        "Pide una estructura a un modelo de lenguaje que tú configures.",
        "spark",
        "",
        Sheet,
        App::ask_assistant,
    ),
    command(
        "structure.transform",
        "Transformar la selección…",
        "Pide a tu modelo que cambie lo seleccionado y lo sustituya.",
        "spark",
        "",
        Need::Selection,
        App::ask_transform,
    ),
    command(
        "insert.diagram",
        "Insertar diagrama…",
        "Configuración electrónica, orbitales moleculares, campo ligando, placas CCF y geles.",
        "energy-levels",
        "",
        Sheet,
        |a| a.dialog = Some(Dialog::Diagram(Default::default())),
    ),
    command(
        "template.save",
        "Guardar como plantilla…",
        "Guarda la selección para volver a usarla.",
        "template",
        "",
        Need::Selection,
        App::ask_save_template,
    ),
    command(
        "template.import",
        "Importar plantillas…",
        "Añade una biblioteca, también de la versión anterior.",
        "import",
        "",
        Nothing,
        |a| a.ask_templates(false),
    ),
    command(
        "template.export",
        "Exportar plantillas…",
        "Guarda tus plantillas en un archivo.",
        "export",
        "",
        Nothing,
        |a| a.ask_templates(true),
    ),
    // Ayuda
    command("help.guide", "Guía rápida", "Lo imprescindible en una página.", "info", "F1", Nothing, |a| {
        a.dialog = Some(Dialog::Guide)
    }),
    command("help.about", "Acerca de ChemUSON", "", "", "", Nothing, |a| a.dialog = Some(Dialog::About)),
    command(
        "help.updates",
        "Buscar actualizaciones",
        "Pregunta a GitHub si hay una versión más nueva. No envía nada de este equipo.",
        "",
        "",
        Nothing,
        |a| {
            a.dialog = Some(Dialog::About);
            a.look_for_updates(crate::updates::RELEASES.to_owned());
        },
    ),
];

pub fn find(id: &str) -> &'static Command {
    COMMANDS.iter().find(|c| c.id == id).unwrap_or_else(|| panic!("orden desconocida: {id}"))
}

pub enum Entry {
    Run(&'static str),
    Line,
    Sub(&'static str, &'static [Entry]),
    Recent,
}

use Entry::{Line, Recent, Run, Sub};

pub static MENUS: &[(&str, &[Entry])] = &[
    (
        "Archivo",
        &[
            Run("file.new"),
            Run("file.open"),
            Recent,
            Run("file.recover"),
            Line,
            Run("file.save"),
            Run("file.save_as"),
            Line,
            Run("file.print"),
            Sub(
                "Exportar",
                &[
                    Run("export.png"),
                    Run("export.svg"),
                    Run("export.pdf"),
                    Run("export.emf"),
                    Line,
                    Run("export.mol"),
                    Run("export.sdf"),
                    Run("export.cml"),
                    Run("export.smi"),
                    Run("export.inchi"),
                ],
            ),
            Line,
            Run("tab.close"),
            Run("app.quit"),
        ],
    ),
    (
        "Editar",
        &[
            Run("edit.undo"),
            Run("edit.redo"),
            Line,
            Run("edit.cut"),
            Run("edit.copy"),
            Sub(
                "Copiar como",
                &[
                    Run("copy.png"),
                    Run("copy.svg"),
                    Run("copy.emf"),
                    Line,
                    Run("copy.smi"),
                    Run("copy.inchi"),
                    Run("copy.inchikey"),
                    Run("copy.mol"),
                    Run("copy.cml"),
                ],
            ),
            Run("edit.paste"),
            Run("edit.duplicate"),
            Run("edit.delete"),
            Line,
            Run("edit.select_all"),
            Run("edit.select_molecule"),
            Line,
            Run("app.preferences"),
        ],
    ),
    (
        "Ver",
        &[
            Run("view.zoom_in"),
            Run("view.zoom_out"),
            Run("view.zoom_reset"),
            Run("view.fit"),
            Run("view.fit_content"),
            Line,
            Run("view.carbons"),
            Run("view.hydrogens"),
            Run("view.circles"),
            Run("view.colors"),
            Sub(
                "Numeración",
                &[
                    Run("number.off"),
                    Run("number.atoms"),
                    Run("number.structures"),
                    Run("number.both"),
                    Line,
                    Run("guide.parent"),
                    Run("guide.levels"),
                    Run("guide.custom"),
                    Run("guide.fix"),
                    Line,
                    Run("number.chemical"),
                    Run("number.written_off"),
                ],
            ),
            Run("view.issues"),
            Line,
            Run("view.grid"),
            Run("view.rulers"),
            Line,
            Run("view.inspector"),
            Sub(
                "Paneles",
                &[
                    Run("panel.properties"),
                    Run("panel.templates"),
                    Run("panel.analysis"),
                    Run("panel.model"),
                    Run("panel.issues"),
                    Run("panel.sheet"),
                ],
            ),
            Run("view.fullscreen"),
        ],
    ),
    (
        "Organizar",
        &[
            Run("arrange.left_90"),
            Run("arrange.right_90"),
            Run("arrange.flip_h"),
            Run("arrange.flip_v"),
            Line,
            Sub(
                "Alinear",
                &[
                    Run("arrange.align_left"),
                    Run("arrange.align_center"),
                    Run("arrange.align_right"),
                    Line,
                    Run("arrange.align_top"),
                    Run("arrange.align_middle"),
                    Run("arrange.align_bottom"),
                ],
            ),
            Sub("Repartir", &[Run("arrange.distribute_h"), Run("arrange.distribute_v")]),
            Line,
            Sub(
                "Rama del enlace",
                &[Run("branch.left"), Run("branch.right"), Run("branch.invert"), Run("branch.arrange")],
            ),
            Run("arrange.scale"),
            Sub(
                "Grosor del trazo",
                &[Run("arrange.thicker"), Run("arrange.thinner"), Run("arrange.thickness_reset")],
            ),
        ],
    ),
    (
        "Estructura",
        &[
            Run("structure.clean"),
            Run("structure.tidy"),
            Run("structure.another"),
            Run("structure.fischer"),
            Line,
            Run("structure.import"),
            Run("structure.name"),
            Run("structure.assistant"),
            Run("structure.transform"),
            Run("insert.diagram"),
            Run("panel.analysis"),
            Run("analysis.elemental"),
            Line,
            Sub(
                "Plantillas",
                &[
                    Run("panel.templates"),
                    Line,
                    Run("template.save"),
                    Run("template.import"),
                    Run("template.export"),
                ],
            ),
            Line,
            Run("structure.validate"),
            Run("structure.next_issue"),
            Run("structure.previous_issue"),
        ],
    ),
    ("Ayuda", &[Run("help.guide"), Run("app.search"), Line, Run("help.updates"), Run("help.about")]),
];

impl App {
    pub fn can(&self, need: Need) -> bool {
        if need == Need::Nothing {
            return true;
        }
        let Some(tab) = self.tab() else { return false };
        let (editor, selection) = (&tab.editor, &tab.editor.selection);
        let text = editor.text_edit();
        match need {
            Need::Nothing | Need::Sheet => true,
            Need::Content => !editor.document.is_empty(),
            Need::Structure => !editor.document.graph().is_empty(),
            Need::Selection => !selection.is_empty() || text.is_some_and(|t| !t.selection().is_empty()),
            Need::Atoms => !selection.atoms.is_empty() || !selection.bonds.is_empty(),
            Need::Several => transform::blocks(&editor.document, selection).len() > 1,
            Need::Bond => selection.bonds.len() == 1,
            Need::Undo => text.is_some() || editor.document.can_undo(),
            Need::Redo => text.is_some() || editor.document.can_redo(),
        }
    }

    pub fn run(&mut self, command: &Command) {
        if self.can(command.need) {
            (command.run)(self);
        }
    }

    /// Atajos de una orden, con los cambios del usuario.
    pub fn keys_of(&self, command: &Command) -> String {
        self.prefs.shortcuts.get(command.id).cloned().unwrap_or_else(|| command.keys.to_owned())
    }

    pub fn first_keys(&self, command: &Command) -> String {
        self.keys_of(command).split(' ').next().map(display_keys).unwrap_or_default()
    }

    /// Orden que corresponde a una pulsación.
    pub fn command_for(&self, key: Key, modifiers: Modifiers) -> Option<&'static Command> {
        COMMANDS.iter().find(|c| {
            self.keys_of(c).split(' ').filter_map(parse_keys).any(|s| {
                s.logical_key == key
                    && s.modifiers.command == modifiers.command
                    && s.modifiers.alt == modifiers.alt
                    // «+» necesita Mayúsculas en muchos teclados.
                    && (s.modifiers.shift == modifiers.shift || matches!(key, Key::Plus | Key::Equals))
            })
        })
    }
}

pub fn parse_keys(text: &str) -> Option<KeyboardShortcut> {
    let mut modifiers = Modifiers::NONE;
    let mut key = None;
    for part in text.split('+') {
        match part {
            "Ctrl" => modifiers |= Modifiers::COMMAND,
            "Shift" => modifiers |= Modifiers::SHIFT,
            "Alt" => modifiers |= Modifiers::ALT,
            "," => key = Some(Key::Comma),
            "'" => key = Some(Key::Quote),
            name => key = Key::from_name(name),
        }
    }
    Some(KeyboardShortcut::new(modifiers, key?))
}

/// Atajo como se lee en un teclado español.
pub fn display_keys(text: &str) -> String {
    let parts: Vec<&str> = text
        .split('+')
        .map(|part| match part {
            "Shift" => "Mayús",
            "Delete" => "Supr",
            "Plus" | "Equals" => "+",
            "Minus" => "−",
            "Left" => "←",
            "Right" => "→",
            "Up" => "↑",
            "Down" => "↓",
            "Tab" => "Tab",
            "PageUp" => "RePág",
            "PageDown" => "AvPág",
            other => other,
        })
        .collect();
    parts.join("+")
}

/// Herramienta de cada letra.
pub fn tool_for(letter: char, last: &crate::toolbox::LastTools) -> Option<Tool> {
    Some(match letter.to_ascii_lowercase() {
        'v' => Tool::Select,
        'a' => Tool::Lasso,
        'l' => Tool::Chain,
        'b' => Tool::Bond,
        'r' => Tool::Ring,
        'c' => Tool::Atom,
        't' => Tool::Text,
        'n' => Tool::Arrow(last.arrow.clone()),
        'g' => Tool::Bracket(last.bracket.clone()),
        'e' => Tool::Energy(last.energy.clone()),
        'o' => Tool::Orbital(last.orbital.clone()),
        'x' => Tool::Erase,
        _ => return None,
    })
}

impl App {
    fn turn(&mut self, degrees: f64) {
        self.editor(|e| {
            if let Some(bounds) = e.selection_bounds() {
                e.attempt(|d, s| {
                    let mut all = s.clone();
                    all.atoms = s.covered_atoms(d.graph());
                    transform::keeping(d, "Girar", |d| {
                        d.rotate(&all, bounds.center(), degrees);
                        true
                    })
                });
            }
        });
    }

    fn align(&mut self, how: Align) {
        self.attempt(|d, s| transform::keeping(d, "Alinear", |d| transform::align(d, s, how)));
    }

    fn selected_branch(&self) -> Option<transform::Branch> {
        let editor = &self.tab()?.editor;
        transform::branch(&editor.document, *editor.selection.bonds.first()?, None)
    }

    fn branch(&mut self, side: i32) {
        match self.selected_branch() {
            Some(branch) => {
                let options = self.options.clone();
                let step = f64::from(side) * options.angle_step;
                self.attempt(|d, _| transform::step_branch(d, &branch, step, &options));
            }
            None => self.say("Ese enlace forma parte de un anillo y no separa dos ramas."),
        }
    }

    fn invert_branch(&mut self) {
        if let Some(branch) = self.selected_branch() {
            self.attempt(|d, _| transform::invert_branch(d, &branch));
        }
    }

    fn arrange_branch(&mut self) {
        if let Some(branch) = self.selected_branch() {
            let options = self.options.clone();
            self.attempt(|d, _| transform::arrange_branch(d, &branch, &options));
        }
    }

    fn fit_content(&mut self) {
        self.editor(|e| {
            let area = e.selection_bounds().or_else(|| e.scene().bounds());
            if let Some(area) = area {
                e.show(area, 48.0, 4.0);
            }
        });
    }

    fn step_issue(&mut self, step: i32) {
        self.editor(|e| {
            let issues = e.issues();
            if issues.is_empty() {
                e.status("No hay avisos de valencia.");
                return;
            }
            let selected: &Selection = &e.selection;
            let here = issues.iter().position(|i| selected.atoms.contains(&i.atom));
            let count = issues.len() as i32;
            let next =
                here.map_or(if step > 0 { 0 } else { count - 1 }, |i| (i as i32 + step).rem_euclid(count));
            let issue = issues[next as usize].clone();
            e.reveal(issue.atom);
            e.status(issue.message());
        });
    }
}
