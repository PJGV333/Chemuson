//! Órdenes de Clean 2D: limpiar, retocar y proponer otro dibujo.

use std::collections::BTreeSet;

use chemuson_chemistry::redraw::{self, Aim, Layout};
use chemuson_chemistry::{stereo, Fault};
use chemuson_document::{AtomId, Document};

use crate::app::App;
use crate::shell::plural;

/// Dibujos entre los que se puede ir pasando.
#[derive(Default)]
pub struct Proposals {
    /// El dibujo tras aplicar el último; si cambia, se recalculan.
    revision: (u64, u64, u64),
    next: usize,
    layouts: Vec<Vec<Layout>>,
}

/// Nombre del trabajo; sirve para que una orden nueva pare la anterior.
const CLEANING: &str = "Limpiando el dibujo";

fn apply(document: &mut Document, layout: &Layout) {
    for (id, (x, y)) in &layout.positions {
        document.move_atom(*id, *x, *y);
    }
    for (id, wedge) in &layout.wedges {
        document.edit_bond(*id, |bond| redraw::set_wedge(bond, *wedge));
    }
}

impl App {
    fn molecules_to_clean(&self) -> Vec<BTreeSet<AtomId>> {
        let Some(tab) = self.tab() else { return Vec::new() };
        let graph = tab.editor.document.graph();
        let chosen = tab.editor.selection.covered_atoms(graph);
        let everyone = graph.atoms().map(|atom| atom.id);
        stereo::molecules_of(graph, everyone)
            .into_iter()
            .filter(|molecule| molecule.len() > 1 && (chosen.is_empty() || !molecule.is_disjoint(&chosen)))
            .collect()
    }

    pub fn clean(&mut self, aim: Aim) {
        self.editor(|editor| editor.finish());
        let molecules = self.molecules_to_clean();
        let Some(tab) = self.tab() else { return };
        // Lo que la limpieza necesita es el dibujo: qué hay, dónde está y qué
        // declaran las cuñas. Que mientras tanto se escriba un descriptor R/S
        // deducido de ese mismo dibujo no invalida nada.
        let (id, revision) = (tab.id, tab.editor.document.revisions().drawing());
        if aim == Aim::Another && tab.proposals.revision == revision && !tab.proposals.layouts.is_empty() {
            return self.apply_proposal(id);
        }
        let graph = tab.editor.document.graph().clone();
        let length = tab.editor.document.settings().bond_length;
        let projections = molecules.iter().filter(|m| redraw::is_projection(&graph, m)).count();
        let molecules: Vec<_> = molecules.into_iter().filter(|m| !redraw::is_projection(&graph, m)).collect();
        if molecules.is_empty() {
            return self.say(match projections {
                0 => "No hay ninguna estructura que limpiar.",
                _ => "Las proyecciones —Haworth, silla, Fischer— se dejan como están.",
            });
        }
        // Dos órdenes seguidas no se calculan dos veces: la anterior salió de
        // un dibujo que ésta va a cambiar, y en un equipo modesto ese cálculo
        // de más se nota.
        for job in &self.jobs.running {
            if job.name == CLEANING {
                job.cancel.cancel();
            }
        }
        self.work(
            CLEANING,
            move |service, cancel| {
                molecules
                    .iter()
                    .map(|molecule| redraw::layouts(service, &graph, molecule, length, aim, cancel))
                    .collect::<Result<Vec<Vec<Layout>>, Fault>>()
            },
            move |app, result| {
                let Some(tab) = app.tabs.iter_mut().find(|tab| tab.id == id) else { return };
                if tab.editor.document.revisions().drawing() != revision || tab.editor.is_busy() {
                    return app.say("El dibujo cambió mientras se limpiaba; se deja como está.");
                }
                match result {
                    // Si hay otra limpieza en marcha, ésta la paró la orden
                    // siguiente y no el usuario: no hay nada que contarle.
                    Err(Fault::Cancelled) if app.jobs.running.iter().any(|job| job.name == CLEANING) => {}
                    Err(Fault::Cancelled) => app.say("Limpieza cancelada"),
                    Err(fault) => app.fail(format!("No se pudo limpiar: {fault}")),
                    Ok(layouts) if aim == Aim::Another => {
                        // Las que se parecen a lo que ya se ve no son otra propuesta.
                        let keep = |list: Vec<Layout>| -> Vec<Layout> {
                            list.into_iter().filter(|layout| layout.change > 0.25).collect()
                        };
                        tab.proposals =
                            Proposals { revision, next: 0, layouts: layouts.into_iter().map(keep).collect() };
                        app.apply_proposal(id);
                    }
                    Ok(layouts) => {
                        let found = layouts.iter().filter(|list| !list.is_empty()).count();
                        let best: Vec<&Layout> = layouts
                            .iter()
                            .filter_map(|list| list.first())
                            .filter(|l| l.change > 0.01)
                            .collect();
                        if best.is_empty() {
                            return app.say(match found {
                                0 => "Ningún dibujo nuevo conservaba la estereoquímica; se deja como está.",
                                _ => "El dibujo ya estaba limpio.",
                            });
                        }
                        tab.editor.edit(|document, _| {
                            document.begin(if aim == Aim::Tidy { "Retocar" } else { "Limpiar" });
                            best.iter().for_each(|layout| apply(document, layout));
                            document.commit();
                        });
                        let n = best.len();
                        app.say(format!("{n} {} al día", plural(n, "estructura")));
                    }
                }
            },
        );
    }

    fn apply_proposal(&mut self, id: u64) {
        let Some(tab) = self.tabs.iter_mut().find(|tab| tab.id == id) else { return };
        let proposals = &mut tab.proposals;
        let most = proposals.layouts.iter().map(Vec::len).max().unwrap_or(0);
        if most == 0 {
            return self.say("No hay otra forma clara de dibujarla.");
        }
        let turn = proposals.next;
        proposals.next += 1;
        let chosen: Vec<Layout> = proposals
            .layouts
            .iter()
            .filter(|list| !list.is_empty())
            .map(|list| list[turn % list.len()].clone())
            .collect();
        tab.editor.edit(|document, _| {
            document.begin("Otra propuesta");
            chosen.iter().for_each(|layout| apply(document, layout));
            document.commit_merging("otra propuesta");
        });
        tab.proposals.revision = tab.editor.document.revisions().drawing();
        self.say(format!("Propuesta {} de {most}", turn % most + 1));
    }
}
