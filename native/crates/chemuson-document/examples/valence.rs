//! Imprime hidrógenos y problemas de valencia para compararlos con Python.
fn main() {
    for path in std::env::args().skip(1) {
        let document = chemuson_document::load_file(path.as_ref()).unwrap();
        let graph = document.graph();
        let atoms: Vec<_> = graph
            .atoms()
            .map(|a| {
                (
                    a.id,
                    graph.implicit_hydrogens(a.id),
                    graph.assigned_hydrogens(a.id),
                    graph.valence_issue(a).map_or_else(String::new, |issue| format!("{:?}", issue.problem)),
                )
            })
            .collect();
        println!("{}", serde_json::to_string(&atoms).unwrap());
    }
}
