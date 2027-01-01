# CPE-III: corrección científica y consolidación del grafo

Rama `fix/cpe-iii-scientific-correctness`, desde `47599b92`. OpenSpec:
`openspec/changes/consolidate-cpe-scientific-correctness`. **Terminada**; lo que queda
abierto está al final y en [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md).

## Las 22 entradas

| ID | Qué pasaba | Qué se hizo | Prueba |
| --- | --- | --- | --- |
| GF-01 | Un hidrógeno dibujado cambiaba el grupo: el acético salía éster | Cuenta como H, dibujado o no | `a_drawn_hydrogen_is_the_same_hydrogen` |
| GF-02 | El carbamato de metilo era éster o amida según el orden | El carbonilo se clasifica por todo lo que lleva; 15 grupos nuevos | `a_carbonyl_with_two_heteroatoms_is_said_by_what_it_carries` |
| AR-01 | Un benceno marcado sin órdenes no salía aromático | Reparto de Kekulé por emparejamiento, sin tocar el documento; si no lo hay, «desconocido» | `the_marks_get_a_kekule_reading_and_the_stored_order_stays` |
| ST-01 | Un centro que depende de Z y E se perdía | Lo perdía el servicio al limpiar marcas quirales antes de tiempo, no el dibujo | `a_centre_that_hangs_on_two_double_bonds_survives_the_drawing` |
| ST-02 | Se daba R o S con un sustituyente sin posición | Sin geometría completa no hay letra | `a_drawn_substituent_without_a_direction_leaves_the_centre_open` |
| ST-03 | Un doble del benceno recibía Z si se preguntaba a mano | Un doble que no puede girar no tiene lado | `a_small_ring_has_no_side_even_when_asked_directly` |
| CIP-01 | Pasadas 64 esferas, la masa decidía por la constitución | Una comparación pendiente impide pasar de regla; sin tope de esferas | `a_far_constitutional_difference_is_never_beaten_by_a_near_isotope` |
| CIP-02 | Con 7000 átomos el proceso abortaba en depuración | Árbol en arena, sin recursión, veinte mil nodos por centro | `a_deep_molecule_does_not_use_the_stack` |
| PA-01 | Una enumeración cortada se daba por óptima | Programación dinámica exacta en bosques; cortada no da ganador | `the_direct_search_finds_exactly_the_best_listed_chains` |
| PA-02 | Un carbono suelto no era candidato | Lo es | `single_carbons_are_candidates_and_a_cyano_carbon_is_not` |
| PA-03 | El carbono del nitrilo subordinado contaba en la cadena | Queda fuera, salvo que mande el nitrilo | la misma, y `progenitor.rs` |
| PA-04 | Sospecha: listas de distinto tamaño en el comparador | **Refutada**: siempre llegan del mismo tamaño | `the_locant_lists_compared_always_have_the_same_length` |
| NU-01 | Dos sustituyentes en un átomo contaban una vez | Localizadores con multiplicidad | `two_substituents_on_one_atom_are_two_locants` |
| NU-02 | El empate entre dos anillos se rompía por índices | Sólo se rompe por simetría demostrada | `two_equal_rings_tie_by_symmetry_wherever_their_atoms_start` |
| NU-03 | Los localizadores de un anillo salían de su orden de lista | Se numera cada candidato | la misma |
| NU-04 | La forma de Kekulé cambiaba la numeración | La insaturación de un anillo mancude no numera | `a_kekule_form_does_not_number_the_ring` |
| SY-01 | Dos caminos se igualaban átomo a átomo | Un mismo automorfismo tiene que llevar uno al otro | `sharing_orbits_position_by_position_is_not_being_the_same_path` |
| SY-02 | R1 y R2 eran el mismo átomo | Las etiquetas separan; no dan prioridad | `labels_and_kinds_of_bond_tell_atoms_apart_and_a_mark_does_not` |
| SY-03 | Los enlaces del benceno salían en dos clases | Clases químicas y clases del dibujo, aparte | la misma |
| SY-04 | Presupuesto por búsqueda, sin tope total | Uno solo por consulta; lo acíclico no busca | `a_short_budget_leaves_things_undecided_and_never_wrong`, `the_short_cuts_agree_with_the_whole_search` |
| SY-05 | Un índice inexistente daba una respuesta | `Same::Invalid` | `an_index_from_nowhere_is_said_to_be_invalid` |
| EL-01 | Francio y radio sin electrones de valencia | Cuentan como su grupo; el resto no se adivina | `the_last_two_main_group_metals_are_counted_and_the_rest_is_not_guessed` |

## Defectos nuevos, hallados y corregidos

- La forma de Kekulé cambiaba el orden CIP en anillos con heteroátomos: medias de
  P-92.1.4.4.
- Una abreviatura (`OTBS`) contaba como número atómico cero y daba letras sin fundamento.
  En un documento real dejan de darse 25 descriptores de centro y uno de doble enlace.
- La búsqueda de órbitas en molécula suelta o ramificada grande no acababa en 8 s.
- El recuento π por anillo de los fusionados salía corto (4 en vez de 6) aunque el veredicto
  era correcto.

## Decisiones

- Un hidrógeno sin marca es el mismo dibujado o no; uno isotópico es un átomo.
- La familia carbónica queda fuera de cobertura al elegir progenitor.
- En un fragmento sin ciclos el refinamiento es exacto y no se busca. Comprobado contra la
  búsqueda entera en 300 grafos al azar.
- `priorities` y `numbering` siguen **sin** consumidores de producción.
- No se añadió ninguna dependencia ni se tocaron el formato, la versión ni la interfaz.

## Abierto

- Reglas CIP 3, 4 y 5. Es lo que falta para dar letra a los centros dependientes.
- Numeración fija de fusionados (P-25) y subcriterios de P-44.2.2.
- Anillos lentos en un solo sistema fusionado de mil átomos (5 s, igual que antes).
- Órbitas sin demostrar en ese mismo tamaño.
- El equipo de referencia (i3-3220, 4 GB, Windows 10) no se ha medido.
