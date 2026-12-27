# Specification delta — stereo-consistency-followup

## ADDED Requirements

### Requirement: Los descriptores estereoquímicos siguen al dibujo tras editar
- **SHALL:** Tras cualquier comando de edición que pase por la pila de undo/redo (cambio de cuña,
  elemento, isótopo, carga u orden de enlace, añadir/borrar átomos o enlaces, mover átomos), los
  `stereo_cip` y `stereo_ez` existentes SHALL recalcularse desde el dibujo (coordenadas + cuñas)
  para todo el componente conectado que contenga anotaciones.
- **SHALL:** Un átomo con `stereo_cip` y cuña visible cuyo dibujo ya no determine un CIP SHALL
  perder el descriptor (el dibujo manda). Un átomo con `stereo_cip` sin cuña visible SHALL
  conservar su descriptor guardado (no pérdida silenciosa).
- **SHALL:** Un dibujo hecho a mano sin CIP guardado y sin revisión de convención SHALL permanecer
  sin descriptores añadidos; después de una decisión explícita `keep` sí puede derivarse el CIP.
  La geometría de un doble enlace trazado a mano SHALL conservarse como intención, sin
  escribir `stereo_ez`.
- **SHALL:** Trasladar o rotar toda la molécula SHALL preservar los descriptores.
- **SHALL:** Undo y redo SHALL restaurar exactamente los descriptores previos.
- **SHALL:** El mecanismo central SHALL NO lanzar el worker RDKit por cada movimiento de ratón.

#### Scenario: Edición y undo conservan la estereoquímica
- **GIVEN** un centro con CIP y un doble enlace con E/Z
- **WHEN** se edita el componente y luego se deshace la edición
- **THEN** los descriptores se recalculan y undo restaura el estado exacto.

### Requirement: La exportación no debe fallar con pre-condiciones de RDKit
- **SHALL:** Con `stereo_cip` borrado y `stereo_ez` conservado en un doble enlace adyacente a un
  centro (p. ej. `C/C=C/[C@@H](C)O`), tanto la ruta directa como el worker aislado SHALL exportar
  MOL y SMILES sin `Pre-condition Violation getNumImplicitHs()`.

#### Scenario: Exportación con E/Z adyacente a un centro
- **GIVEN** un SMILES con E/Z y un centro tetraédrico adyacente
- **WHEN** se exporta en ruta directa o worker aislado
- **THEN** ambos producen MOL y SMILES sin la pre-condición RDKit.

### Requirement: Los `.cmsn` heredados se verifican al abrir sin reescribirse
- **SHALL:** Al abrir un `.cmsn`, cada componente con CIP guardado SHALL compararse contra el CIP
  derivado del dibujo; la contradicción SHALL ofrecer las opciones (conservar descriptor y reflejar
  dibujo / conservar dibujo y recalcular / decidir después) y SHALL ser reversible.
- **SHALL:** Abrir SHALL NO sobrescribir el archivo. Si falta el marcador de convención y una
  componente tiene cuñas/rayados, SHALL solicitarse una decisión por componente (conservar el
  dibujo, reflejar Y sin tocar cuñas o dejar pendiente), con vista previa y R/S de ambas opciones;
  no se infiere el origen manual/SMILES/MOL. Un dibujo sin descriptores y con convención actual no
  recibe descriptores automáticamente.
- **SHALL:** Los pendientes de convención y de contradicciones SHALL sobrevivir a guardar/reabrir;
  el marcador `stereo_convention` SHALL omitirse mientras exista cualquier pendiente. `VERSION`
  SHALL permanecer `0.1.0`.

#### Scenario: Documento heredado con revisión pendiente
- **GIVEN** un CMSN sin marcador y una componente con cuñas sin resolver
- **WHEN** se abre, se guarda y se reabre
- **THEN** se conserva el pendiente, no se sobrescribe el archivo y no se escribe el marcador.

### Requirement: La biblioteca de plantillas revisa las heredadas sin sellarlas por suposición
- **SHALL:** No se migrate automáticamente una plantilla heredada. Toda entrada sin sello de
  convención actual y con estereo SHALL marcarse para revisión, incluso si su MOL externo es
  legible; sólo la creación desde un grafo actual o una reflexión explícita recibe `stereo_clean`.
  «Conservar» cierra la revisión sin crear un sello actual; «Reflejar» invierte Y sin tocar cuñas,
  recalcula el SMILES y entonces sí sella la entrada. SHALL existir copia de seguridad, el primer
  `.pre-stereo-migration.bak` SHALL no sobrescribirse, el pase SHALL ser idempotente y
  `LIBRARY_VERSION` SHALL aumentar. Las predefinidas SHALL regenerarse con
  `sync_builtin_templates` y no migrarse.

#### Scenario: Plantilla externa heredada
- **GIVEN** una plantilla externa sin sello de convención actual
- **WHEN** se importa y se revisa conservando su dibujo
- **THEN** queda revisada pero sin sello actual y se preserva el primer backup.

### Requirement: La inserción y las decisiones estereoquímicas conservan el estado exacto
- **SHALL:** `_insert_molgraph`, `_insert_molgraph_at`, macros, portapapeles y plantillas SHALL
  conservar `stereo_cip`, `stereo_ez` y los demás descriptores estéreo al insertar; undo/redo,
  macros y `setIndex` SHALL restaurar posiciones, descriptores y pendientes exactos.
- **SHALL:** «Reflejar» y «Recalcular» SHALL actuar sólo sobre componentes con R/S/E/Z derivable;
  una entrada `drawn=None` SHALL permanecer pendiente, no se atribuirá a beta.4 y no ofrecerá
  reflexión para esa componente.
- **SHALL:** Fumarico, maleico, `C/C=C/[C@@H](C)O` y ácido tíglico SHALL exportar MOL y SMILES
  coherentes con su configuración y nombre en ambos modos RDKit.

#### Scenario: Inserción de un alqueno con descriptores
- **GIVEN** un grafo con CIP/E/Z y descriptores axial/helical
- **WHEN** se inserta mediante MOL, SMILES, template o macro
- **THEN** se transfieren todos los descriptores y undo/redo los restaura.

### Requirement: El giro 180° preserva la configuración
- **SHALL:** `flip_selection_horizontal`/`flip_selection_vertical` SHALL reflejar coordenadas e
  intercambiar WEDGE↔HASHED y UP↔DOWN (WAVY/EITHER sin cambio) en una sola acción de undo,
  conservando R/S y E/Z; dos giros iguales SHALL restaurar el original.

#### Scenario: Dos giros de 180°
- **GIVEN** una selección con cuñas y descriptores CIP/E/Z
- **WHEN** se aplican dos giros iguales con undo entre ellos
- **THEN** la configuración se conserva y el segundo giro restaura el original.

### Requirement: Los CIP de azufre y fósforo usan el mismo algoritmo en todas las rutas
- **SHALL:** Con cuñas/coordenadas, la quiralidad se deriva con
  `AssignChiralTypesFromBondDirs` y no se sobrescribe desde una letra CIP
  guardada. Sin cuña, el CIP guardado se compara usando `rdCIPLabeler` en ambas
  rutas. Worker, ruta directa, MOL, SMILES, InChI, nombre, descriptores y 3D
  SHALL usar la misma percepción R/S; E/Z y pendientes existentes SHALL conservarse.

#### Scenario: S/P, enantiómeros y workflows reales
- **GIVEN** los cinco SMILES de S/P y morfina, sus enantiómeros y un CIP guardado
  sin cuñas
- **WHEN** se importa, exporta, guarda/reabre, copia/pega o edita una cuña en
  worker y ruta directa
- **THEN** dibujo, MOL, SMILES e InChI representan el mismo estereoisómero; una
  inversión 3D de P se rechaza y no se exporta en silencio.


### Requirement: Una cuña define solo el centro de su extremo estrecho
- **SHALL:** Solo el átomo inicial de una cuña o rayado SHALL considerarse definido
  por el dibujo. Un centro con CIP guardado que el dibujo no define SHALL
  conservarlo en MOL, SMILES, InChI y 3D, o la exportación SHALL fallar con error.

#### Scenario: Cuña dirigida a otro estereocentro
- **GIVEN** una cuña C1→C2 y `stereo_cip` R o S en C2, sin cuña propia
- **WHEN** se exporta a MOL, SMILES o InChI en worker o ruta directa
- **THEN** C1 sigue el dibujo y C2 conserva el CIP guardado.

#### Scenario: CIP imposible de conservar
- **GIVEN** un CIP guardado en un átomo con dos sustituyentes iguales
- **WHEN** se exporta
- **THEN** se devuelve un error y no un resultado sin estereoquímica.

### Requirement: La exportación SMILES conserva la identidad molecular
- **SHALL:** La fusión de átomos superpuestos SHALL limitarse a cierres de anillo y
  uniones de fragmentos dibujados; SHALL NOT aplicarse a átomos próximos por la
  proyección 2D de una molécula puenteada ni producir valencias imposibles. Con
  RDKit disponible, el SMILES SHALL poder leerse antes de devolverse.

#### Scenario: Opioides importados
- **GIVEN** morfina, codeína o naloxona importadas, con o sin estereoquímica
- **WHEN** se exportan con `molgraph_to_smiles` o `molgraph_to_smiles_isolated_or_error`
- **THEN** fórmula, número de átomos y SMILES canónico coinciden con el original.

#### Scenario: Anillo cerrado por superposición
- **GIVEN** una cadena cuyo extremo se dibujó sobre otro átomo de la cadena
- **WHEN** se exporta a SMILES
- **THEN** ambos átomos se unen y el anillo queda cerrado.

#### Scenario: SMILES ilegible
- **GIVEN** un dibujo con una valencia imposible
- **WHEN** se exporta a SMILES
- **THEN** se devuelve un error `invalid_smiles` y no el texto ilegible.

### Requirement: Quitar la última cuña propia elimina la configuración
- **SHALL:** Cuando una edición quita la última cuña o rayado propio de un centro, su
  `stereo_cip` SHALL borrarse. Si queda otra cuña propia, SHALL recalcularse desde el
  dibujo. Los centros que ya estaban sin cuña propia SHALL conservar su CIP.

#### Scenario: Cuña cambiada a enlace simple u ondulado
- **GIVEN** `C[C@H](N)C(=O)O` importado
- **WHEN** su cuña se cambia a simple u ondulada, o se borra
- **THEN** MOL, SMILES, InChI y nombre no contienen R/S, también tras reabrir
- **AND** undo y redo restauran exactamente dibujo y descriptor.

#### Scenario: Documento con una decisión pendiente
- **GIVEN** un documento antiguo con contradicción o revisión sin resolver
- **WHEN** se quita la cuña de uno de sus centros
- **THEN** el CIP guardado se conserva y la decisión sigue pendiente, también tras
  guardar y reabrir, hasta que el usuario la resuelva.

### Requirement: Undo y redo incluyen cambios hechos fuera de un comando
- **SHALL:** El historial SHALL actualizar el estado estereoquímico del índice actual
  antes de abandonarlo.

#### Scenario: Descriptor asignado antes de un comando o macro
- **GIVEN** un `stereo_cip` asignado directamente en el modelo
- **WHEN** se ejecuta un comando o macro y se deshace
- **THEN** el descriptor vuelve con el valor asignado y redo recupera el estado posterior.

### Requirement: La decisión estereoquímica pendiente es por molécula
- **SHALL:** Si el archivo contiene una lista de pendientes, el sistema SHALL preguntar
  sólo por las moléculas de esa lista. La detección completa SHALL usarse únicamente si
  el archivo no tiene marcador de convención ni lista. La recuperación de sesión SHALL
  aplicar las mismas reglas. El marcador SHALL escribirse sólo sin pendientes.

#### Scenario: Reabrir tras resolver una molécula y aplazar otra
- **GIVEN** un documento antiguo con A reflejada o conservada y B aplazada
- **WHEN** se guarda y se reabre
- **THEN** se pregunta sólo por B
- **AND** al reflejar B, A no cambia y B coincide con su SMILES original.

#### Scenario: Molécula nueva en un documento pendiente
- **GIVEN** un documento pendiente al que se importa una molécula
- **WHEN** se guarda y se reabre
- **THEN** no se pregunta por la molécula nueva.

### Requirement: Las ediciones conservan la decisión pendiente de cada molécula
- **SHALL:** Una edición que una una molécula pendiente a otros átomos, o le dibuje una
  cuña, SHALL revertirse y pedir la decisión antes. Nunca SHALL reflejarse un átomo ya
  resuelto. Al dividirla, cada fragmento con cuñas SHALL seguir pendiente; al borrarla,
  SHALL salir de la lista; sus copias SHALL quedar pendientes.

#### Scenario: Unir una molécula pendiente
- **GIVEN** B pendiente y A resuelta
- **WHEN** se dibuja un enlace entre ellas
- **THEN** el documento no cambia y se pide decidir sobre B
- **AND** tras decidir, la unión se puede repetir sin mover los átomos de A.

#### Scenario: Pegar en otro documento
- **GIVEN** una molécula pendiente copiada
- **WHEN** se pega en un documento con marcador actual
- **THEN** la copia queda pendiente y undo restaura el marcador.

### Requirement: Una contradicción química se avisa con independencia de los pendientes
- **SHALL:** Al abrir, recuperar o exportar, el sistema SHALL avisar de toda diferencia
  entre dibujo y descriptor guardado, esté o no la molécula en la lista de pendientes.
  Cada molécula SHALL resolverse por separado. Un fallo de cálculo SHALL NOT vaciar la
  lista, sellar el documento ni presentarse como ausencia de contradicciones.

#### Scenario: Molécula resuelta y contradictoria junto a otra pendiente
- **GIVEN** A resuelta con un descriptor contrario a su dibujo y B pendiente
- **WHEN** se abre el documento o se recupera la sesión
- **THEN** se pregunta el origen sólo de B y se avisa de la contradicción de A
- **AND** resolver una no modifica ni cierra la otra.

#### Scenario: RDKit falla de forma temporal
- **GIVEN** un documento con pendientes
- **WHEN** falla la derivación al revisarlos
- **THEN** los pendientes se conservan y el documento no se marca como resuelto.

### Requirement: La revisión del origen es visual y no modifica nada por sí sola
- **SHALL:** El diálogo SHALL mostrar el dibujo actual y el resultado exacto de
  reflejarlo, a la misma escala y con su configuración. Sólo pulsar una opción SHALL
  modificar el documento, de forma deshacible. Enter sin elegir, Escape y cerrar SHALL
  aplazar. No SHALL atribuir un origen ni asignar configuración a un centro sin definir.

#### Scenario: Elegir una alternativa
- **GIVEN** una molécula pendiente con ambas alternativas calculadas
- **WHEN** se elige una
- **THEN** coordenadas y descriptores coinciden con los de su vista previa
- **AND** deshacer restaura el documento y la decisión pendiente.

#### Scenario: Compuesto meso
- **GIVEN** un compuesto meso
- **WHEN** se muestra el diálogo
- **THEN** indica que las dos opciones son el mismo compuesto.

#### Scenario: Alternativa no disponible
- **WHEN** no se puede calcular o separar una alternativa
- **THEN** su botón está desactivado con un motivo y siempre se puede aplazar.

### Requirement: E/Z sólo se deriva donde tiene significado
- **SHALL:** El sistema SHALL NOT asignar E/Z a dobles enlaces de anillos de menos de
  ocho miembros, incluidos los aromáticos. Es el criterio operativo de RDKit, no una
  imposibilidad química.
- **SHALL:** El sistema SHALL NOT asignar E/Z si los dos sustituyentes de un extremo son
  equivalentes según CIP. SHALL distinguir isótopos y SHALL NOT desempatar por
  identificadores, orden ni rangos canónicos.

#### Scenario: Resolver una molécula con anillo aromático
- **WHEN** se conserva o refleja 1-feniletanol
- **THEN** ningún enlace del anillo recibe E/Z.

#### Scenario: Hidrógenos explícitos
- **GIVEN** fluoroeteno con uno o más hidrógenos dibujados
- **WHEN** se importa, resuelve, guarda o exporta
- **THEN** no recibe E ni Z
- **AND** con deuterio en lugar de uno de los hidrógenos del CH₂ sí puede recibirlo.

### Requirement: Lo no especificado se conserva
- **SHALL:** Un doble enlace sin geometría declarada SHALL seguir sin especificar tras
  importar, exportar, guardar, copiar, mover, girar, limpiar o resolver el documento.
- **SHALL:** Un doble enlace trazado por el usuario SHALL exportarse con la geometría dibujada.

#### Scenario: Ida y vuelta de un alqueno sin especificar
- **GIVEN** `FC=CF`
- **WHEN** pasa cinco veces por SMILES, CMSN, copia y MOL
- **THEN** su InChI es el del compuesto sin especificar.

#### Scenario: Alqueno trazado
- **WHEN** el usuario traza F–C=C–F en Z y exporta
- **THEN** MOL, SDF, SMILES e InChI describen el isómero Z.

### Requirement: El dibujo generado conserva los centros
- **SHALL:** Un dibujo generado al importar SHALL releerse; si pierde un centro, SHALL
  probarse otro método de dibujo.
- **SHALL:** El InChI SHALL calcularse desde la configuración percibida.

#### Scenario: Polianillos con puentes
- **WHEN** se importan artemisinina o morfina y se exportan
- **THEN** el InChI de cada ruta coincide con la referencia de PubChem.

### Requirement: Los avisos corresponden a lo transferido
- **SHALL:** Toda salida química SHALL avisar una vez si lo transferido tiene pendientes,
  contradicciones o un fallo de comprobación, y SHALL NOT avisar por otras moléculas.
- **SHALL:** Ctrl+C SHALL avisar sin abrir un diálogo.

#### Scenario: Selección resuelta junto a otra pendiente
- **WHEN** se copia o exporta sólo la molécula resuelta
- **THEN** no hay aviso.

### Requirement: Un fallo tras editar no valida el descriptor anterior
- **SHALL:** Si el recálculo falla, el sistema SHALL conservar el descriptor, señalar la
  molécula como no comprobada, no sellar el documento y reintentar después.
- **SHALL:** Este estado SHALL NOT bloquear la edición y SHALL seguir a deshacer y rehacer.

#### Scenario: Recuperación
- **GIVEN** una cuña invertida mientras RDKit fallaba
- **WHEN** RDKit responde y se edita o exporta
- **THEN** el descriptor coincide con el dibujo y desaparece la señal.

### Requirement: CML transporta la configuración
- **SHALL:** Un CML SHALL describir R/S y E/Z declarados con `atomParity` y `bondStereo` según la
  norma, sin depender de las extensiones de ChemUSON.
- **SHALL:** Una discrepancia entre capas SHALL preguntarse; SHALL NOT resolverse en silencio.
- **SHALL:** Un CML anterior SHALL abrirse sin asignarle geometría.

#### Scenario: Lector ajeno
- **GIVEN** un CML sin cuñas, coordenadas ni extensiones
- **WHEN** lo lee otro programa conforme a la norma
- **THEN** obtiene el mismo enantiómero.

#### Scenario: Capas contradictorias
- **WHEN** `atomParity` y el dibujo indican configuraciones opuestas
- **THEN** al abrir se muestra la pregunta habitual de contradicciones.

### Requirement: La geometría ambigua antigua se puede confirmar
- **SHALL:** Sólo SHALL preguntarse por dobles enlaces de documentos sin la marca, que admitan
  E/Z, la muestren y no la declaren.
- **SHALL:** Aceptarla SHALL NOT mover átomos, y aplazarla SHALL NOT aceptarla.

#### Scenario: Ácido fumárico antiguo
- **GIVEN** un `.cmsn` dibujado a mano con beta.4
- **WHEN** el usuario conserva la geometría observada
- **THEN** el InChI es el del ácido fumárico, también tras cinco guardados.

### Requirement: Un doble enlace desconocido se ve como doble
- **SHALL:** Un enlace de orden 2 y geometría desconocida SHALL dibujarse con dos trazos.

#### Scenario: Comparación con un sencillo ondulado
- **WHEN** ambos aparecen en el lienzo
- **THEN** se distinguen por el número de trazos.

### Requirement: Exportar informa de lo que se pierde
- **SHALL:** Una exportación química SHALL comprobar el texto generado y, si pierde o no puede
  verificar estereoquímica, SHALL preguntar una sola vez antes de escribir.
- **SHALL:** Cancelar SHALL dejar intactos el archivo, el portapapeles, el documento y el historial.

#### Scenario: Selección que deja fuera la cuña
- **WHEN** se exporta un centro sin el sustituyente que lleva su cuña
- **THEN** el recorte no recibe configuración y se avisa.
