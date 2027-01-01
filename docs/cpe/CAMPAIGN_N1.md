# N.1 — Integridad estructural de los nombres

Rama `fix/cpe-v1-validation-and-editor-consolidation`, desde `4c4433bf`. Local, sin publicar. Cómo funciona el motor:
[NAMING.md](NAMING.md). Lo que no hace: [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md). Pruebas: `validation.md` del
OpenSpec `guarantee-structural-naming-integrity`.

## Qué pasaba
`NCCCc1ccc(C(C)NCO)cc1` (C₁₂H₂₀N₂O) se llamaba «3-phenylpropan-1-amine» (C₉H₁₃N). El motor elegía la cadena de
carbonos más larga y buscaba los grupos sólo en ella; un anillo sustituido se citaba siempre «phenyl»; y la
comprobación contaba átomos, pero el panel y la CLI daban el nombre aunque fallara. No era un caso suelto.

## Qué hay ahora
El grupo principal se busca en toda la molécula con el CPE, lo que cuelga se nombra por recursión, y cada trozo apunta
qué átomos y enlaces dice. Si la suma no es la molécula, no hay nombre, y se dice por qué.

MAN-01: `({1-[4-(3-aminopropyl)phenyl]ethyl}amino)methanol`.

| Fase | Estado | Nota |
| --- | --- | --- |
| A–B Reproducción y auditoría | Hecha | seis rutas, la misma causa |
| C Grupo principal y progenitor | Validada | P-41, P-44 y P-45 |
| D Integración con el CPE | Implementada | una sola ruta de producción |
| E Sustituyentes recursivos | Validada | |
| F Cobertura y estados | Implementada | comprobación interna, no una prueba independiente |
| G Interfaz, CLI y exportación | Implementada | el asistente no usa nombres |
| H Numeración | Parcial | la jerárquica está calculada y propuesta; no está en pantalla |
| I Corpus | Implementada | 191 estructuras en 21 familias |
| J Validación independiente | Validada | OPSIN y RDKit, en local |
| K Validación global | Hecha | |

**Validada**: comprobada contra algo de fuera del código. **Implementada**: hecha, con pruebas propias.

## Medidas
OPSIN 2.8.0 lee el nombre y RDKit compara la estructura. Ninguno de los dos lo ha escrito. «Misma» incluye 4 y 2
nombres que escriben otro tautómero con el mismo InChI.

| Conjunto | Antes: misma estructura | Ahora: misma estructura | Ahora: otra estructura | Ahora: sin nombre |
| --- | --: | --: | --: | --: |
| Desarrollo, 11 094 de PubChem | 79 | 10 889 | 0 (*) | 202 |
| Reservada, 11 072 de PubChem | 54 | 10 870 | 0 | 199 |
| Cobertura histórica, 120 | 102 | 114 | 0 | 0 |

Los restos hasta el total: 1 configuración que OPSIN escribe de otra forma en cada muestra y 1 y 2 nombres que no lee.
La cobertura histórica compara texto: los 6 que no coinciden con su referencia (antes 15, y 3 sin nombre) son de estilo.
(*) Hay uno más que OPSIN devuelve cambiado: lee mal un `OS[O⁻]` encadenado.

La muestra reservada se miró **una vez** con el motor terminado (10 869 bien, 0 otra estructura). Después ya no es ciega,
y sirve de regresión. Ningún nombre que antes saliera completo se ha perdido en las dos muestras ni en el corpus.

**Frente a la norma.** De 2608 nombres que el Blue Book marca «(PIN)» y OPSIN lee, 1087 salen idénticos, 1282 dicen la
misma estructura de otra manera, 226 no salen y 13 se leen distintos. Mirados uno a uno: 11 son otro reparto de los
mismos dobles, con el mismo InChI; en uno OPSIN lee mal el nuestro; y en otro, el del ¹²⁵I, CPE y norma ordenan de otra
forma el yodo sin masa.

**Coste**, en un hilo: mediana 0,17 ms, p95 1,29 ms, máximo 30 ms (antes 0,57, 1,39 y 10,7 en la misma máquina). Más
rápido en lo corriente y más lento en lo grande, donde antes casi nunca se llegaba a un nombre.

## Defectos que encontró el contraste, y no los corpus
Dos muestras de PubChem daban cero errores y aun así había nombres «completos» que perdían un dato: un isótopo en
`disulfanyl` y la configuración de un sulfinato. La cobertura copiaba de la molécula lo que tenía que comprobar. Hay más
en el mensaje de `39c43b0b`. La lección: cero errores en PubChem no es cero errores.

## Commits
`3670b170` grupo principal · `60c2863b` motor y cobertura · `43a142a0` CLI · `1e3bd849` ventana · `4ca2e3ca` corpus ·
`39c43b0b`, `e5f1fa43` contraste con los preferidos.

## Queda
- Que el propietario mire el panel y la hoja: la estética no la aprueba nadie más.
- La numeración jerárquica en pantalla: diseño en [NAMING.md](NAMING.md), para otra campaña.
- Nomenclatura multiplicativa y de reemplazo, más sistemas fusionados, sales y mezclas.

No se afirma equivalencia científica universal: se afirma lo medido, sobre lo medido.
