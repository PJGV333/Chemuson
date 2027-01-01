# El motor de nombres

De dónde sale el nombre que ChemUSON enseña, qué garantiza y qué no. Es de la campaña N.1; los números están en
[CAMPAIGN_N1.md](CAMPAIGN_N1.md).

## La regla

Un nombre sale **sólo** si, sumado lo que dice cada uno de sus trozos, da la molécula: los mismos átomos, enlaces,
órdenes, hidrógenos, cargas e isótopos, y la configuración declarada. Si no, no hay nombre, y se dice por qué.

## El camino

```
documento ── perception::structural ──► chemuson_cpe::Molecule
                                             │
   characteristic::find       todos los grupos con sufijo, de toda la molécula
   characteristic::principal  el más antiguo (P-41)
   characteristic::senior_parents  los esqueletos que lo llevan (P-44)
                                             │
   naming::systematic         numera (P-14.4), nombra lo que cuelga por recursión, escribe
   systematic::cover          suma lo dicho y lo compara con la molécula
                                             │
   naming::describe ──► Report { status, name, partial, why, coverage, principal, parts }
        │            │              │               │
     análisis   copiar y hoja   numerar por      chemuson-cli name
                                 el nombre
```

| Capa | Dónde | Sabe de |
|---|---|---|
| Percepción | `chemuson-cpe` | anillos, Kekulé, hidrógenos, grupos, configuración |
| Decisión normativa | `chemuson-cpe::{characteristic, priorities}` | P-41, P-44, P-45 |
| Numeración y texto | `chemuson-chemistry::naming::systematic` | localizadores, palabras, paréntesis |
| Comprobación | `systematic::cover` | que el texto y la molécula digan lo mismo |

No hay otra ruta de producción. Dos piezas antiguas siguen, con un uso acotado:
- `legacy_name` reproduce la versión en Python para compararse con ella. No la llama el programa.
- El motor de cadenas (`linear`, `cyclic`) escribe el nombre **parcial** del diagnóstico cuando el sistemático no llega.

Los nombres por identidad (coroneno, azúcares, complejos de coordinación) van aparte: reconocen la estructura
entera por su InChIKey o la cuentan ligando a ligando. Ninguno se usa si se deja algo.

## Por qué no puede volver a pasar lo de MAN-01

El motor anterior tomaba la cadena de carbonos más larga y buscaba el grupo **en ella**. En
`NCCCc1ccc(C(C)NCO)cc1` esa cadena es el aminopropilo, así que el alcohol, unido a un carbono suelto al otro lado de
un nitrógeno, no se miró nunca; y del anillo sólo se dijo «phenyl». Ahora:

1. El grupo se busca antes que la cadena. El alcohol va delante de la amina (P-41), y el progenitor es el esqueleto
   que lo lleva: metanol, de un carbono.
2. Lo que cuelga se nombra entero, sea lo que sea: metanol ← amino ← etilo ← fenilo ← aminopropilo.
3. Si una rama se olvidara, sus átomos quedarían sin contar y el nombre no saldría.

## Lo que comprueba la cobertura

Cada trozo apunta lo que **su palabra** quiere decir, con constantes, y no lo que hay en el dibujo: «ol» dice un
oxígeno unido por enlace sencillo. Los hidrógenos no se apuntan: salen de la valencia de lo dicho. Así el
comprobador no puede copiar el error que busca. Es una comprobación interna: no sustituye a leer el nombre con otro
programa, que es como se validó (OPSIN).

## Estados

| Estado | Hay `name` | Significa |
|---|---|---|
| `complete` | sí | el nombre dice toda la molécula |
| `partial` | no | se juntó un nombre que se deja algo; sólo en el diagnóstico |
| `unsupported` | no | hay algo que el motor no sabe decir |
| `ambiguous` | no | el dibujo no declara algo, o el CPE y RDKit leen configuraciones distintas |
| `resource-limit` | no | más de 120 átomos pesados, o se acabaron los pasos |
| `failed` | no | el nombre construido cuenta otra molécula: es un error del motor, y ni se enseña |

Si lo que falla es el servicio químico, no hay informe: es un error, y la CLI sale con el código 4.

`complete` no quiere decir «nombre preferido de 2013». El programa escribe «ethan-1-ol», «ethanoic acid» o
«1-ethoxyethane», que son correctos y de su estilo. Cuando además la norma pide otro nombre para el anillo —un
fusionado escrito como von Baeyer—, `alternative` lo dice.

## Coste

Lo que cuelga de un esqueleto lo hace por un puente, así que su nombre sólo depende de ese enlace: se calcula una vez y se
guarda. La recursión no puede pasar de los 120 átomos, y hay un tope de 60 000 pasos.

## Numeración

Hay tres, y no son la misma cosa:

1. **Del dibujo**: el orden en que se recorre lo dibujado. No sale del nombre.
2. **Por el nombre**: los localizadores del progenitor. La escribe `number.chemical` y vive en el documento, así que
   se guarda, se copia y se deshace. MAN-01 lleva un solo número, el 1 del metanol.
3. **Jerárquica**: la de cada sustituyente dentro de sí mismo. `Report::parts` ya la tiene; la interfaz todavía no.

La segunda sale del mismo cálculo que el texto. Si la molécula cambia mientras se numera, el resultado se descarta; si
al volver a pedirla ya no tiene nombre, se quitan los números que llevaba; las otras moléculas de la hoja no se tocan.

### La jerárquica en pantalla (propuesta para otra campaña)

`Part { text, at, atoms, parts }` es un árbol. En MAN-01: metanol (1) → amino → 1-…etil (1, 2) → fenil (1–6) →
3-aminopropil (1–3). Enseñarlos todos a la vez pondría cinco «1» en la hoja. Se propone:

- Pasar por un trozo del nombre en el panel ilumina sus átomos y enseña **sólo su** numeración, sin escribir en el
  documento.
- Escribirla, si se pide, con primas por nivel (1, 1′, 1″), que es como la norma distingue conjuntos.
- No guardar el árbol en el `.cmsn`: se recalcula, y guardado envejecería.
