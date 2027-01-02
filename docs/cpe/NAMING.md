# El motor de nombres

De dónde sale el nombre que ChemUSON enseña, qué garantiza y qué no. Empezó en [N.1](CAMPAIGN_N1.md) y se amplió en
[N.2](CAMPAIGN_N2.md), [N.3](CAMPAIGN_N3.md) y [N.4](CAMPAIGN_N4.md), donde están los números. Las reglas, una a una: [PIN_RULES.md](PIN_RULES.md).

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
   systematic::reading        relee el texto ya escrito y lo vuelve a comparar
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
| Comprobación | `systematic::{cover, reading}` | que lo apuntado, y luego el texto, digan la molécula |

No hay otra ruta de producción. Dos piezas antiguas siguen, con un uso acotado:
- `legacy_name` reproduce la versión en Python para compararse con ella. No la llama el programa.
- El motor de cadenas (`linear`, `cyclic`) escribe el nombre **parcial** del diagnóstico cuando el sistemático no llega.

Los azúcares se leen de su proyección y los complejos de coordinación se cuentan ligando a ligando. No queda ninguna tabla
que reconozca una molécula entera por su InChIKey. Si el dibujo tiene varias especies, `composition` nombra cada una y
las junta. Lo que son juntas lo declara quien dibuja (`relation.rs`, `component_relations` en el `.cmsn`): sal, hidrato, solvato, aducto,
mezcla o independientes. Sin declararlo, dos moléculas neutras no tienen nombre conjunto.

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
programa, que es como se validó ([NAMING_VALIDATION.md](NAMING_VALIDATION.md)). Tiene un límite conocido: mira lo que cada trozo **apunta**, y no lo que
su texto dice. Por ahí se perdieron en N.2 la carga de un fenilo y un aluminio. Por eso hay una segunda capa, la relectura, que
parte sólo del texto; qué ve y qué no, en [NAMING_VALIDATION.md](NAMING_VALIDATION.md).

## Estados

| Estado | Hay `name` | Significa |
|---|---|---|
| `complete` | sí | el nombre dice toda la molécula |
| `partial` | no | se juntó un nombre que se deja algo, o cuyo texto no cuadra al releerlo; sólo en el diagnóstico |
| `unsupported` | no | hay algo que el motor no sabe decir |
| `ambiguous` | no | el dibujo no declara algo, o el CPE y RDKit leen configuraciones distintas |
| `resource-limit` | no | más de 4000 átomos pesados, o se acabó el trabajo permitido |
| `failed` | no | el nombre construido cuenta otra molécula: es un error del motor, y ni se enseña |

Si lo que falla es el servicio químico, no hay informe: es un error, y la CLI sale con el código 4.

`complete` no quiere decir «nombre preferido». Eso lo dice `preference`, aparte:

| Preferencia | Significa |
|---|---|
| `by-rules` | se han seguido las reglas del nombre preferido. **No es un certificado**: a ciegas, en N.3, la mitad de los nombres de la norma salió como ella los da |
| `pending` | la norma no fija todavía el preferido (toda la química inorgánica), o hay un empate que no decide |
| `general` | es un nombre válido y la norma prefiere otra forma, que el motor no escribe |

La elección se puede pedir con sus motivos (`explain.rs`): qué candidatos hubo, cuál se descartó y con qué sección.

`alternative` sigue en la CLI, por compatibilidad: es verdadero cuando la preferencia es `general`.

## Coste

Lo que cuelga de un esqueleto lo hace por un puente, así que su nombre sólo depende de ese enlace: se calcula una vez y se
guarda. No hay tope por tamaño hasta 4000 átomos; lo que se cuenta es el trabajo, en cada búsqueda que puede crecer
(anillo principal, reparto de la fusión, colocación de anillos, puentes) y en el conjunto. Por encima de 100 átomos, la
recursión va en un hilo con su propia pila. Agotar un tope deja el sistema sin ese nombre o sin la marca de preferido. Se puede
cancelar en todo momento menos en la relectura: en N.4, lo más que tardó en parar fue 9 ms.

## Numeración

Hay tres, y no son la misma cosa:

1. **Del dibujo**: el orden en que se recorre lo dibujado. No sale del nombre.
2. **Por el nombre**: los localizadores del progenitor. MAN-01 lleva un solo número, el 1 del metanol.
3. **Por niveles**: la de cada sustituyente dentro de sí mismo, con un color por nivel.

Todas se pueden **ver** sin escribir nada: son una capa sobre la hoja (`guide.rs`), que no entra en el documento, ni en su
historia, ni en lo que se exporta. Señalar un trozo del nombre en el panel enseña sus átomos, y al revés. «Fijar en el
dibujo» escribe la que se ve, con la huella de la molécula; si la molécula cambia, los números viejos se quitan.

Los números salen del mismo cálculo que el texto. Si la molécula cambia mientras se calculan, se descartan.
