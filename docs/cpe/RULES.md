# Las reglas que aplica el motor

Cada regla está implementada en un sitio y sólo en uno. Esta hoja dice cuál
es ese sitio, para que nadie la reescriba en otro.

| Regla | Dónde | Resumen |
| --- | --- | --- |
| Un enlace está en un ciclo si y sólo si no es un puente | `topology::ring_bonds` | Teorema, una pasada, O(V+E) |
| Bloques biconexos, puentes y articulaciones | `topology::blocks` | Hopcroft–Tarjan iterativo, sin recursión |
| Base mínima de ciclos | `cycles::minimal_basis` | Horton por bloques, independencia en GF(2), μ por bloque |
| Cuándo la base no es única | `cycles::minimal_basis` | Más candidatos del tamaño elegido que sitios en la base |
| Clase de un sistema de anillos | `cycles::classify` | Jaula, puenteado, fusionado, macrociclo, simple |
| Ciclo mínimo de cada enlace | `cycles::smallest_per_bond` | **No** es una base de ciclos |
| Electrones de valencia | `chemistry::valence_electrons` | Por grupo; `None` fuera del grupo principal |
| Pares libres | `chemistry::shell` | valencia − carga − σ − π, y σ incluye los hidrógenos |
| Hibridación | `chemistry::hybridization` | Por número estérico: 2 sp, 3 sp², 4 sp³ |
| Aromaticidad de un anillo aislado | `chemistry::huckel` | 4n+2 electrones π, con las cuatro reglas de aportación |
| Aromaticidad de un anillo fusionado | `chemistry::aromaticity` | Conjugación completa del anillo; **no** es Hückel |
| Insaturación | `chemistry::unsaturation` | Por la fórmula y por el grafo, y se avisa si difieren |
| Clases de equivalencia | `symmetry::classes` | Refinamiento de colores; los enlaces aromáticos no distinguen |
| Grupos funcionales | `groups::find` | Catálogo escrito de treinta y siete, definiciones locales |
| Política de conectividad | `graph::Policy` | Declarada en la foto; lo excluido queda anotado |
| Dónde puede haber estereoquímica | `stereo::sites` | Cuatro ligandos distintos o que pueden serlo; doble enlace fuera de anillo pequeño |
| Prioridades CIP | `cip`, `cip::auxiliary` | Reglas 1 a 5: [CIP_RULES_COVERAGE.md](CIP_RULES_COVERAGE.md) |

## Las cuatro reglas de aportación π

En un anillo, para cada átomo y por este orden:

1. Enlace múltiple con otro átomo **del mismo anillo**: aporta **un**
   electrón, de modo que un doble enlace pone dos entre los dos átomos.
2. Enlace múltiple con un átomo **de fuera**: aporta **cero** y el anillo
   sigue. Es la tropona, y es la ciclopentadienona.
3. Par libre de un **heteroátomo** o de un **carbanión**: aporta **dos**.
   Es el pirrol, el furano, el tiofeno y el ciclopentadienuro.
4. Carga positiva sin pares libres: aporta **cero**, orbital vacío, y el
   anillo sigue. Es el tropilio.

Y si un átomo no es nada de eso —un carbono neutro sin enlace múltiple—, el
anillo **no es aromático**: o el átomo es sp³, como el CH₂ del
ciclopentadieno, o la estructura está a medio escribir.

## Lo que el motor nunca hace

- Cambiar el orden escrito de un enlace para que algo cuadre.
- Contestar con un número cuando no sabe: hay `Unknown`, hay `None`, y hay
  notas que explican por qué.
- Dar una elección arbitraria por única: si la base de ciclos es ambigua,
  se dice.
- Tratar un enlace de coordinación o una interacción como covalente sin que
  la política lo pida.
