# Los orbitales (D11)

Rama `migration/rust-core`. El catálogo de orbitales que venía de la versión
en Python eran contornos dibujados a mano y guardados en
`crates/chemuson-render/src/orbitals.json`. Ahora las formas **se calculan**,
y el dibujo se puede comprobar preguntándole a la función.

## 1. Clasificación de lo que había

Quince familias. Se clasificaron antes de tocar nada, mirando cada una:

| Clase | Qué significa |
| --- | --- |
| **A** | Correcta: la forma es la de la función. |
| **B** | Convenio de dibujo justificable (una proyección, no un corte). |
| **C** | Heredada y aceptable, pero sin calcular. |
| **D** | Incompleta o mal rotulada. |
| **E** | Engañosa: dice algo que no es. |
| **F** | No es un orbital. |

| Familia heredada | Clase | Por qué | Qué se ha hecho |
| --- | :---: | --- | --- |
| `s` | C | Una esfera, bien, pero dibujada a mano | Calculada |
| `p` | C | Dos lóbulos, bien | Calculada |
| `d` | D | Cuatro lóbulos correctos, rotulada sólo «Orbital d» | Calculada y rotulada d(x²−y²) |
| `dz2` | C | Dos lóbulos y el anillo, bien | Calculada |
| `f` | D | Seis lóbulos correctos, rotulada sólo «Orbital f» | Calculada y rotulada fx(x²−3y²) |
| `fz3` | C | Dos lóbulos y dos anillos, bien | Calculada |
| `fxz2` | C | Seis lóbulos, bien | Calculada |
| `fxyz` | B | Ocho lóbulos: es una proyección, no cabe en un corte | Se ofrece el **corte** calculado; el dibujo heredado se conserva |
| `fzx2y2` | B | Lo mismo | Igual |
| `sp_lobe` | C | Lóbulo grande y pequeño | Calculado |
| `sp2` | B | Tres lóbulos a 120°, convenio | Calculado |
| `sp3` | **E** | **Cuatro lóbulos a 90° en el plano: eso no es un tetraedro** | Rehecho como proyección del tetraedro |
| `sigma_bonding` | C | Nube entre dos núcleos | Calculada |
| `pi_bonding` | C | Dos nubes paralelas | Calculada |
| `torus` | **F** | **Un toroide suelto no es un orbital**: es una parte del dz² y del fz³ | Retirado del catálogo visible; se sigue dibujando en los documentos que lo usaron |

## 2. Cómo se calculan ahora

`crates/chemuson-render/src/harmonics.rs`. Para cada familia:

1. Se escribe su **función de onda** en el plano del corte: la parte radial
   de Slater —sin nodo radial, que es la base mínima con la que se dibujan
   los orbitales— por el **armónico esférico real** que le corresponde.
   `e^-r` para el 1s, `r·e^(−r/2)` para el 2s y el 2p, `r²·e^(−r/3)` para el
   3d y `r³·e^(−r/4)` para el 4f.
2. Se busca la **línea de nivel** `|ψ| = 0,10 · máx|ψ|` sobre una malla de
   240 × 240, por cuadrículas, y se encadenan los trozos hasta cerrar cada
   contorno. El mismo criterio para todos: así los tamaños relativos
   significan algo.
3. El **signo de ψ** separa los lóbulos y es lo que se dibuja como fase: el
   negativo, oscuro.

Los **híbridos** son `(s + λ·p)/√(1+λ²)` con λ = 1, √2 y √3. Como las dos
partes radiales son la misma, queda la forma angular `1 + λ·cos θ`:

| Híbrido | λ | Dónde se anula | Lóbulo de atrás |
| --- | ---: | --- | --- |
| sp | 1 | sólo en el eje, θ = 180° | **no tiene** |
| sp² | √2 | θ = 135° | sí, pequeño |
| sp³ | √3 | θ = 125,3° | sí, mayor |

Cuanto más carácter s, más dirigido el híbrido. Eso se enseña en clase y
aquí sale de la función, no de la mano que dibuja. Hay prueba de ello.

Los **de enlace** no se componen juntando lóbulos: se calculan como lo que
son, la suma y la resta de las funciones de los dos átomos, a la distancia de
un enlace de verdad —2,9 radios de Bohr entre dos carbonos de enlace
sencillo, 2,5 para el doble—. Por eso el σ sale con su nube entre los
núcleos y el σ* con el nodo en medio, sin que nadie los coloque ahí.

## 3. Los siete f

Siete orbitales f, cinco formas distintas en un plano:

| Orbital | Forma |
| --- | --- |
| fz³ | Dos lóbulos y dos anillos |
| fxz² | Seis lóbulos |
| fyz² | El mismo, girado 90° alrededor de z |
| fx(x²−3y²) | Seis lóbulos en el plano ecuatorial |
| fy(3x²−y²) | El mismo, girado |
| fxyz | Ocho lóbulos entre ejes: **no cabe en un corte** |
| fz(x²−y²) | Ocho lóbulos: tampoco |

Los dos últimos se ofrecen como **corte**, dicho en su nombre. En ese corte
los dos se ven igual, y eso no es un defecto del dibujo: es lo que se ve. El
dibujo heredado de ocho lóbulos sigue disponible para los documentos que ya
lo usaban.

## 4. Lo que cambia para quien ya tenía dibujos

Un documento antiguo con un orbital se **redibuja** con la forma calculada,
salvo el toroide y los dos f de ocho lóbulos, que conservan su dibujo. Los
datos del documento no cambian: el tipo, los anclajes y los estilos por
partes se guardan igual, y los nombres de las partes se han conservado
—`top`, `bottom`, `ring`, `major`, `minor`, `lobe_0`…— para que un color
puesto a mano siga aplicándose donde se puso.

## 5. Pruebas y evidencias

`crates/chemuson-render/tests/armonicos.rs`, seis pruebas: cuántos lóbulos
da cada función, que las fases se alternan alrededor del átomo, que el σ*
tiene su nodo y el π* sus cuatro lóbulos, que el lóbulo de atrás crece con el
carácter p, que los nodos están donde la función se anula —el cono mágico del
dz² a 54,7°, los dos conos del fz³— y que todo el catálogo se dibuja, lo
heredado incluido.

Lámina comparativa:
`~/Documentos/ChemUSON-evidencias/native-development/09-orbitales/catalogo.png`
y su versión vectorial `catalogo.svg`, inspeccionadas.
