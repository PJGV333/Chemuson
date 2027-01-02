# Reglas de la IUPAC que aplica el motor

Recomendaciones de 2013 (Blue Book, versión web con sus correcciones). Sólo se citan las secciones; el texto es de la
IUPAC. Rutas desde `native/crates/`; `s/` es `chemuson-chemistry/src/naming/systematic/` y `cpe/`, `chemuson-cpe/src/`.
Las pruebas son familias de `chemuson-desktop/tests/datos/nombres.tsv`.

| Regla | Sección | Dónde | Alcance y excepciones | Pruebas |
| --- | --- | --- | --- | --- |
| Clase más antigua | P-41, P-43 | `cpe/characteristic.rs` | las que llevan sufijo; una sin sufijo va como prefijo | grupos de distinta prioridad |
| Esqueleto más antiguo | P-44 | `cpe/characteristic.rs`, `cpe/priorities.rs` | un empate entre no equivalentes no se rompe | desempates |
| Desempate entre nombres | P-45 | `s/build.rs`, `s/parent.rs` | | desempates |
| Localizadores más bajos | P-14.4, P-31.1.4 | `s/parent.rs` | | desempates |
| Omitir localizadores | P-14.3.4.1 a .6 | `s/build.rs` (`omission`) | se decide por las posiciones del hidruro, no por nombres | `one_substituent_decides_whether_a_locant_is_said` |
| Orden alfabético | P-14.5 | `s/words.rs` | | todas |
| Multiplicadores y paréntesis | P-14.2, P-16.5.4 | `s/words.rs` | | todas |
| Hidrógeno indicado y añadido | P-14.7.1, P-14.7.2, P-58.2.3.1 | `s/build.rs` | el indicado va donde van los grupos principales y lo que sobre es «hidro» | hidrógeno añadido, óxidos y valencias; N.3 P-5 |
| Multiplicativa | P-15.3, P-51.3 | `s/multiplied.rs` | unidades iguales con el grupo principal | nombres multiplicativos |
| Reemplazo en cadenas | P-15.4, P-51.4.1 | `cpe/hydrides.rs`, `s/skeleton.rs` | cuatro heterounidades o más; O a Te, N a Bi, Si a Pb, B a Tl | hidruros y cadenas de reemplazo |
| Hidruros de un átomo | P-21.1, P-68 | `s/build.rs` (`lonely`) | grupos 13 a 17 | hidruros y cadenas de reemplazo |
| Hantzsch-Widman | P-22.2.2 | `s/skeleton.rs` | 3 a 10 eslabones; uno de un solo elemento, sin números (P-22.2.2.1.5) | anillos variados; N.3 normas |
| von Baeyer | P-23.2, P-23.3 | `s/skeleton.rs`, `s/longest.rs` | el anillo principal, por barrido exacto; adamantano y cubano, retenidos (P-23.7) | anillos variados; supramolecular |
| Dobles en von Baeyer | P-31.1.4.2 | `s/skeleton.rs` | el mínimo de localizadores compuestos, como «1(15)», antes que nada | supramolecular |
| Espiranos | P-24 | `s/spiro.rs` | no los ramificados | espiranos |
| Fusión | P-25.1 a P-25.3, P-52.2.4 | `s/fusion.rs` | hasta 24 anillos; no un carbono común a cuatro enlaces de anillo | fusion |
| Orientación y numeración de fusionados | P-25.3.2, P-25.3.3 | `s/layout.rs` | sobre una cuadrícula resuelta en enteros | `fused_check.txt` |
| Puentes de fusionados | P-25.4 | `s/bridged.rs` | hasta 4, independientes, también con dobles; no «meteno» ni polivalentes | con puentes |
| Conjuntos de anillos | P-28, P-29.3.5 | `s/assembly.rs` | entre corchetes si llevan carga o son sustituyente | conjuntos de anillos |
| Copias con primas propias | P-69.2.7, P-16.9 | `s/words.rs`, `s/multiplied.rs` | dos series: `1,1''-` | N.3 normas |
| Fanos | P-26, P-52.2.5 | `s/phane.rs` | **sólo se reconocen**: el nombre sale de otra forma y marcado `general`. Un macrociclo no es un fano lineal (P-52.2.5.1) | macrociclos y supramolecular |
| Ácidos, ésteres y amidas | P-65, P-66 | `s/parent.rs`, `s/affixes.rs` | | clases funcionales con reemplazo |
| Oxoácidos de P, S, B… | P-67 | `s/oxoacids.rs` | no los condensados ramificados ni los anhídridos de ácidos de P distintos | clases funcionales con reemplazo |
| Oxoácidos sueltos, de uno y de varios centros | P-67.1.1.1, P-67.2.1 | `composition.rs` (`polynuclear`) | también azínico, azónico, telúrico, diarsónico y distibónico; faltan el hidroxilamina-O-sulfónico y el tiohidroxilamina | N.3 normas |
| Peroxoles, polisulfanos y polinitrógenos | P-63.4.2, P-68.3.1.4, P-68.4.1 | `cpe/hydrides.rs`, `s/affixes.rs` | | N.3 P-5 |
| Cianamidas, tiocianatos, iminas sobre heteroátomos, aminas con un anillo | P-66.1.6.2, P-65.6.3.3.7, P-62.3.1.3, P-62.2.3 | `s/parent.rs`, `s/affixes.rs` | | N.3 P-6 |
| Radicales e iones | P-71 a P-73 | `cpe/ions.rs`, `s/build.rs` | | iones y radicales |
| Amidas, nitrilos e imidas con carga | P-73.1.2.1, P-73.2.3.2, P-71.3.2 | `cpe/characteristic.rs` | el mismo grupo con otra terminación | N.3 P-7 |
| Uronio y análogos | P-73.1.2.2 | `s/parent.rs` | `general` si la palabra vale para dos tautómeros | N.3 P-7 |
| Acilios | P-73.2.3.1 | `s/affixes.rs`, `s/oxoacids.rs` | de C, S, P y As | N.3 P-7 |
| Elegir entre varios centros con carga | P-72.7, P-73.7 | `cpe/characteristic.rs` | | N.3 P-7 |
| Dipolares: óxidos, sulfuros e imidas | P-62.5, P-66.5.4, P-74.2 | `s/parent.rs`, `s/build.rs` | | N.3 P-7 |
| λ | P-14.1 | `s/build.rs` | | hidrógeno añadido, óxidos y valencias |
| Sales y aductos | P-65.6.2, P-14.8, IR-5.4 | `composition.rs`, `relation.rs` | lo que son juntas las piezas lo declara quien dibuja | sales, hidratos y especies inorgánicas |
| Isótopos | P-82 | `s/build.rs`, `s/words.rs` | sustitución; no el marcado específico (P-83) | configuración e isótopos |
| Coordinación | IR-9.1.2, IR-9.2, IR-9.3.3.1, IR-10.2 | `coordination.rs` | un metal, o dos iguales con lo mismo; σ-C, η y κ; sin número de oxidación en los organometálicos (IR-10.2.1.4); la norma no fija preferido: siempre `pending` | coordinación |
| Configuración | P-91 a P-93 | `s/build.rs` | R/S, r/s, E/Z y cumulenos; la letra la da RDKit y la contrasta el CPE | configuración e isótopos |
| Azúcares | P-102 | `saccharide.rs` | monosacáridos, leídos de su proyección | azucares |

## Tablas
Sólo las de la norma, y ninguna por SMILES, InChI, CID o fórmula:
- `s/rings.txt`: sistemas de anillos con nombre retenido o numeración especial (P-25.1, P-25.2.1), como plantillas.
- `composition.rs`: especies inorgánicas sencillas, por su composición y forma; metales y gases nobles.
- Prefijos y sufijos: `s/affixes.rs`, `s/skeleton.rs`, `s/substituents.rs`.

## Las citas
En N.3 se buscó cada número de sección en el texto de la versión web. Cinco que se citaban desde campañas anteriores no existían en ella
(P-23.2.5.1.1, P-23.2.5.1.2, P-31.1.2.4, P-31.1.4.2.4 y P-31.1.4.3.4): se han cambiado por la sección donde está la regla. Ninguna
conducta dependía del número.

## Donde la norma no es uniforme
«methylurea» es PIN en P-14.3.4, sin localizador; P-66.1.6 da «N-(butan-2-yl)selenourea» como PIN, con él. El motor sigue a
P-14.3.4 en todas.

Y lo que no se ha sabido decidir leyendo la norma, donde el motor elige una forma que dice la misma estructura: «sulfanide» con λ⁴ o
«sulfanuide»; «λ⁶-…-ylium» o «λ⁴-…-ium»; «butaniminide» con o sin localizador; «benzo[7]annulenylium» sin posición.
