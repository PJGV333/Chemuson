# Estrategia de migración

Propuesta. En esta fase no se ha escrito Rust ni se ha creado ningún *workspace*.

## Conclusión
1. **Lo que hoy se nota lento no se arregla con Rust.** Son un bucle por píxel, cálculos que se
   repiten por cada enlace y un proceso nuevo por cada llamada a RDKit. Las tres causas se corrigen
   en Python, con menos riesgo.
2. **Primero la corrección algorítmica y después Rust.** Al revés, se mediría la mejora equivocada.
3. **Primer módulo recomendado: conectividad y anillos.** Es puro, pequeño y fácil de comparar. Sirve
   para probar la compilación y la distribución, no para prometer velocidad.

## Capas

```
Python/PyQt6           interfaz, historial, dibujo, portapapeles, RDKit
  └ API compatible     mismas firmas que hoy; elige implementación
      ├ Python         referencia; se conserva
      └ PyO3           convierte datos y nada más
          └ núcleo Rust   sin Python, sin Qt y sin RDKit
```

Posible organización, cuando se apruebe la fase R1:

```
native/
  Cargo.toml           workspace
  chemuson-core/       grafo compacto de lectura, conectividad y anillos
  chemuson-geometry/   segmentos, distancias, colisiones y fuerzas
  chemuson-py/         extensión PyO3, módulo chemuson_native
```

No se propone `chemuson-io`: guardar tarda milisegundos y el resto de formatos depende de RDKit.

Reglas:
- La extensión es **opcional**. Si no carga, la aplicación usa Python y lo anota en el diagnóstico.
- Una variable de entorno fuerza cada implementación, para comparar y para descartar problemas.
- Las diferencias se buscan en pruebas y no en la sesión del usuario.
- No se reimplementan RDKit, CIP, el dibujo ni el historial.

## Frontera entre Python y Rust
- Una llamada por operación, nunca por átomo. Se envían listas planas: ID, coordenadas, extremos,
  orden y estilo. Se devuelve el resultado, sin compartir objetos.
- El coste de esa copia **no está medido**. Es la primera medida de R1: si se acerca al ahorro, el
  candidato se descarta.
- El modelo sigue siendo de Python. Compartir memoria obligaría a sincronizar cada edición.
- El GIL se cede con [`Python::detach`][detach] sólo en cálculos largos y sin tocar objetos Python.
  Para que la interfaz no se bloquee hace falta además un hilo de trabajo; ceder el GIL no basta.
- El paralelismo se deja para más tarde: sumar en otro orden cambia el último decimal (I13).

## Compilación y distribución

| Tema | Propuesta | Estado |
|---|---|---|
| Rust | Estable, con versión fijada y `Cargo.lock` en el repositorio | 1.97.1 en este equipo |
| PyO3 | La publicada al empezar R1; las notas de 0.26 y 0.27 ya cubren [Python 3.14][pyo3] | Sin compilar aquí |
| ABI | `abi3-py310`: un binario por plataforma, porque `pyproject.toml` pide Python ≥ 3.10 | Por probar con 3.11 y 3.14 |
| Python sin GIL | Fuera de alcance: [no carga ruedas abi3][abi] | — |
| Construcción | [maturin][maturin], en un paquete aparte. `chemuson` sigue con setuptools | Por probar |
| Linux | Rueda manylinux; la glibc mínima será la del AppImage actual | Por probar |
| Windows | MSVC en `windows-latest` | Por probar |
| PyInstaller | Import oculto explícito y un smoke que cargue el módulo: [los imports hechos desde código compilado no se detectan][pyi] | Por probar |
| Flatpak | Extensión `rust-stable` y [fuentes de Cargo generadas][flatpak], porque se construye sin red. Alternativa: incluir la rueda ya compilada | Por probar |

Mientras la extensión sea opcional, un fallo de su construcción no debe impedir publicar.

## Candidatos
Costes con 100 / 496 / 914 átomos. La mejora posible no se estima: no hay nada compilado que medir.

| Candidato | Coste medido | Complejidad | Riesgo científico | Riesgo visual | Datos que cruzan | Pruebas diferenciales |
|---|---|---|---|---|---|---|
| **1. Conectividad y anillos** | 0,9 / 17 / 57 ms por llamada; hoy se repite por enlace | Baja | Bajo: altera nombres y dobles enlaces si cambia un desempate | Bajo | Pares de ID | Fáciles: comparar conjuntos |
| **2. Cruces y distancias** (`clean2d/safety.py`) | Parte de Clean 2D, sin aislar | Baja | Medio: decide si se acepta un dibujo | Medio | Coordenadas y pares | Fáciles, con casos degenerados |
| **3. Dirección de un enlace nuevo** | 8 / 130 / 417 ms | Media: mezclada con Qt y estado | Bajo | Medio: cambia dónde cae el enlace | Coordenadas, pares y estilo | Exigen separar antes el cálculo |
| **4. Fuerzas de Clean 2D** (`clean2d/v2.py`) | Unos 50 ms en modo rápido con 100 átomos, una sola medida | Media | Medio | **Alto**: el error se acumula por iteración | Coordenadas, enlaces y parámetros | Posibles con tolerancia; hay corpus |
| **5. Recorte de bordes del PNG** | 1,3 / 1,2 / 1,2 s | Baja | Ninguno | Ninguno si es idéntico | Imagen entera | Triviales |

- El **5** es el más caro y **no debe hacerse en Rust**: NumPy, que ya es dependencia, lo deja en
  1–8 ms.
- El **3** se explica casi entero por `atom_degree`, que recorre todos los enlaces por cada átomo. Un
  índice de vecinos en Python va primero.
- El **1** perderá casi todo su peso cuando los anillos se calculen una vez por cambio de topología.
  Se recomienda por ser el ensayo más barato y seguro, no por su ahorro.
- Si tras corregir Python ningún candidato pasa de unos milisegundos en documentos habituales, lo
  correcto es **no seguir** con Rust en ese punto.

## Orden propuesto
1. **Python.** Recorte con NumPy, anillos una vez por topología, vecinos indexados, inserción por
   lotes, una sola llamada a RDKit por copia y nombre IUPAC fuera del hilo de la interfaz.
   Cada cambio, con igualdad exacta de resultados y nueva medida.
2. **R1.** `chemuson_native` con sólo conectividad y anillos, opcional. Se mide el cruce y se
   comprueban las cinco formas de distribución.
3. **R2.** Cruces y distancias, si R1 compensa. Clean 2D al final y sólo si sigue pesando.

Condiciones para aceptar un módulo:
- Igualdad con Python en el corpus y en grafos aleatorios con semilla fija.
- Las 60 suites científicas, con las tres versiones de RDKit y en los dos modos.
- Mejora medida **de la operación completa**, no sólo de la función.
- Paquetes de Linux y Windows que arrancan con y sin la extensión.

## Riesgos
- **Científicos:** desempates distintos, orden de iteración y coordenadas en 32 bits.
- **Visuales:** diferencias de redondeo que cambian una decisión discreta.
- **Técnicos:** dos implementaciones que mantener, otra cadena de compilación en cada paquete y
  fallos nativos que cierran la aplicación. Un `panic` debe convertirse en excepción de Python.

[detach]: https://docs.rs/crate/pyo3/0.29.2/source/guide/src/parallelism.md
[pyo3]: https://pyo3.rs/v0.27.2/changelog
[abi]: https://docs.rs/crate/pyo3/0.29.2/source/guide/src/building-and-distribution.md
[maturin]: https://github.com/PyO3/maturin
[pyi]: https://pyinstaller.org/en/v6.7.0/when-things-go-wrong.html
[flatpak]: https://develop.kde.org/docs/getting-started/rust/rust-flatpak/
