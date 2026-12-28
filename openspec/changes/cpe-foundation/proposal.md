# Núcleo de percepción química (CPE)

## Por qué
La percepción topológica de ChemUSON está escrita cinco veces en cuatro
crates, sin caché y sin acuerdo sobre qué es un anillo. El inventario está
en `docs/cpe/ALGORITHMS.md`. Cada módulo —nombres, renderizado,
proyecciones, Clean 2D— construye su propia adyacencia y recorre el grafo
entero cuando necesita saber si un enlace está en un ciclo.

El propietario quiere que ChemUSON interprete estructuras inéditas con
reglas químicas generales. Eso pide una base común: un motor de percepción
que responda sobre el grafo, que diga de dónde sale cada respuesta y que no
invente lo que no sabe.

## Qué cambia
- **CPE-2** Modelo de grafo: vista inmutable y compacta del `MolGraph`, con
  mapeo bidireccional de identificadores y políticas de conectividad.
- **CPE-3** Matrices: adyacencia, grados, laplaciana, incidencia orientada,
  órdenes de enlace y distancias topológicas, bajo demanda y acotadas.
- **CPE-4** Recorridos: BFS, DFS, componentes, distancias, puentes, puntos
  de articulación, componentes biconexas, capas y recorridos filtrados.
- **CPE-5** Ciclos: pertenencia, ciclo mínimo, base mínima de ciclos,
  sistemas de anillos, fusionados, espiro, puenteados y macrociclos.
- **CPE-12 (parcial)** Descriptores topológicos con definición escrita.
- **CPE-14 (parcial)** Los consumidores existentes dejan de reimplementar la
  topología; la CLI gana consultas de percepción.

## Fuera de alcance
Sustituir a RDKit en estereoquímica o CIP. Nomenclatura universal. Nombre a
estructura. Cálculo electrónico. Un servidor MCP. Cambiar el formato `.cmsn`.
