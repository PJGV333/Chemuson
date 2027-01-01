# Diseño

## Decisiones
- **Cuatro juicios separados.** Que el nombre cuente la molécula (cobertura), que siga una regla (validez), que la
  regla sea la preferida (preferencia) y qué lo comprobó (evidencia) no se mezclan en un solo «correcto».
- **Un perfil, no dos motores.** El árbol es el mismo; el perfil decide los puntos en que la norma deja elegir.
- **Los localizadores se omiten por regla** (P-14.3.4.1 a .6), mirando las posiciones sustituibles del hidruro y no
  una lista de nombres. La omisión se decide sobre el esqueleto: si no puede nacer otro isómero.
- **Tablas permitidas: las de la norma** (nombres retenidos, sistemas de anillos), como plantillas de esqueleto.
  Ninguna se indexa por SMILES, InChI, CID ni fórmula.
- **La cobertura no se relaja.** Lo que sale `failed` se arregla en la regla que lo causa. Si un dominio queda
  fuera, se detecta antes de nombrar, por su propiedad química.
- **Las medidas.** El conjunto de desarrollo son los 2608 PIN de N.1; 314 PIN de P-5 y P-7 quedan sin mirar hasta el
  final. La muestra nueva de PubChem se parte por esqueletos de Murcko y su reserva tampoco se mira.

## Riesgos
- Omitir un localizador que hacía falta. Lo vigilan la relectura externa y los pares mínimos.
- Un nombre preferido en un trozo y general en otro: la preferencia se propaga hacia arriba.
