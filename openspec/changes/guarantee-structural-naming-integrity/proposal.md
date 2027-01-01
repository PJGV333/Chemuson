# Integridad estructural de la nomenclatura (campaña N.1)

## Por qué
Quien es propietario del proyecto dibujó `NCCCc1ccc(C(C)NCO)cc1` y ChemUSON lo llamó «3-phenylpropan-1-amine», que es
C₉H₁₃N y no C₁₂H₂₀N₂O. No es un caso suelto: de 11 094 estructuras de PubChem, el motor da 118 nombres sin
ningún aviso, y **39 describen otra molécula** según OPSIN.

La causa es de arquitectura. El motor (`naming/`, traído de Python) toma la cadena de carbonos más larga y busca
grupos funcionales **sólo en ella**; lo demás se cita con palabras fijas («phenyl» sin mirar qué más lleva el
anillo), y la única comprobación es contar átomos. El CPE sabe elegir progenitor según P-41 y P-44, y nadie se lo
pregunta.

## Qué cambia
- El grupo principal se busca en toda la molécula, con el CPE, y con él el progenitor.
- Los sustituyentes se nombran por recursión, sin lista cerrada de ramas.
- El nombre es un árbol en el que cada trozo dice qué átomos y enlaces cuenta. Si la suma no es la molécula, no
  sale como nombre: sale como diagnóstico.
- El resultado lleva un estado: completo, parcial, fuera de alcance, ambiguo, límite de recursos o fallo.
- Panel, hoja, portapapeles, numeración y CLI usan la misma respuesta.

## Qué no cambia
El modo antiguo (`legacy_name`), que reproduce la versión en Python y se compara con ella. El `.cmsn`. La edición
en Python. RDKit como referencia de producción. La versión.
