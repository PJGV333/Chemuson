# Nomenclatura IUPAC avanzada (campaña N.2)

## Por qué
N.1 dejó un motor que no pierde partes de la molécula, pero que escribe nombres correctos donde la norma prefiere
otros: de los 2608 nombres marcados «(PIN)» en los capítulos medidos del Libro Azul, 1112 salen idénticos y 1257
son la misma molécula con otro texto. Quedan además 12 estructuras de PubChem construidas y rechazadas por la
comprobación, 13 nombres de la norma que releídos no dan la misma estructura, y dominios sin cubrir: fusión
general, multiplicativa, reemplazo, sales, macrociclos. La numeración jerárquica sólo está diseñada.

## Qué cambia
- **El objetivo por defecto es el nombre preferido de 2013** (decisión de quien es propietario del proyecto):
  «ethanol» y no «ethan-1-ol». Se hace con reglas (P-14.3.4, nombres retenidos), no reemplazando texto.
- Un nombre se certifica como preferido sólo si todas las reglas que ha usado son de preferencia conocida. Si no, se
  da como sistemático y se dice.
- Se corrigen por causa las estructuras rechazadas, sin relajar la comprobación.
- Entran reglas generales: isótopos, clases funcionales, multiplicativa, reemplazo, fusión, sales.
- La interfaz gana cuatro numeraciones y el vínculo entre trozos del nombre y átomos.
- El tope de 120 átomos pasa a ser un presupuesto de trabajo.

## Qué no cambia
`legacy_name`, el `.cmsn` ya escrito, la edición en Python, RDKit como referencia de producción y la versión. No
entran dependencias: ni OPSIN ni Java ni Python forman parte de la aplicación; sólo miden desde fuera.
