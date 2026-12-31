"""La cola de los nombres, aparte de las propiedades numéricas.

Que el texto no sea el de PubChem no quiere decir que el nombre esté mal. Si hay un OPSIN —un programa
independiente que lee nombres—, se le dan los dos y se compara **la estructura** que entiende con la del
caso. OPSIN no es obligatorio y tampoco es un juez: lo que no sabe leer no está mal, está sin decidir.
"""
import csv
import io
import subprocess
from collections import Counter

import identidad
from programa import Referencia

CATEGORIAS = ("coincidente", "variante potencialmente válida", "nombre incompleto", "estructuralmente incorrecto",
              "ausente", "familia fuera de cobertura", "referencia insuficiente", "ambiguo", "no evaluado")
ORGANICOS = {"C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "Se"}


def con_opsin(jar, nombres, plazo=120):
    """`{nombre: SMILES}` de los que OPSIN entiende. Va por líneas: un nombre con saltos no se le da."""
    nombres = sorted({uno for uno in nombres if uno and "\n" not in uno})
    if not nombres:
        return {}
    hecho = subprocess.run(["java", "-Xmx512m", "-jar", str(jar), "-osmi"], input="\n".join(nombres) + "\n",
                           capture_output=True, text=True, timeout=plazo, check=True)
    lineas = hecho.stdout.split("\n")[:len(nombres)]
    if len(lineas) != len(nombres):
        raise RuntimeError("OPSIN no contestó una línea por nombre")
    return {nombre: smiles for nombre, smiles in zip(nombres, lineas) if smiles}


def categoria(nuestro, suyo, elementos, componentes, entrada, leidos, referencia, omite=()):
    """`(categoría, detalle)` de un nombre. `leidos` es `None` si no hay OPSIN."""
    if not nuestro:
        raros = sorted(set(elementos) - ORGANICOS)
        if raros or (componentes or 1) > 1 or "C" not in elementos:
            return "familia fuera de cobertura", "sal, mezcla, metal o inorgánico: el motor no lo nombra"
        return "ausente", "es orgánica, de un solo componente y el motor no la nombra"
    if nuestro == suyo:
        return "coincidente", ""
    if leidos is None or not referencia.version:
        return "no evaluado", "hacen falta OPSIN y RDKit para leer el nombre"
    if nuestro not in leidos:
        if omite:
            return "nombre incompleto", f"avisa de que no dice {', '.join(omite)}; OPSIN no lo entiende"
        return ("ambiguo" if suyo else "referencia insuficiente"), "OPSIN no entiende el nombre de ChemUSON"
    mols = [referencia.leer(uno) for uno in (entrada, leidos[nuestro])]
    if None in mols:
        return "ambiguo", "RDKit no lee una de las dos estructuras"
    (caso, bien), (dicho, tambien) = (referencia.grafo(mol) for mol in mols)
    salida = identidad.comparar(caso, dicho)
    if salida["veredicto"] in identidad.IGUALES:
        if not (bien and tambien):
            return "ambiguo", "sin todas las letras no se puede comparar la estereoquímica"
        return "variante potencialmente válida", "OPSIN lee en él la misma estructura"
    if salida["veredicto"] == identidad.ESTEREO:
        cambios = salida["estereo"]
        if cambios["perdidas"] and not cambios["añadidas"] and not cambios["modificadas"]:
            return "nombre incompleto", "no dice toda la configuración" + (f" y avisa de que no dice {', '.join(omite)}" if omite else ", y no avisa")
    if salida["veredicto"] in (identidad.INCOMPLETA, identidad.FUERA):
        return "ambiguo", salida["detalle"]
    if omite:
        # Dice de otra molécula, pero ChemUSON avisa de lo que le falta: no es un nombre que se dé por bueno.
        return "nombre incompleto", f"avisa de que no dice {', '.join(omite)}; OPSIN lee {leidos[nuestro]}"
    return "estructuralmente incorrecto", f"OPSIN lee {leidos[nuestro]}: {salida['detalle']}"


def cola(sitio, resultados, opsin=None):
    """Escribe `nombres.csv` y devuelve el recuento."""
    referencia, filas = Referencia(), []
    for uno in resultados:
        visto = uno.get("chemuson")
        if visto:
            suyo = next((c["esperado"] for c in uno["comprobaciones"] if c["propiedad"] == "nombre_sistematico"), None)
            filas.append((uno["id"], uno["nombre"], visto["nombre_sistematico"], suyo, visto["elementos"],
                          visto["componentes"], uno["entrada"], visto.get("nombre_omite") or ()))
    leidos = con_opsin(opsin, [n for f in filas for n in (f[2], f[3])]) if opsin else None
    texto, cuenta = io.StringIO(), Counter()
    escribe = csv.writer(texto, lineterminator="\n").writerow
    escribe(["id", "compuesto", "categoria", "chemuson", "referencia", "opsin_lee_la_referencia", "detalle"])
    for ident, compuesto, nuestro, suyo, elementos, componentes, entrada, omite in filas:
        cual, detalle = categoria(nuestro, suyo, elementos, componentes, entrada, leidos, referencia, omite)
        cuenta[cual] += 1
        escribe([ident, compuesto, cual, nuestro, suyo, "" if leidos is None else suyo in leidos, detalle])
    sitio.escribir("nombres.csv", texto.getvalue())
    return dict(cuenta)
