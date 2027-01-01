"""Qué se compara, de dónde sale y cómo. De esta tabla salen la comparación y la matriz de cobertura:
un dato que el esquema admite y aquí no está hace fallar las pruebas."""
import math

import masas

CLASES = ("correcto", "coincidencia parcial", "incorrecto", "capacidad no implementada", "indeterminado",
          "referencia ausente", "referencia no fiable", "discrepancia entre referencias", "no evaluado",
          "entrada no válida", "error de ejecución", "timeout", "presupuesto agotado",
          "discrepancia pendiente de revisión humana")
# De peor a mejor, para resumir un caso en una palabra. Lo que no se evaluó nunca queda por encima
# de un acierto.
GRAVEDAD = ("error de ejecución", "timeout", "incorrecto", "entrada no válida", "discrepancia entre referencias",
            "discrepancia pendiente de revisión humana", "referencia no fiable", "presupuesto agotado",
            "capacidad no implementada", "indeterminado", "coincidencia parcial", "correcto", "no evaluado",
            "referencia ausente")
REVISAR = "discrepancia pendiente de revisión humana"

# nombre: (cómo se compara, de dónde lo da ChemUSON, tolerancia de fábrica, observación)
TABLA = {
    "formula": ("formula", "analyze.formula", None, "sin orden ni carga escrita: elementos y cantidades"),
    "formula_empirica": ("ausente", None, None, "la CLI no la da"),
    "carga": ("exacto", "analyze.charge", None, ""),
    "atomos_pesados": ("exacto", "analyze.summary.descriptors.heavy_atoms", None, ""),
    "atomos_totales": ("exacto", "analyze.summary.composition", None, "con los hidrógenos"),
    "enlaces": ("exacto", "documento", None, "entre átomos pesados, sin interacciones"),
    "componentes": ("exacto", "analyze.components", None, ""),
    "inchi": ("exacto", "analyze.summary.inchi", None, "lo hace la biblioteca InChI dentro de RDKit"),
    "inchikey": ("exacto", "analyze.summary.inchikey", None, "lo mismo"),
    "masa_molar": ("cercano", "analyze.weight", 0.02, "g/mol"),
    "masa_monoisotopica": ("cercano", "analyze.monoisotopic", 0.0005, "u"),
    "especie_ionica": ("condicion", None, None, "dice de qué especie es el m/z; no se compara por sí sola"),
    "mz": ("mz", "analyze.ion.mz", 0.001, "sólo del ion dibujado; los aductos no los calcula la CLI"),
    "analisis_elemental": ("porcentajes", "analyze.composition", 0.05, "% en masa, sin redondear"),
    "distribucion_isotopica": ("picos", "analyze.summary.peaks", 0.5, "[m/z o masa, % del mayor]; tolerancia en %"),
    "grupos_funcionales": ("conjunto", "perceive.functional_groups", None, "un catálogo distinto no es un error"),
    "sistemas_de_anillos": ("conjunto", "perceive.ring_systems", None, "anillos que tiene cada sistema"),
    "centros_definidos": ("exacto", "perceive.possible_stereo", None, ""),
    "centros_sin_definir": ("revisable", "perceive.possible_stereo", None, "PubChem y el CPE no cuentan igual"),
    "dobles_definidos": ("exacto", "perceive.possible_stereo", None, ""),
    "configuraciones": ("letras", "perceive.possible_stereo", None, "sólo el conjunto de letras: parcial"),
    "smiles": ("constitucion", "documento", None, "por correspondencia de grafos, no por el texto"),
    "smiles_isomerico": ("estereo", "documento y perceive", None, "sitio a sitio, con una sola correspondencia"),
    "nombre_sistematico": ("nombre", "name.name", None, "dos nombres distintos pueden ser buenos"),
}


def elementos(texto):
    """`{elemento: cuántos}` de una fórmula sin paréntesis, o `None`."""
    import re
    limpio = re.sub(r"[ ^]\d*[+\-−]$|[+\-−]\d*$", "", (texto or "").strip())
    cuenta, hasta = {}, 0
    for uno in re.finditer(r"([A-Z][a-z]?)(\d*\.?\d*)", limpio):
        # «CuSO4.5H2O» puede ser O4.5 o un hidrato: aquí no se adivina.
        if uno.start() != hasta or ("." in uno[2] and uno.end() != len(limpio)):
            return None
        cuenta[uno[1]] = cuenta.get(uno[1], 0) + float(uno[2] or 1)
        hasta = uno.end()
    return cuenta if cuenta and hasta == len(limpio) else None


def tolerancia(caso, nombre, valor=0.0):
    suyas = caso.get("tolerancias") or {}
    relativa = suyas.get(nombre + "_relativa", 0) * abs(valor)
    return max(suyas.get(nombre, TABLA[nombre][2] or 0), relativa)


def igual(nombre, visto, esperado, caso):
    """`True`, `False` o `None` si no se puede comparar."""
    como = TABLA[nombre][0]
    if como == "formula":
        a, b = elementos(visto), elementos(esperado)
        return None if a is None or b is None else a == b
    if como in ("cercano", "mz"):
        return math.isclose(visto, esperado, rel_tol=0, abs_tol=tolerancia(caso, nombre, esperado))
    if como == "porcentajes":
        cuanto = tolerancia(caso, nombre)
        return set(visto) == set(esperado) and all(abs(visto[e] - esperado[e]) <= cuanto for e in esperado)
    if como == "picos":
        cuanto = tolerancia(caso, nombre)
        return all(any(abs(m - n) <= 0.01 and abs(p - q) <= cuanto for n, q in visto) for m, p in esperado)
    if como in ("conjunto", "letras"):
        return sorted(map(str, visto)) == sorted(map(str, esperado))
    return visto == esperado


def juzgar_mz(caso, esperado, visto, neutra):
    """`(clase, nota)`. Sin decir de qué especie es, un m/z esperado no prueba nada."""
    especie = (caso["referencias"].get("especie_ionica") or {}).get("valor")
    if especie is None:
        return "referencia no fiable", "no dice de qué especie es: falta «especie_ionica»"
    if especie == "dibujada":
        if visto is None:
            return "incorrecto", "se espera un m/z y ChemUSON no ve carga en lo dibujado"
        return ("correcto" if igual("mz", visto, esperado, caso) else "incorrecto"), ""
    if masas.leer(especie) is None:
        return "referencia no fiable", f"«{especie}» no se entiende o su carga no cuadra"
    if neutra is None:
        return "capacidad no implementada", "la CLI no calcula aductos, y falta la masa neutra para revisar la referencia"
    propio = masas.mz(neutra, especie)
    if not igual("mz", propio, esperado, caso):
        return "referencia no fiable", f"para {especie} la cuenta del laboratorio da {propio:.5f}"
    return "capacidad no implementada", f"la CLI no calcula aductos; la referencia de {especie} sí cuadra"


def matriz(resultados=()):
    """Una fila por propiedad del esquema, con lo que pasó en los resultados que se le den."""
    cuentas = {}
    for uno in resultados:
        for c in uno["comprobaciones"]:
            cuentas.setdefault(c["propiedad"], {}).setdefault(c["clase"], 0)
            cuentas[c["propiedad"]][c["clase"]] += 1
    filas = []
    for nombre, (como, donde, cuanto, nota) in TABLA.items():
        suyas = cuentas.get(nombre, {})
        juzgadas = sum(n for clase, n in suyas.items() if clase in (
            "correcto", "coincidencia parcial", "incorrecto", REVISAR, "discrepancia entre referencias"))
        filas.append({
            "propiedad": nombre, "en_el_esquema": True, "la_da_chemuson": donde is not None, "de_donde": donde or "",
            "se_compara": como not in ("ausente", "condicion"), "como": como, "tolerancia": cuanto,
            "con_referencia": sum(suyas.values()) - suyas.get("referencia ausente", 0), "juzgadas": juzgadas,
            "resultado": "; ".join(f"{k}: {v}" for k, v in sorted(suyas.items())), "observacion": nota})
    return filas
