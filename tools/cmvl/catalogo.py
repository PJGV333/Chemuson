"""El esquema de una molécula de referencia, versión 2, y su comprobación. Sólo biblioteca estándar.

La 2 añade tres datos, exige ids que valgan como nombre en cualquier sistema y que un m/z diga de qué
especie es. Los catálogos de la 1 se siguen leyendo."""
import hashlib
import json
from pathlib import Path

import carpeta

VERSION = 2
LEE = (1, 2)

# De dónde puede venir un dato, de más a menos valor como prueba. Una propuesta de un modelo
# generativo se puede guardar, pero **nunca** sirve de resultado esperado.
ORIGENES = {
    "verificado": 4,      # alguien lo comprobó a mano contra la literatura; lleva «quien» y «cita»
    "independiente": 3,   # otro programa o publicación que no es ChemUSON ni RDKit; lleva «cita»
    "pubchem": 3,         # calculado o depositado en PubChem; lleva «cid»
    "dado": 2,            # lo dijo quien añadió el caso, sin fuente
    "rdkit": 1,           # RDKit es también el motor de ChemUSON: no es independiente de él
    "chemuson": 0,        # lo que dijo ChemUSON: sólo sirve para ver cambios
    "modelo": -1,         # propuesto por un modelo generativo
}
ESPERABLE = 2  # origen mínimo para juzgar con él

ESTADOS = ("sin validar", "validado", "en revisión", "retirado")
DATOS = {
    "smiles": str, "smiles_isomerico": str, "inchi": str, "inchikey": str, "formula": str,
    "nombre_sistematico": str, "carga": int, "masa_molar": float, "masa_monoisotopica": float,
    "especie_ionica": str, "mz": float, "analisis_elemental": dict, "atomos_pesados": int,
    "enlaces": int, "componentes": int, "centros_definidos": int, "centros_sin_definir": int,
    "dobles_definidos": int, "configuraciones": list, "grupos_funcionales": list,
    "sistemas_de_anillos": list, "formula_empirica": str, "atomos_totales": int, "distribucion_isotopica": list,
}
CAMPOS = {"esquema", "id", "familia", "subfamilia", "nombre_comun", "entrada", "referencias", "tolerancias",
          "transformaciones", "candidatos_en_pubchem", "estado", "notas"}
TIPOS = ("smiles", "cmsn")


def errores(caso):
    """Todo lo que está mal en un registro; vacío si está bien."""
    malo = []
    if not isinstance(caso, dict):
        return ["no es un objeto"]
    if caso.get("esquema") not in LEE:
        malo.append(f"esquema {caso.get('esquema')!r}: este laboratorio lee {LEE}")
    for campo in ("id", "familia", "subfamilia", "nombre_comun"):
        if not isinstance(caso.get(campo), str) or not caso[campo].strip():
            malo.append(f"falta «{campo}»")
    if isinstance(caso.get("id"), str) and caso["id"].strip() and not carpeta.id_valido(caso["id"]):
        malo.append(f"id {caso['id']!r}: sólo letras sin acento, cifras, «-» y «_», hasta 64, y sin nombres reservados")
    malo += [f"campo desconocido «{campo}»" for campo in caso if campo not in CAMPOS]
    entrada = caso.get("entrada")
    if not isinstance(entrada, dict) or entrada.get("tipo") not in TIPOS or not entrada.get("valor"):
        malo.append("«entrada» lleva un tipo (smiles o cmsn) y un valor")
    elif not isinstance(entrada["valor"], str) or any(ord(c) < 32 for c in entrada["valor"]):
        malo.append("el valor de «entrada» es un texto de una línea")
    if caso.get("estado") not in ESTADOS:
        malo.append(f"estado {caso.get('estado')!r}")
    if not isinstance(caso.get("referencias") or {}, dict) or not isinstance(caso.get("tolerancias") or {}, dict):
        return [*malo, "«referencias» y «tolerancias» son objetos"]
    if caso.get("esquema") == 2 and "mz" in (caso.get("referencias") or {}) and "especie_ionica" not in caso["referencias"]:
        malo.append("«mz» sin «especie_ionica»: no dice de qué especie es")
    for nombre, dato in (caso.get("referencias") or {}).items():
        if nombre not in DATOS:
            malo.append(f"referencia desconocida «{nombre}»")
            continue
        if not isinstance(dato, dict) or "valor" not in dato or dato.get("origen") not in ORIGENES:
            malo.append(f"«{nombre}» necesita valor y un origen de {', '.join(ORIGENES)}")
            continue
        tipo = (int, float) if DATOS[nombre] is float else DATOS[nombre]
        if not isinstance(dato["valor"], tipo) or isinstance(dato["valor"], bool):
            malo.append(f"«{nombre}» no es {DATOS[nombre].__name__}")
        if dato["origen"] == "pubchem" and not dato.get("cid"):
            malo.append(f"«{nombre}» viene de PubChem sin CID")
        if dato["origen"] in ("verificado", "independiente") and not dato.get("cita"):
            malo.append(f"«{nombre}» dice ser {dato['origen']} sin cita")
    for nombre, cuanto in (caso.get("tolerancias") or {}).items():
        if not isinstance(cuanto, (int, float)) or cuanto < 0:
            malo.append(f"tolerancia «{nombre}» no es un número positivo")
    return malo


def leer(ruta):
    """Los casos válidos y los problemas del archivo: `(casos, problemas)`."""
    casos, problemas, ids = [], [], {}
    for numero, linea in enumerate(Path(ruta).read_text(encoding="utf-8").split("\n"), 1):
        if not linea.strip():
            continue
        try:
            caso = json.loads(linea)
        except ValueError as error:
            problemas.append((numero, None, [f"no es JSON: {error}"]))
            continue
        malo = errores(caso)
        nombre = caso.get("id") if isinstance(caso, dict) else None
        # Sin distinguir mayúsculas: en Windows y en macOS serían el mismo archivo.
        clave = nombre.lower() if isinstance(nombre, str) else None
        if clave in ids:
            malo.append(f"id repetido, ya estaba en la línea {ids[clave]}")
        if malo:
            problemas.append((numero, nombre, malo))
        else:
            ids[clave] = numero
            casos.append(caso)
    return casos, problemas


def esperado(caso, nombre):
    """La referencia que sirve para juzgar, o `None`. La de un modelo generativo no sirve nunca."""
    dato = (caso.get("referencias") or {}).get(nombre)
    return dato if dato and ORIGENES[dato["origen"]] >= ESPERABLE else None


def identidad(caso):
    """Lo que hace que dos registros sean la misma especie. Lleva estereoquímica, isótopos y carga:
    dos estereoisómeros no son un duplicado. `None` si no se puede saber."""
    inchi, smiles = (esperado(caso, nombre) for nombre in ("inchi", "smiles_isomerico"))
    if not inchi:
        return None
    # El InChI estándar pierde algún estereoisómero (atropoisómeros) y tautómeros: se mira
    # también el SMILES.
    return inchi["valor"], smiles["valor"] if smiles else None


def duplicados(casos):
    vistos = {}
    for caso in casos:
        clave = identidad(caso)
        if clave:
            vistos.setdefault(clave, []).append(caso["id"])
    return [ids for ids in vistos.values() if len(ids) > 1]


def huella(algo):
    datos = algo if isinstance(algo, bytes) else json.dumps(algo, sort_keys=True, ensure_ascii=False).encode()
    return hashlib.sha256(datos).hexdigest()[:16]
