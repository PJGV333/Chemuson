"""Pasar un catálogo por ChemUSON y decir en qué coincide, en qué no y qué no se sabe."""
import json
import math
import shutil
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import catalogo
import geometria
from programa import ChemUSON, Fallo, Referencia

CLASES = ("correcto", "incorrecto", "capacidad no implementada", "indeterminado", "referencia ausente",
          "entrada no válida", "error de ejecución", "timeout", "discrepancia pendiente de revisión humana")
# De peor a mejor, para resumir un caso en una palabra.
GRAVEDAD = ("error de ejecución", "timeout", "incorrecto", "entrada no válida",
            "discrepancia pendiente de revisión humana", "capacidad no implementada", "indeterminado",
            "correcto", "referencia ausente")
EXACTOS = ("formula", "carga", "atomos_pesados", "componentes", "inchi", "inchikey")
CERCANOS = ("masa_molar", "masa_monoisotopica")
ABSOLUTOS = {"longitudes_rms": 0.02, "angulos_rms": 3.0, "anillos_rms": 0.02, "fusionados_peor": 0.03}


def formula(texto):
    """La fórmula sin la carga ni los isótopos escritos aparte, para comparar entre programas."""
    return (texto or "").split("+")[0].split("-")[0].strip()


def comparar(caso, visto, rdkit):
    """Una comprobación por propiedad: `(propiedad, clase, visto, esperado, origen)`."""
    out = []
    for nombre in (*EXACTOS, *CERCANOS, "configuraciones", "centros_definidos", "nombre_sistematico"):
        dato, valor = catalogo.esperado(caso, nombre), visto.get(nombre)
        if nombre == "nombre_sistematico":
            # Dos nombres distintos pueden ser los dos buenos: nunca es un error por sí solo.
            clase = ("capacidad no implementada" if valor is None else "referencia ausente" if not dato
                     else "correcto" if valor == dato["valor"] else "discrepancia pendiente de revisión humana")
        elif not dato:
            clase = "referencia ausente"
        elif valor is None:
            clase = "indeterminado"
        elif nombre in CERCANOS:
            margen = max(caso["tolerancias"].get(nombre, 0),
                         caso["tolerancias"].get(nombre + "_relativa", 0) * abs(dato["valor"]))
            clase = "correcto" if math.isclose(valor, dato["valor"], abs_tol=margen) else "incorrecto"
        elif nombre == "formula":
            clase = "correcto" if formula(valor) == formula(dato["valor"]) else "incorrecto"
        else:
            clase = "correcto" if valor == dato["valor"] else "incorrecto"
        if clase == "incorrecto" and rdkit and rdkit.get(nombre) is not None:
            # Si RDKit tampoco coincide con la referencia, puede ser ella: lo mira una persona.
            igual = (formula(rdkit[nombre]) == formula(valor) if nombre == "formula" else
                     math.isclose(rdkit[nombre], valor, abs_tol=0.02) if nombre in CERCANOS else
                     rdkit[nombre] == valor)
            if igual:
                clase = "discrepancia pendiente de revisión humana"
        out.append({"propiedad": nombre, "clase": clase, "visto": valor,
                    "esperado": dato and dato["valor"], "origen": dato and dato["origen"]})
    return out


def letras(percibido):
    return {(tuple(sitio.get("chain") or ()) or (sitio["atom"], sitio.get("bond"))): sitio["configuration"]
            for sitio in percibido["possible_stereo"] if sitio["configuration"]}


def anillos(percibido):
    return [anillo["atoms"] for anillo in percibido["rings"]]


def grafo(doc):
    """Lo que un dibujo no puede cambiar: elementos, cargas, isótopos, hidrógenos y enlaces."""
    modelo = doc["model"]
    return (sorted((a["id"], a["element"], a.get("charge"), a.get("formal_charge"), a.get("isotope"),
                    a.get("explicit_h"), a.get("radical")) for a in modelo["atoms"]),
            sorted((*sorted((b["a1_id"], b["a2_id"])), b["order"], b.get("donor_atom_id")) for b in modelo["bonds"]))


def carbonos_iguales(uno, otro):
    """Como `grafo`, sin contar los hidrógenos que Clean 2D dibuje o quite para sostener una cuña."""
    def pesados(doc):
        atomos, enlaces = grafo(doc)
        quita = {a[0] for a in atomos if a[1] == "H"}
        return [a[:5] for a in atomos if a[0] not in quita], [e for e in enlaces if not quita & {e[0], e[1]}]
    return pesados(uno) == pesados(otro)


class Corrida:
    def __init__(self, cli, carpeta, semilla=1, geometrica=True, plazo=20.0, reintentos=1, laminas=1):
        self.cli, self.carpeta = ChemUSON(cli, plazo, reintentos), Path(carpeta)
        self.semilla, self.geometrica, self.laminas = semilla, geometrica, laminas
        self.referencia, self.cerrojo = Referencia(), threading.Lock()
        for sub in ("documentos", "laminas", "tmp"):
            (self.carpeta / sub).mkdir(parents=True, exist_ok=True)
        self.capacidades = self.cli.orden("capabilities")
        self.programa = catalogo.huella(Path(cli).read_bytes())
        self.codigo = catalogo.huella(b"".join(
            Path(__file__).with_name(f"{uno}.py").read_bytes()
            for uno in ("corrida", "geometria", "programa", "catalogo")))

    def clave(self, caso):
        """Lo que hace que un resultado siga valiendo: si cambia algo de esto, se repite."""
        return catalogo.huella([caso, self.programa, self.codigo, self.semilla, self.geometrica,
                                self.laminas, self.referencia.version])

    def correr(self, casos, hilos=2, avisar=lambda caso: None):
        """Corre lo que falte. Cada caso acabado se apunta en el acto: si se corta, se reanuda."""
        diario = self.carpeta / "resultados.jsonl"
        hechos = {}
        if diario.exists():
            for linea in diario.read_text(encoding="utf-8").splitlines():
                try:
                    uno = json.loads(linea)
                    hechos[uno["id"]] = uno
                except (ValueError, KeyError):
                    continue  # la última línea de una corrida cortada
        claves = {caso["id"]: self.clave(caso) for caso in casos}
        faltan = [caso for caso in casos if hechos.get(caso["id"], {}).get("clave") != claves[caso["id"]]]
        # Se reescribe lo que vale: sin líneas a medias y sin versiones viejas del mismo caso.
        quedan = [hechos[caso["id"]] for caso in casos if caso not in faltan]
        nuevo = diario.with_suffix(".nuevo")
        nuevo.write_text("".join(json.dumps(uno, ensure_ascii=False) + "\n" for uno in quedan), encoding="utf-8")
        nuevo.replace(diario)
        with diario.open("a", encoding="utf-8") as salida, ThreadPoolExecutor(hilos) as grupo:
            for resultado in grupo.map(self.uno, faltan):
                resultado["clave"] = claves[resultado["id"]]
                with self.cerrojo:
                    salida.write(json.dumps(resultado, ensure_ascii=False) + "\n")
                    salida.flush()
                quedan.append(resultado)
                avisar(resultado)
        orden = {caso["id"]: lugar for lugar, caso in enumerate(casos)}
        return sorted(quedan, key=lambda uno: orden[uno["id"]]), len(faltan)

    def uno(self, caso):
        resultado = {"id": caso["id"], "familia": caso["familia"], "nombre": caso["nombre_comun"],
                     "comprobaciones": [], "geometria": [], "tiempos_ms": {}, "memoria_kb": 0}
        trabajo = self.carpeta / "tmp" / caso["id"]
        trabajo.mkdir(parents=True, exist_ok=True)
        apunta = resultado["comprobaciones"].append
        try:
            self._mirar(caso, trabajo, resultado, apunta)
        except Fallo as fallo:
            apunta({"propiedad": "ejecución", "clase": fallo.clase, "visto": fallo.detalle, "esperado": None,
                    "origen": None})
        except Exception as error:  # noqa: BLE001 — un caso roto no para la corrida, y se cuenta
            apunta({"propiedad": "laboratorio", "clase": "error de ejecución",
                    "visto": f"{type(error).__name__}: {error}", "esperado": None, "origen": None})
        finally:
            shutil.rmtree(trabajo, ignore_errors=True)
        clases = [c["clase"] for c in resultado["comprobaciones"]] + [
            g["clase"] for g in resultado["geometria"]]
        resultado["clase"] = min(clases, key=GRAVEDAD.index) if clases else "indeterminado"
        return resultado

    def _orden(self, resultado, *args):
        salida = self.cli.orden(*args)
        tiempos = resultado["tiempos_ms"]
        tiempos[args[0]] = round(max(tiempos.get(args[0], 0), salida.pop("_ms")), 1)
        resultado["memoria_kb"] = max(resultado["memoria_kb"], salida.pop("_kb"))
        return salida

    def _mirar(self, caso, trabajo, resultado, apunta):
        tipo, valor = caso["entrada"]["tipo"], caso["entrada"]["valor"]
        documento = self.carpeta / "documentos" / f"{caso['id']}.cmsn"
        if tipo == "smiles":
            self._orden(resultado, "draw", "--smiles", valor, "--out", documento, "--force")
        else:
            shutil.copyfile(valor, documento)
        analisis = self._orden(resultado, "analyze", "--in", documento)
        percibido = self._orden(resultado, "perceive", "--in", documento)
        validez = self._orden(resultado, "validate", "--in", documento)
        resumen = analisis["summary"]
        visto = {"formula": analisis["formula"], "carga": analisis["charge"], "masa_molar": analisis["weight"],
                 "masa_monoisotopica": analisis["monoisotopic"], "componentes": len(analisis["components"]),
                 "atomos_pesados": resumen["descriptors"]["heavy_atoms"], "inchi": resumen["inchi"],
                 "inchikey": resumen["inchikey"], "mz": (analisis["ion"] or {}).get("mz")}
        propias = letras(percibido)
        visto["configuraciones"] = sorted(propias.values())
        visto["centros_definidos"] = sum(
            1 for sitio in percibido["possible_stereo"] if sitio["configuration"] and not sitio.get("chain")
            and sitio.get("bond") is None)
        try:
            visto["nombre_sistematico"] = self._orden(resultado, "name", "--in", documento)["name"]
        except Fallo as fallo:
            apunta({"propiedad": "nombre", "clase": fallo.clase, "visto": fallo.detalle, "esperado": None,
                    "origen": None})
        rdkit = self.referencia.mirar(valor) if tipo == "smiles" else None
        resultado["chemuson"], resultado["rdkit"] = visto, rdkit
        resultado["veredictos"] = sorted({s["verdict"] for s in percibido["possible_stereo"]})
        resultado["estereo_sin_cobertura"] = sorted({z["family"] for z in percibido["stereo_not_covered"]})
        for comprobacion in comparar(caso, visto, rdkit):
            apunta(comprobacion)
        apunta({"propiedad": "valencia", "clase": "correcto" if validez["valid"] else
                "discrepancia pendiente de revisión humana", "visto": validez["issues"], "esperado": [],
                "origen": None})
        apunta({"propiedad": "coherencia", "clase": "correcto" if analisis["coherence"]["agree"] else "incorrecto",
                "visto": analisis["coherence"], "esperado": None, "origen": None})
        self._exportar(caso, documento, trabajo, resultado, apunta, visto)
        doc = json.loads(documento.read_text(encoding="utf-8"))
        # La lámina la decide el sitio en el catálogo, para que una corrida reanudada dé las mismas.
        if self.geometrica and len(doc["model"]["atoms"]) > 2:
            self._geometria(caso, doc, percibido, trabajo, resultado)

    def _exportar(self, caso, documento, trabajo, resultado, apunta, visto):
        """Sacar a MOL y volver a leer con RDKit tiene que dar la misma especie; las imágenes, salir."""
        mol = trabajo / "ida.mol"
        perdidas = self._orden(resultado, "export", "--in", documento, "--out", mol, "--force")["losses"]
        vuelta = self.referencia.del_mol(mol.read_text(encoding="utf-8"))
        if vuelta and visto["inchikey"]:
            clase = "correcto" if vuelta["inchikey"] == visto["inchikey"] else (
                "discrepancia pendiente de revisión humana" if perdidas and perdidas["warning"] else "incorrecto")
            apunta({"propiedad": "ida y vuelta por MOL", "clase": clase, "visto": vuelta["inchikey"],
                    "esperado": visto["inchikey"], "origen": "rdkit"})
        for tipo in ("svg", "png"):
            dibujo = trabajo / f"dibujo.{tipo}"
            self._orden(resultado, "export", "--in", documento, "--out", dibujo, "--force")
            inicio = dibujo.read_bytes()[:200]
            bien = b"<svg" in inicio if tipo == "svg" else inicio.startswith(b"\x89PNG")
            apunta({"propiedad": f"imagen {tipo}", "clase": "correcto" if bien else "incorrecto",
                    "visto": bien, "esperado": True, "origen": None})

    def _geometria(self, caso, doc, percibido, trabajo, resultado):
        largo = doc["canvas"]["settings"].get("bond_length") or geometria.longitud(doc)
        ciclos, propias = anillos(percibido), letras(percibido)
        maneras = [m for m in caso.get("transformaciones", geometria.MANERAS) if m in geometria.MANERAS]
        # Cuál se dibuja sale del nombre del caso, no de cuántos se hayan corrido antes.
        dibujada = maneras[int(catalogo.huella(caso["id"]), 16) % len(maneras)] if maneras else None
        for manera in ("original", *maneras):
            fila = {"manera": manera}
            resultado["geometria"].append(fila)
            entrada = trabajo / f"{manera}.cmsn"
            try:
                fuerza, movido = 1.0, doc
                while manera != "original":
                    movido = geometria.deformar(doc, manera, f"{self.semilla}/{caso['id']}", fuerza)
                    entrada.write_text(json.dumps(movido), encoding="utf-8")
                    if letras(self._orden(resultado, "perceive", "--in", entrada)) == propias:
                        break
                    # Mover los átomos ha hecho que el dibujo diga otra configuración: eso no es
                    # una deformación, es otra molécula. Se prueba más suave, y si no, se dice.
                    fuerza /= 2
                    if fuerza < 0.1:
                        raise Fallo("indeterminado", "ninguna deformación de esta clase conserva lo que dice el dibujo")
                if manera == "original":
                    entrada.write_text(json.dumps(doc), encoding="utf-8")
                salida, otra = trabajo / f"{manera}-limpio.cmsn", trabajo / f"{manera}-otra.cmsn"
                hecho = self._orden(resultado, "clean2d", "--in", entrada, "--out", salida, "--force")
                limpio = json.loads(salida.read_text(encoding="utf-8"))
                self._orden(resultado, "clean2d", "--in", salida, "--out", otra, "--force")
                despues = self._orden(resultado, "perceive", "--in", salida)
                antes, medidas = (geometria.medir(uno, ciclos, largo) for uno in (movido, limpio))
                fila.update(
                    fuerza=fuerza if manera != "original" else None, antes=antes, despues=medidas,
                    grafo_intacto=grafo(doc) == grafo(limpio) or carbonos_iguales(doc, limpio),
                    configuracion_intacta=letras(despues) == propias,
                    proyecciones=hecho["projections_left_alone"],
                    segunda_pasada=geometria.movimiento(
                        limpio, json.loads(otra.read_text(encoding="utf-8")), largo))
                fila["empeora"] = [] if fila["proyecciones"] else [
                    nombre for nombre, valor in medidas.items()
                    if valor is not None and antes[nombre] is not None and (
                        valor < antes[nombre] - 0.05 and valor < 0.5 if nombre == "separacion_minima"
                        else valor > antes[nombre] + ABSOLUTOS.get(nombre, 0))]
                # Sólo la integridad química es un fallo. Las medidas se informan y no se juzgan.
                fila["clase"] = "correcto" if fila["grafo_intacto"] and fila["configuracion_intacta"] else "incorrecto"
                if self.laminas and manera == dibujada:
                    hoja = geometria.lamina([doc, movido, limpio], ["Original", f"Deformada ({manera})", "Clean 2D"])
                    fuente = trabajo / "lamina.cmsn"
                    fuente.write_text(json.dumps(hoja), encoding="utf-8")
                    for tipo in ("svg", "png"):
                        self._orden(resultado, "export", "--in", fuente, "--out",
                                    self.carpeta / "laminas" / f"{caso['id']}-{manera}.{tipo}", "--force")
            except Fallo as fallo:
                fila.update(clase=fallo.clase, detalle=fallo.detalle)
