"""Pasar un catálogo por ChemUSON y decir en qué coincide, en qué no y qué no se sabe."""
import json
import math
import shutil
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path

import carpeta
import catalogo
import geometria
import identidad
import propiedades
from programa import ARCHIVO, MEMORIA, ChemUSON, Fallo, Referencia, reponer_ctrl_c
from propiedades import CLASES, GRAVEDAD, REVISAR  # noqa: F401 — las usa cmvl.py

ABSOLUTOS = {"longitudes_rms": 0.02, "angulos_rms": 3.0, "anillos_rms": 0.02, "fusionados_peor": 0.03}
MODULOS = ("carpeta", "catalogo", "corrida", "geometria", "identidad", "masas", "programa", "propiedades")  # nomenclatura no juzga casos
# Lo que cambia cómo se archiva un caso, pero no lo que se mide ni con qué se juzga.
ADMINISTRATIVOS = ("familia", "subfamilia", "nombre_comun", "notas", "estado", "candidatos_en_pubchem")
# Callarse por una de estas razones es decirlo; callarse por cualquier otra es haber perdido el dato.
JUSTIFICADOS = {"insufficient-geometry": "indeterminado", "incomplete": "indeterminado", "unsupported": "indeterminado",
                "budget-exhausted": "presupuesto agotado"}


def sitios(percibido):
    """`{sitio: letra}`, con el sitio dicho por sus átomos."""
    return {(tuple(s.get("chain") or ()) or (s["atom"], s.get("bond"))): s["configuration"]
            for s in percibido["possible_stereo"] if s["configuration"]}


def anillos(percibido):
    return [anillo["atoms"] for anillo in percibido["rings"]]


def grafo_de(doc, percibido=None):
    return identidad.de_documento(doc, percibido and identidad.situar_enlaces(percibido, doc))


def juicio(salida):
    """La clase que corresponde a una comparación entre dos momentos del mismo documento."""
    veredicto = salida["veredicto"]
    if veredicto in identidad.IGUALES:
        return "correcto"
    return "incorrecto" if veredicto in (identidad.DISTINTA, identidad.ESTEREO) else "indeterminado"


def comparar(caso, visto, rdkit, neutra=None):
    """Una comprobación por propiedad del esquema, se pueda juzgar o no. Lo que no se compara, se dice."""
    out = []
    for nombre, (como, *_, observacion) in propiedades.TABLA.items():
        if como in ("constitucion", "estereo"):
            continue  # las pone `contra_la_referencia`, que necesita los dos grafos
        dato, valor, nota = catalogo.esperado(caso, nombre), visto.get(nombre), ""
        esperado = dato and dato["valor"]
        if como == "nombre":
            clase = ("capacidad no implementada" if valor is None else "referencia ausente" if not dato
                     else "correcto" if valor == esperado else REVISAR)
        elif not dato:
            propuesto = (caso.get("referencias") or {}).get(nombre)
            clase, nota = "referencia ausente", f"hay uno, de origen «{propuesto['origen']}»: no sirve para juzgar" if propuesto else ""
        elif como == "condicion":
            clase, nota = "no evaluado", observacion
        elif como == "ausente":
            clase, nota = "capacidad no implementada", observacion
        elif como == "mz":
            clase, nota = propiedades.juzgar_mz(caso, esperado, valor, neutra)
        elif valor is None:
            clase = "indeterminado"
        else:
            bien = propiedades.igual(nombre, valor, esperado, caso)
            clase = ("referencia no fiable" if bien is None else "incorrecto" if not bien
                     else "coincidencia parcial" if como == "letras" else "correcto")
            if como == "letras":
                nota = "sólo se compara qué letras hay, no dónde están"
            if clase == "incorrecto" and como in ("conjunto", "revisable"):
                clase = REVISAR
        if clase == "incorrecto" and rdkit and rdkit.get(nombre) is not None and como != "mz":
            # Si RDKit tampoco coincide con la referencia, puede ser ella: lo mira una persona.
            if propiedades.igual(nombre, rdkit[nombre], valor, {**caso, "tolerancias": {}}):
                clase, nota = REVISAR, "RDKit dice lo mismo que ChemUSON"
        out.append({"propiedad": nombre, "clase": clase, "visto": valor, "esperado": esperado,
                    "origen": dato and dato["origen"], **({"nota": nota} if nota else {})})
    return out


def contra_la_referencia(caso, doc, percibido, referencia):
    """La estructura de la referencia contra la del documento, átomo a átomo y sitio a sitio, sin fiarse de
    ninguna numeración. La configuración es la que escribió la referencia; las letras se las pone RDKit."""
    def fila(nombre, clase, visto=None, nota=""):
        dato = catalogo.esperado(caso, nombre)
        return {"propiedad": nombre, "clase": clase, "visto": visto, "esperado": dato and dato["valor"],
                "origen": dato and dato["origen"], **({"nota": nota} if nota else {})}

    out = []
    for nombre in ("smiles", "smiles_isomerico"):
        dato = catalogo.esperado(caso, nombre)
        if not dato:
            out.append(fila(nombre, "referencia ausente"))
            continue
        if not referencia.version:
            out.append(fila(nombre, "no evaluado", nota="hace falta RDKit para leer la referencia"))
            continue
        mol = referencia.leer(dato["valor"])
        if mol is None:
            out.append(fila(nombre, "referencia no fiable", nota="RDKit no lee este SMILES"))
            continue
        suyo, completa = referencia.grafo(mol)
        nuestro = identidad.para_referencia(grafo_de(doc, percibido))
        constitucion = ""
        if nombre == "smiles":
            suyo.letras, nuestro.letras = {}, {}
            if not any(datos[2] for datos in suyo.atomos.values()) and any(datos[2] for datos in nuestro.atomos.values()):
                # Un SMILES de conectividad no dice isótopos. Que falten no los niega; los juzga el isomérico.
                nuestro = identidad.sin_isotopos(nuestro)
                constitucion = "sólo la constitución: la referencia no dice isótopos"
        ejes = {d for d in nuestro.letras if d[0] == "eje"}
        for donde in ejes:  # RDKit no pone letra a los ejes: ni acierto ni fallo
            del nuestro.letras[donde]
        salida = identidad.comparar(suyo, nuestro)
        clase, nota = juicio(salida), salida["detalle"] or constitucion
        if nombre == "smiles_isomerico":
            clase, nota = _estereo(salida, clase, nota, percibido, suyo, nuestro, completa, ejes)
        out.append(fila(nombre, clase, {"veredicto": salida["veredicto"], "nivel": salida["nivel"],
                                        "estereo": salida["estereo"]}, nota))
    return out


def _estereo(salida, clase, nota, percibido, suyo, nuestro, completa, ejes):
    if not completa:
        return "indeterminado", "RDKit agotó su límite al poner las letras de la referencia"
    if salida["veredicto"] == identidad.ESTEREO:
        cambios = salida["estereo"]
        nota = f"{nota}: {len(cambios['perdidas'])} perdidas, {len(cambios['añadidas'])} añadidas, " \
               f"{len(cambios['modificadas'])} modificadas"
        if cambios["perdidas"] and not cambios["añadidas"] and not cambios["modificadas"]:
            # Callar diciendo por qué no es lo mismo que haberla perdido.
            callados = {s["verdict"] for s in percibido["possible_stereo"]
                        if not s["configuration"] and s["verdict"] != "not-stereogenic"}
            if callados and callados <= set(JUSTIFICADOS):
                peor = "presupuesto agotado" if "budget-exhausted" in callados else "indeterminado"
                return peor, f"{nota}; ChemUSON dice por qué calla: {', '.join(sorted(callados))}"
        return clase, nota
    if clase == "correcto" and ejes:
        return "coincidencia parcial", "hay ejes con letra, y RDKit no los etiqueta"
    return clase, nota


class Corrida:
    """Se usa con `with`: mientras está abierta, la carpeta es suya."""

    def __init__(self, cli, salida, semilla=1, geometrica=True, plazo=20.0, reintentos=1, laminas=1, base="."):
        self.cli, self.sitio, self.base = ChemUSON(cli, plazo, reintentos), carpeta.Carpeta(salida), Path(base)
        self.semilla, self.geometrica, self.laminas = semilla, bool(geometrica), int(laminas)
        self.referencia = Referencia()
        self.capacidades = self.cli.orden("capabilities")
        self.programa = carpeta.huella_archivo(self.cli.ruta)[:16]
        self.codigo = catalogo.huella(b"".join(
            Path(__file__).with_name(f"{uno}.py").read_bytes() for uno in MODULOS))
        self.condiciones = {
            "programa": self.programa, "laboratorio": self.codigo, "rdkit": self.referencia.version,
            "semilla": semilla, "geometrica": self.geometrica, "laminas": self.laminas, "plazo": plazo,
            "reintentos": reintentos, "memoria": MEMORIA, "archivo": ARCHIVO, "limpieza": "clean",
            "politica": "covalente"}

    def __enter__(self):
        self.sitio.__enter__()
        try:
            self.diario = carpeta.Diario(self.sitio.raiz / "resultados.jsonl")
        except BaseException:
            self.sitio.__exit__()
            raise
        return self

    def __exit__(self, *fallo):
        self.cli.cerrar()
        self.sitio.__exit__(*fallo)

    def huellas(self, caso):
        """Lo que hace que un resultado siga valiendo, por partes, para poder decir qué cambió."""
        entrada = caso["entrada"]
        contenido = entrada["valor"]
        if entrada["tipo"] == "cmsn":
            try:
                contenido = carpeta.huella_archivo(carpeta.entrada_segura(entrada["valor"], self.base))
            except (carpeta.Insegura, OSError) as error:
                contenido = f"no se puede leer: {error}"
        juzga = {nombre: [dato["valor"], dato["origen"]] for nombre, dato in (caso.get("referencias") or {}).items()}
        resto = {k: v for k, v in caso.items() if k not in (*ADMINISTRATIVOS, "entrada", "referencias")}
        return {"entrada": catalogo.huella([entrada["tipo"], contenido]), "referencias": catalogo.huella(juzga),
                "caso": catalogo.huella(resto), "condiciones": catalogo.huella(self.condiciones)}

    def clave(self, caso):
        return catalogo.huella(self.huellas(caso))

    def vigente(self, caso, clave=None):
        """El resultado que se puede reutilizar, o `None`. Han de seguir en su sitio también sus archivos."""
        if self.diario.clave(caso["id"]) != (clave or self.clave(caso)):
            return None
        uno = self.diario.leer(caso["id"])
        # Un fallo del equipo no es un resultado: se vuelve a intentar.
        if uno is None or uno["clase"] in ("timeout", "error de ejecución"):
            return None
        return uno if all(self.sitio.sigue_igual(datos) for datos in uno["archivos"]) else None

    def correr(self, casos, hilos=2, avisar=lambda uno: None):
        """Corre lo que falte y devuelve `(corridos, reanudados)`. Cada caso acabado se apunta en el acto.
        No toca los resultados de los casos que no se le den."""
        faltan = [caso for caso in casos if self.vigente(caso) is None]
        cola, grupo, vivos = iter(faltan), ThreadPoolExecutor(hilos), {}
        try:
            while True:
                while len(vivos) < 2 * hilos and (caso := next(cola, None)) is not None:
                    vivos[grupo.submit(self.uno, caso)] = caso
                if not vivos:
                    break
                reponer_ctrl_c()
                hechos, _ = wait(vivos, timeout=0.5, return_when=FIRST_COMPLETED)
                for hecho in hechos:
                    del vivos[hecho]
                    resultado = hecho.result()
                    self.diario.anadir(resultado)
                    avisar(resultado)
        except (KeyboardInterrupt, Exception):
            self.cli.cerrar()
            grupo.shutdown(wait=True, cancel_futures=True)
            raise
        grupo.shutdown()
        return len(faltan), len(casos) - len(faltan)

    def resultados(self, casos):
        """Los vigentes de estos casos, de uno en uno y en el orden del catálogo."""
        for caso in casos:
            if caso["id"] in self.diario and self.diario.clave(caso["id"]) == self.clave(caso):
                uno = self.diario.leer(caso["id"])
                if uno is not None:
                    yield {**uno, "familia": caso["familia"], "nombre": caso["nombre_comun"]}

    def uno(self, caso):
        resultado = {"id": caso["id"], "familia": caso["familia"], "nombre": caso["nombre_comun"],
                     "entrada": caso["entrada"]["valor"], "huellas": self.huellas(caso), "clave": self.clave(caso), "comprobaciones": [], "etapas": [],
                     "geometria": [], "archivos": [], "tiempos_ms": {}, "memoria_kb": 0}
        apunta = resultado["comprobaciones"].append
        trabajo = self.sitio.nueva_temporal()
        try:
            self._mirar(caso, trabajo, resultado, apunta)
        except Fallo as fallo:
            apunta({"propiedad": "ejecución", "clase": fallo.clase, "visto": fallo.detalle, "esperado": None,
                    "origen": None})
        except carpeta.Insegura as error:
            apunta({"propiedad": "entrada", "clase": "entrada no válida", "visto": str(error), "esperado": None,
                    "origen": None})
        except Exception as error:  # noqa: BLE001 — un caso roto no para la corrida, y se cuenta
            apunta({"propiedad": "laboratorio", "clase": "error de ejecución",
                    "visto": f"{type(error).__name__}: {error}", "esperado": None, "origen": None})
        finally:
            self.sitio.borrar(trabajo)
        resultado["clase"] = clase_del_caso(resultado)
        return resultado

    def _orden(self, resultado, *args):
        salida = self.cli.orden(*args)
        tiempos = resultado["tiempos_ms"]
        tiempos[args[0]] = round(max(tiempos.get(args[0], 0), salida.pop("_ms")), 1)
        resultado["memoria_kb"] = max(resultado["memoria_kb"], salida.pop("_kb"))
        return salida

    def _percibir(self, resultado, ruta):
        """Un documento leído por el laboratorio, lo que ChemUSON percibe en él y su grafo con letras."""
        doc = json.loads(Path(ruta).read_text(encoding="utf-8"))
        percibido = self._orden(resultado, "perceive", "--in", ruta)
        return doc, percibido, grafo_de(doc, percibido)

    def _guardar(self, resultado, hecho, sub, nombre):
        resultado["archivos"].append(self.sitio.guardar(hecho, sub, nombre))

    def _mirar(self, caso, trabajo, resultado, apunta):
        tipo, valor = caso["entrada"]["tipo"], caso["entrada"]["valor"]
        nombre = carpeta.nombre_interno(caso["id"])
        documento = trabajo / "original.cmsn"
        if tipo == "smiles":
            self._orden(resultado, "draw", "--smiles", valor, "--out", documento, "--force")
        else:
            # Se trabaja siempre con una copia: el original sólo se lee.
            shutil.copyfile(carpeta.entrada_segura(valor, self.base), documento)
        analisis = self._orden(resultado, "analyze", "--in", documento)
        doc, percibido, original = self._percibir(resultado, documento)
        validez = self._orden(resultado, "validate", "--in", documento)
        visto = extraer(doc, analisis, percibido)
        try:
            dicho = self._orden(resultado, "name", "--in", documento)
            visto["nombre_sistematico"], visto["nombre_omite"] = dicho["name"], dicho.get("omits")
        except Fallo as fallo:
            apunta({"propiedad": "nombre", "clase": fallo.clase, "visto": fallo.detalle, "esperado": None,
                    "origen": None})
        rdkit = self.referencia.mirar(valor) if tipo == "smiles" else None
        resultado["chemuson"], resultado["rdkit"] = visto, rdkit
        resultado["veredictos"] = sorted({s["verdict"] for s in percibido["possible_stereo"]})
        resultado["estereo_sin_cobertura"] = sorted({z["family"] for z in percibido["stereo_not_covered"]})
        neutra = catalogo.esperado(caso, "masa_monoisotopica")
        carga = catalogo.esperado(caso, "carga")
        for comprobacion in comparar(caso, visto, rdkit, neutra["valor"] if neutra and carga and not carga["valor"] else None):
            apunta(comprobacion)
        for comprobacion in contra_la_referencia(caso, doc, percibido, self.referencia):
            apunta(comprobacion)
        for comprobacion in propias(visto, validez, analisis, caso, self.referencia):
            apunta(comprobacion)
        self._ida_y_vuelta(documento, original, trabajo, resultado, apunta, visto)
        # La lámina la decide el nombre del caso, para que una corrida reanudada dé las mismas.
        if self.geometrica and len(doc["model"]["atoms"]) > 2:
            self._geometria(caso, doc, percibido, original, trabajo, resultado, nombre)
        self._guardar(resultado, documento, "documentos", f"{nombre}.cmsn")

    def _etapa(self, resultado, nombre, original, ruta, esperadas=None):
        """Lo que queda de la molécula en un momento del camino, contra la de partida."""
        doc, percibido, grafo = self._percibir(resultado, ruta)
        salida = identidad.comparar(original, grafo)
        fila = {"etapa": nombre, "clase": juicio(salida), **salida}
        if esperadas is not None and fila["clase"] == "correcto" and sitios(percibido) != esperadas:
            # La molécula es la misma, pero cada átomo es quien era: su letra no puede irse a otro.
            fila.update(clase="incorrecto", detalle="las letras han cambiado de átomo")
        return doc, percibido, fila

    def _ida_y_vuelta(self, documento, original, trabajo, resultado, apunta, visto):
        """Guardar y reabrir, pasar por SMILES, y sacar a MOL y leerlo con RDKit."""
        otra = trabajo / "guardado.cmsn"
        self._orden(resultado, "export", "--in", documento, "--out", otra, "--force")
        resultado["etapas"].append(self._etapa(resultado, "guardar y reabrir", original, otra)[2])
        texto, vuelta = trabajo / "ida.smi", trabajo / "vuelta.cmsn"
        perdidas = self._orden(resultado, "export", "--in", documento, "--out", texto, "--force")["losses"]
        escrito = texto.read_text(encoding="utf-8").split()
        if escrito:
            fila = {"etapa": "exportar a SMILES y reimportar"}
            try:
                self._orden(resultado, "draw", "--smiles", escrito[0], "--out", vuelta, "--force")
                fila = self._etapa(resultado, fila["etapa"], original, vuelta)[2]
                if fila["clase"] == "incorrecto" and perdidas and perdidas["warning"]:
                    fila.update(clase=REVISAR, detalle=f"{fila['detalle']}; se avisó: {perdidas['warning']}")
            except Fallo as fallo:
                fila.update(clase=fallo.clase, detalle=fallo.detalle)
            resultado["etapas"].append(fila)
        mol = trabajo / "ida.mol"
        perdidas = self._orden(resultado, "export", "--in", documento, "--out", mol, "--force")["losses"]
        leido = self.referencia.del_mol(mol.read_text(encoding="utf-8"))
        if leido and visto["inchikey"]:
            clase = "correcto" if leido["inchikey"] == visto["inchikey"] else (
                REVISAR if perdidas and perdidas["warning"] else "incorrecto")
            apunta({"propiedad": "ida y vuelta por MOL", "clase": clase, "visto": leido["inchikey"],
                    "esperado": visto["inchikey"], "origen": "rdkit"})
        else:
            apunta({"propiedad": "ida y vuelta por MOL", "clase": "no evaluado", "visto": None, "esperado": None,
                    "origen": None, "nota": "sin RDKit o sin InChIKey"})
        for tipo in ("svg", "png"):
            dibujo = trabajo / f"dibujo.{tipo}"
            self._orden(resultado, "export", "--in", documento, "--out", dibujo, "--force")
            with dibujo.open("rb") as archivo:
                inicio = archivo.read(200)
            bien = b"<svg" in inicio if tipo == "svg" else inicio.startswith(b"\x89PNG")
            apunta({"propiedad": f"imagen {tipo}", "clase": "correcto" if bien else "incorrecto",
                    "visto": bien, "esperado": True, "origen": None})

    def _geometria(self, caso, doc, percibido, original, trabajo, resultado, nombre):
        largo = doc["canvas"]["settings"].get("bond_length") or geometria.longitud(doc)
        ciclos, propias_ = anillos(percibido), sitios(percibido)
        maneras = [m for m in caso.get("transformaciones", geometria.MANERAS) if m in geometria.MANERAS]
        # Cuál se dibuja sale del nombre del caso, no de cuántos se hayan corrido antes.
        dibujada = maneras[int(catalogo.huella(caso["id"]), 16) % len(maneras)] if maneras else None
        for manera in ("original", *maneras):
            fila = {"manera": manera, "etapas": []}
            resultado["geometria"].append(fila)
            entrada = trabajo / f"{manera}.cmsn"
            try:
                fuerza, movido = 1.0, doc
                while True:
                    if manera != "original":
                        movido = geometria.deformar(doc, manera, f"{self.semilla}/{caso['id']}", fuerza)
                    entrada.write_text(json.dumps(movido), encoding="utf-8")
                    etapa = self._etapa(resultado, "deformada", original, entrada, propias_)[2]
                    if manera == "original" or etapa["clase"] == "correcto":
                        break
                    # Mover los átomos ha hecho que el dibujo diga otra configuración: eso no es
                    # una deformación, es otra molécula. Se prueba más suave, y si no, se dice.
                    fuerza /= 2
                    if fuerza < 0.1:
                        raise Fallo("indeterminado", "ninguna deformación de esta clase conserva lo que dice el dibujo")
                fila["etapas"].append(etapa)
                primera, segunda = trabajo / f"{manera}-limpio.cmsn", trabajo / f"{manera}-limpio-otra.cmsn"
                hecho = self._orden(resultado, "clean2d", "--in", entrada, "--out", primera, "--force")
                limpio, _, una = self._etapa(resultado, "primera limpieza", original, primera, propias_)
                self._orden(resultado, "clean2d", "--in", primera, "--out", segunda, "--force")
                otra, _, dos = self._etapa(resultado, "segunda limpieza", original, segunda, propias_)
                fila["etapas"] += [una, dos]
                antes, medidas, finales = (geometria.medir(uno, ciclos, largo) for uno in (movido, limpio, otra))
                fila.update(
                    fuerza=fuerza if manera != "original" else None, antes=antes, despues=medidas, segunda=finales,
                    proyecciones=hecho["projections_left_alone"],
                    idempotente_quimica=una["clase"] == dos["clase"] == "correcto",
                    segunda_pasada=geometria.movimiento(limpio, otra, largo))
                fila["empeora"] = [] if fila["proyecciones"] else [
                    cual for cual, valor in medidas.items()
                    if valor is not None and antes[cual] is not None and (
                        valor < antes[cual] - 0.05 and valor < 0.5 if cual == "separacion_minima"
                        else valor > antes[cual] + ABSOLUTOS.get(cual, 0))]
                # Sólo la integridad química es un fallo. Las medidas se informan y no se juzgan.
                fila["clase"] = min((e["clase"] for e in fila["etapas"]), key=GRAVEDAD.index)
                fila["detalle"] = "; ".join(f"{e['etapa']}: {e['detalle']}" for e in fila["etapas"] if e["clase"] != "correcto")
                if self.laminas and (manera == dibujada or fila["clase"] != "correcto"):
                    hoja = geometria.lamina([doc, movido, limpio, otra], [
                        "Original", f"Deformada ({manera})", "Primera limpieza", "Segunda limpieza"])
                    fuente = trabajo / "lamina.cmsn"
                    fuente.write_text(json.dumps(hoja), encoding="utf-8")
                    for tipo in ("svg", "png"):
                        dibujo = trabajo / f"lamina.{tipo}"
                        self._orden(resultado, "export", "--in", fuente, "--out", dibujo, "--force")
                        self._guardar(resultado, dibujo, "laminas", f"{nombre}-{manera}.{tipo}")
            except Fallo as fallo:
                fila.update(clase=fallo.clase, detalle=fallo.detalle)


def extraer(doc, analisis, percibido):
    """Todo lo que ChemUSON dice de la molécula y el esquema admite."""
    resumen, atomos = analisis["summary"], {a["id"]: a for a in doc["model"]["atoms"]}
    lugares = percibido["possible_stereo"]
    cuenta = resumen.get("composition")
    de_atomo = [s for s in lugares if s.get("bond") is None and not s.get("chain")]
    return {
        "formula": analisis["formula"], "carga": analisis["charge"], "masa_molar": analisis["weight"],
        "masa_monoisotopica": analisis["monoisotopic"], "componentes": len(analisis["components"] or []) or None,
        "atomos_pesados": resumen["descriptors"]["heavy_atoms"], "inchi": resumen["inchi"],
        "inchikey": resumen["inchikey"], "mz": (analisis["ion"] or {}).get("mz"),
        "atomos_totales": sum(cuenta.values()) if cuenta else None,
        "enlaces": sum(1 for b in doc["model"]["bonds"] if b.get("style") != "interaction"
                       and "H" not in (atomos[b["a1_id"]]["element"], atomos[b["a2_id"]]["element"])),
        "analisis_elemental": {c["element"]: c["percent"] for c in analisis.get("composition") or []} or None,
        "distribucion_isotopica": [[p["mz"], p["percent"]] for p in resumen.get("peaks") or []] or None,
        "grupos_funcionales": sorted(g["kind"] for g in percibido.get("functional_groups", [])),
        "sistemas_de_anillos": sorted(s["rings"] for s in percibido.get("ring_systems", [])),
        "configuraciones": sorted(s["configuration"] for s in lugares if s["configuration"]),
        "centros_definidos": sum(bool(s["configuration"]) for s in de_atomo),
        "centros_sin_definir": sum(not s["configuration"] and s["verdict"] != "not-stereogenic" for s in de_atomo),
        "dobles_definidos": sum(bool(s["configuration"]) for s in lugares if s.get("bond") is not None),
        "elementos": sorted(cuenta or {}), "ion": analisis["ion"], "nombre_sistematico": None}


def propias(visto, validez, analisis, caso, referencia):
    """Lo que tiene que cuadrar consigo mismo, haya referencia o no."""
    def fila(nombre, clase, ve, espera=None, nota=""):
        return {"propiedad": nombre, "clase": clase, "visto": ve, "esperado": espera, "origen": None,
                **({"nota": nota} if nota else {})}

    yield fila("valencia", "correcto" if validez["valid"] else REVISAR, validez["issues"], [])
    cuadra = analisis["coherence"]["agree"]
    yield fila("coherencia", {True: "correcto", False: "incorrecto"}.get(cuadra, "indeterminado"), analisis["coherence"])
    partes = visto["analisis_elemental"]
    suma = math.fsum(partes.values()) if partes else None
    yield fila("suma de porcentajes", "no evaluado" if suma is None else
               "correcto" if abs(suma - 100) < 1e-6 else "incorrecto", suma, 100.0)
    # m/z si y sólo si hay carga.
    con_carga = bool(visto["carga"])
    yield fila("m/z sólo con carga", "indeterminado" if visto["carga"] is None else
               "correcto" if con_carga == (visto["mz"] is not None) or visto["masa_monoisotopica"] is None
               else "incorrecto", visto["mz"], None)
    # Las referencias, entre ellas.
    smiles, inchi = catalogo.esperado(caso, "smiles_isomerico"), catalogo.esperado(caso, "inchi")
    suya = referencia.mirar(smiles["valor"]) if smiles and inchi else None
    if suya and suya["inchi"]:
        yield fila("referencias coherentes", "correcto" if suya["inchi"] == inchi["valor"] else
                   "discrepancia entre referencias", suya["inchi"], inchi["valor"],
                   "el SMILES isomérico y el InChI de la referencia, entre sí")
    else:
        yield fila("referencias coherentes", "no evaluado", None)


def clase_del_caso(resultado, nombres=True):
    """La peor de las suyas; con `nombres=False`, sin contar la nomenclatura, que tiene su propia cola. Que las letras sólo se comparen en montón no rebaja un caso cuya
    configuración se demostró sitio a sitio."""
    filas = resultado["comprobaciones"]
    sitio_a_sitio = any(c["propiedad"] == "smiles_isomerico" and c["clase"] == "correcto" for c in filas)
    clases = [c["clase"] for c in filas if (nombres or c["propiedad"] != "nombre_sistematico") and not (
        sitio_a_sitio and c["propiedad"] == "configuraciones" and c["clase"] == "coincidencia parcial")]
    clases += [c["clase"] for c in (*resultado["etapas"], *resultado["geometria"])]
    return min(clases, key=GRAVEDAD.index) if clases else "indeterminado"
