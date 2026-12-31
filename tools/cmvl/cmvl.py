#!/usr/bin/env python3
"""Laboratorio de validación molecular de ChemUSON (CMVL).

    cmvl.py comprobar CATALOGO
    cmvl.py correr CATALOGO --cli RUTA --salida CARPETA [--familia F] [--id ID]... [--solo N]
                   [--semilla N] [--hilos N] [--plazo S] [--sin-geometria] [--sin-laminas]
    cmvl.py informe CARPETA
    cmvl.py nombres CARPETA [--opsin JAR]
    cmvl.py compactar CARPETA

Todo se puede cortar y volver a lanzar con la misma orden: sólo corre lo que falta. Sólo escribe en
su carpeta de salida, que tiene que ser nueva, estar vacía o ser suya. No modifica ChemUSON ni sus
documentos, no usa la red y no pregunta a ningún modelo. Biblioteca estándar; RDKit se usa si está.

Códigos de salida: 0 nada incorrecto ni roto en lo que se pudo comprobar, que no es lo mismo que
química correcta; 1 hay algo; 2 la orden, el catálogo o la carpeta están mal; 130 se canceló.
"""
import argparse
import csv
import io
import json
import signal
import statistics
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import carpeta  # noqa: E402
import catalogo  # noqa: E402
import corrida  # noqa: E402
import nomenclatura  # noqa: E402
import propiedades  # noqa: E402

GRAVES = ("incorrecto", "error de ejecución", "timeout")
ESTADO = "estado.json"


def comprobar(ruta):
    casos, problemas = catalogo.leer(ruta)
    for numero, nombre, malo in problemas:
        print(f"línea {numero} ({nombre}): {'; '.join(malo)}", file=sys.stderr)
    for ids in catalogo.duplicados(casos):
        print(f"la misma especie varias veces: {', '.join(ids)}", file=sys.stderr)
        problemas.append((0, ids[0], ["duplicado"]))
    return casos, problemas


class Tabla:
    """Un CSV que se escribe según llega y que sólo aparece entero."""

    def __init__(self, sitio, nombre, columnas):
        self.sitio, self.nombre, self.texto = sitio, nombre, io.StringIO()
        self.fila = csv.writer(self.texto, lineterminator="\n").writerow
        self.fila(columnas)

    def cerrar(self):
        self.sitio.escribir(self.nombre, self.texto.getvalue())


def _media(cuentas, nombre, valores):
    if None not in valores:
        suma = cuentas.setdefault(nombre, [0, *[0.0] * len(valores)])
        suma[0] += 1
        for lugar, valor in enumerate(valores, 1):
            suma[lugar] += valor


def informe(sitio, resultados, estado):
    """El resumen en JSON y en texto, y las tablas. Se rehace entero, leyendo los resultados de uno en uno."""
    aparte = Counter()
    casos, clases, etapas, familias = Counter(), defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)
    maneras, tiempos, graves, revisar, sin_nombre = {}, defaultdict(list), [], [], []
    memoria, vistos = 0, set()
    medidas = ("longitudes_rms", "angulos_rms", "cruces", "colisiones_atomos", "colisiones_rotulos_aprox",
               "separacion_minima", "enlaces_montados", "anillos_rms", "fusionados_peor")
    momentos = ("antes", "despues", "segunda")
    por_propiedad = Tabla(sitio, "propiedades.csv", ["id", "nombre", "propiedad", "clase", "visto", "esperado",
                                                     "origen", "nota"])
    por_etapa = Tabla(sitio, "etapas.csv", ["id", "nombre", "camino", "etapa", "clase", "veredicto", "nivel",
                                            "detalle"])
    por_manera = Tabla(sitio, "geometria.csv", [
        "id", "nombre", "manera", "clase", "fuerza", "idempotente_quimica", "segunda_pasada", "empeora",
        *(f"{nombre}_{cuando}" for nombre in medidas for cuando in momentos)])
    for uno in resultados:
        ident = {"id": uno["id"], "nombre": uno["nombre"]}
        vistos.add(uno["id"])
        casos[uno["clase"]] += 1
        aparte[corrida.clase_del_caso(uno, nombres=False)] += 1
        familias[uno["familia"]][uno["clase"]] += 1
        memoria = max(memoria, uno["memoria_kb"])
        for orden, ms in uno["tiempos_ms"].items():
            tiempos[orden].append(ms)
        for c in uno["comprobaciones"]:
            clases[c["propiedad"]][c["clase"]] += 1
            por_propiedad.fila([*ident.values(), c["propiedad"], c["clase"], c["visto"], c["esperado"], c["origen"],
                                c.get("nota", "")])
            if c["clase"] in GRAVES:
                graves.append({**ident, **c})
            elif c["clase"] in (propiedades.REVISAR, "discrepancia entre referencias", "referencia no fiable"):
                if c["propiedad"] != "nombre_sistematico":
                    revisar.append({**ident, **c})
            if c["propiedad"] == "nombre_sistematico" and c["clase"] == "capacidad no implementada":
                sin_nombre.append({**ident, "clase_del_caso": uno["clase"]})
        caminos = [("documento", uno["etapas"]), *((f["manera"], f["etapas"]) for f in uno["geometria"])]
        for camino, suyas in caminos:
            for e in suyas:
                etapas[e["etapa"]][e["clase"]] += 1
                por_etapa.fila([*ident.values(), camino, e["etapa"], e["clase"], e.get("veredicto"), e.get("nivel"),
                                e["detalle"]])
                if camino == "documento" and e["clase"] in GRAVES + (propiedades.REVISAR,):
                    (graves if e["clase"] in GRAVES else revisar).append({**ident, "propiedad": e["etapa"], **e})
        for f in uno["geometria"]:
            suya = maneras.setdefault(f["manera"], {"clases": Counter(), "medias": {}, "no_idempotentes_quimica": 0,
                                                    "se_mueven_en_la_segunda": 0})
            suya["clases"][f["clase"]] += 1
            por_manera.fila([*ident.values(), f["manera"], f["clase"], f.get("fuerza"), f.get("idempotente_quimica"),
                             f.get("segunda_pasada"), " ".join(f.get("empeora", [])),
                             *(f.get(cuando, {}).get(nombre) for nombre in medidas for cuando in momentos)])
            if "despues" in f:
                suya["no_idempotentes_quimica"] += not f["idempotente_quimica"]
                suya["se_mueven_en_la_segunda"] += (f["segunda_pasada"] or 0) > 0.01
                for nombre in medidas:
                    _media(suya["medias"], nombre, [f[cuando][nombre] for cuando in momentos])
            if f["clase"] in GRAVES:
                graves.append({**ident, "propiedad": "Clean 2D", "manera": f["manera"], "clase": f["clase"],
                               "detalle": f["detalle"]})
    for tabla in (por_propiedad, por_etapa, por_manera):
        tabla.cerrar()
    for suya in maneras.values():
        suya["medias"] = {nombre: dict(zip(momentos, (round(v / n, 3) for v in valores)))
                          for nombre, (n, *valores) in suya["medias"].items()}
    matriz = propiedades.matriz([{"comprobaciones": [{"propiedad": p, "clase": c} for p, cuenta in clases.items()
                                                     for c, n in cuenta.items() for _ in range(n)]}])
    cobertura = Tabla(sitio, "cobertura.csv", list(matriz[0]))
    for fila in matriz:
        cobertura.fila(fila.values())
    cobertura.cerrar()
    faltan = [ident for ident in estado["claves"] if ident not in vistos]
    resumen = {
        "catalogo": estado["catalogo"], "casos_del_catalogo": len(estado["claves"]), "casos": sum(casos.values()),
        "sin_resultado_vigente": len(faltan), "sin_resultado_vigente_ids": faltan[:200],
        "clases": casos, "clases_sin_nomenclatura": aparte, "familias": familias, "propiedades": clases, "etapas": etapas, "geometria": maneras,
        "tiempos_ms": {orden: {"mediana": statistics.median(v), "maximo": max(v)} for orden, v in tiempos.items()},
        "memoria_kb_maxima": memoria, "sin_nombre": sin_nombre, "graves": graves, "por_revisar": revisar}
    sitio.escribir("resumen.json", json.dumps(resumen, ensure_ascii=False, indent=1) + "\n")
    sitio.escribir("INFORME.md", _en_texto(resumen, matriz))
    return resumen


def _en_texto(resumen, matriz):
    def tabla(titulo, filas):
        usadas = [c for c in propiedades.CLASES if any(cuenta[c] for cuenta in filas.values())]
        return ["", f"| {titulo} | " + " | ".join(usadas) + " |", "|---" + "|--:" * len(usadas) + "|",
                *(f"| {nombre} | " + " | ".join(str(cuenta[c] or "") for c in usadas) + " |"
                  for nombre, cuenta in filas.items())]

    lineas = ["# Informe del CMVL", "", f"{resumen['casos']} de {resumen['casos_del_catalogo']} casos del catálogo con "
              f"resultado vigente. Los {resumen['sin_resultado_vigente']} que faltan no se cuentan en nada.", "",
              "| Clase del caso (la peor) | Con el nombre | Sin contar el nombre |", "|---|--:|--:|",
              *(f"| {c} | {resumen['clases'][c]} | {resumen['clases_sin_nomenclatura'][c]} |"
                for c in propiedades.CLASES if resumen["clases"][c] or resumen["clases_sin_nomenclatura"][c])]
    lineas += ["", "## Propiedades", *tabla("Propiedad", resumen["propiedades"]), "",
               "## Cobertura", "", "| Dato del esquema | lo da la CLI | se compara | tolerancia | con referencia | juzgados | nota |",
               "|---|---|---|--:|--:|--:|---|"]
    lineas += [f"| {f['propiedad']} | {f['de_donde'] or 'no'} | {f['como'] if f['se_compara'] else 'no'} | "
               f"{'' if f['tolerancia'] is None else f['tolerancia']} | {f['con_referencia']} | {f['juzgadas']} | "
               f"{f['observacion']} |" for f in matriz]
    lineas += ["", "## Identidad en cada etapa", *tabla("Etapa", resumen["etapas"]), "", "## Familias",
               *tabla("Familia", resumen["familias"]), "", "## Clean 2D", "",
               "| Deformación | clases | cruces | colisiones | separación mínima | cambian la química | se mueven en la 2.ª |",
               "|---|---|---|---|---|--:|--:|"]
    for manera, datos in resumen["geometria"].items():
        ver = lambda nombre: " → ".join(map(str, datos["medias"].get(nombre, {"": "—"}).values()))  # noqa: E731
        clases = ", ".join(f"{k}: {v}" for k, v in datos["clases"].items())
        lineas.append(f"| {manera} | {clases} | {ver('cruces')} | {ver('colisiones_atomos')} | "
                      f"{ver('separacion_minima')} | {datos['no_idempotentes_quimica']} | "
                      f"{datos['se_mueven_en_la_segunda']} |")
    return "\n".join([*lineas, "", "Las medidas geométricas son hechos, no una nota de estética.", ""])


def abrir(ruta):
    """Una carpeta que ya hizo el laboratorio, para leerla."""
    if not (Path(ruta) / carpeta.MARCA).is_file():
        raise carpeta.Insegura(f"«{ruta}» no es una carpeta del laboratorio")
    return carpeta.Carpeta(ruta)


def vigentes(diario, estado):
    """Los resultados que corresponden a la última orden: ni los caducados ni los de otro catálogo."""
    for ident, clave in estado["claves"].items():
        if ident in diario and diario.clave(ident) == clave and (uno := diario.leer(ident)):
            yield uno


def leer_carpeta(sitio):
    try:
        estado = json.loads((sitio.raiz / ESTADO).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raise carpeta.Insegura(f"«{sitio.raiz}» no tiene un {ESTADO} que se pueda leer: lanza otra vez la corrida") from None
    return carpeta.Diario(sitio.raiz / "resultados.jsonl"), estado


def correr(a):
    casos, problemas = comprobar(a.catalogo)
    if problemas:
        print(f"{len(casos)} casos válidos, {len(problemas)} problemas")
        return 2
    elegidos = [c for c in casos if a.familia in (None, c["familia"]) and (not a.id or c["id"] in a.id)][:a.solo]
    if not elegidos:
        print("ningún caso con ese filtro", file=sys.stderr)
        return 2
    inicio = time.time()
    try:
        prueba = corrida.Corrida(a.cli, a.salida, a.semilla, not a.sin_geometria, a.plazo,
                                 laminas=not a.sin_laminas, base=Path(a.catalogo).resolve().parent)
    except (OSError, corrida.Fallo) as error:
        print(f"no se puede usar «{a.cli}»: {error}", file=sys.stderr)
        return 2
    with prueba:
        estado = {"catalogo": Path(a.catalogo).name, "condiciones": prueba.condiciones,
                  "claves": {c["id"]: prueba.clave(c) for c in casos}}
        prueba.sitio.escribir(ESTADO, json.dumps(estado, ensure_ascii=False, indent=1) + "\n")
        cancelada = False
        antes = set(prueba.diario.sitios)
        try:
            corridos, reanudados = prueba.correr(elegidos, max(1, min(a.hilos, 8)), lambda uno: print(
                uno["id"], uno["nombre"], "→", uno["clase"], file=sys.stderr))
        except KeyboardInterrupt:
            cancelada, corridos, reanudados = True, None, None
        resumen = informe(prueba.sitio, prueba.resultados(casos), estado)
        registro = {
            "fecha": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "segundos": round(time.time() - inicio, 1),
            "cancelada": cancelada, "catalogo": estado["catalogo"],
            "catalogo_huella": catalogo.huella(Path(a.catalogo).read_bytes()),
            "chemuson": prueba.capacidades["version"], **prueba.condiciones, "pedidos": len(elegidos),
            "corridos_ahora": corridos, "reanudados": reanudados, "en_el_informe": resumen["casos"],
            "guardados_de_antes": len(antes), "lineas_danadas": prueba.diario.danadas}
        with (prueba.sitio.raiz / "corridas.jsonl").open("a", encoding="utf-8") as archivo:
            archivo.write(json.dumps(registro, ensure_ascii=False) + "\n")
    print(json.dumps({**registro, "clases": resumen["clases"],
                      "clases_sin_nomenclatura": resumen["clases_sin_nomenclatura"]}, ensure_ascii=False))
    return 130 if cancelada else int(bool(resumen["graves"]))


def main(argumentos=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ordenes = p.add_subparsers(dest="orden", required=True)
    uno = ordenes.add_parser("comprobar")
    uno.add_argument("catalogo")
    uno = ordenes.add_parser("correr")
    uno.add_argument("catalogo")
    uno.add_argument("--cli", required=True)
    uno.add_argument("--salida", required=True)
    uno.add_argument("--familia")
    uno.add_argument("--id", action="append")
    uno.add_argument("--solo", type=int)
    uno.add_argument("--semilla", type=int, default=1)
    uno.add_argument("--hilos", type=int, default=2)
    uno.add_argument("--plazo", type=float, default=20.0)
    uno.add_argument("--sin-geometria", action="store_true")
    uno.add_argument("--sin-laminas", action="store_true")
    for nombre in ("informe", "compactar", "nombres"):
        uno = ordenes.add_parser(nombre)
        uno.add_argument("carpeta")
    uno.add_argument("--opsin", help="un opsin-cli.jar, para leer los nombres con otro programa")
    a = p.parse_args(argumentos)
    # Un `kill` corriente tiene que dejar las cosas tan en orden como un Ctrl-C.
    antes = signal.signal(signal.SIGTERM, signal.default_int_handler)
    try:
        if a.orden == "comprobar":
            casos, problemas = comprobar(a.catalogo)
            print(f"{len(casos)} casos válidos, {len(problemas)} problemas")
            return 2 if problemas else 0
        if a.orden == "correr":
            return correr(a)
        with abrir(a.carpeta) as sitio:
            diario, estado = leer_carpeta(sitio)
            if a.orden == "compactar":
                print(json.dumps({"quitadas": diario.compactar()}))
                return 0
            if a.orden == "nombres":
                print(json.dumps(nomenclatura.cola(sitio, vigentes(diario, estado), a.opsin), ensure_ascii=False))
                return 0
            resumen = informe(sitio, vigentes(diario, estado), estado)
            print(json.dumps(resumen["clases"], ensure_ascii=False))
            return int(bool(resumen["graves"]))
    except carpeta.Insegura as error:
        print(error, file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("cancelado", file=sys.stderr)
        return 130
    finally:
        signal.signal(signal.SIGTERM, antes)


if __name__ == "__main__":
    sys.exit(main())
