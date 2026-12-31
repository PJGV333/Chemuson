#!/usr/bin/env python3
"""Laboratorio de validación molecular de ChemUSON (CMVL).

    cmvl.py comprobar CATALOGO
    cmvl.py correr CATALOGO --cli RUTA --salida CARPETA [--familia F] [--id ID] [--solo N]
                   [--semilla N] [--hilos N] [--plazo S] [--sin-geometria] [--sin-laminas]
    cmvl.py informe CARPETA

Todo se puede cortar y volver a lanzar con la misma orden: sólo corre lo que falta. No modifica
ChemUSON ni sus documentos, no usa la red y no pregunta a ningún modelo. Biblioteca estándar;
RDKit se usa si está.

Códigos de salida: 0 sin incorrectos ni errores; 1 los hay; 2 la orden o el catálogo están mal.
"""
import argparse
import csv
import json
import statistics
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import catalogo  # noqa: E402
import corrida  # noqa: E402

GRAVES = ("incorrecto", "error de ejecución", "timeout")


def comprobar(ruta):
    casos, problemas = catalogo.leer(ruta)
    for numero, nombre, malo in problemas:
        print(f"línea {numero} ({nombre}): {'; '.join(malo)}", file=sys.stderr)
    for ids in catalogo.duplicados(casos):
        print(f"la misma especie varias veces: {', '.join(ids)}", file=sys.stderr)
        problemas.append((0, ids[0], ["duplicado"]))
    return casos, problemas


def informe(carpeta, resultados):
    """El resumen en JSON y en texto, y las dos tablas CSV. Se rehace entero desde los resultados."""
    carpeta = Path(carpeta)
    casos = Counter(uno["clase"] for uno in resultados)
    propiedades = defaultdict(Counter)
    with (carpeta / "propiedades.csv").open("w", newline="", encoding="utf-8") as archivo:
        tabla = csv.writer(archivo)
        tabla.writerow(["id", "nombre", "propiedad", "clase", "visto", "esperado", "origen"])
        for uno in resultados:
            for c in uno["comprobaciones"]:
                propiedades[c["propiedad"]][c["clase"]] += 1
                tabla.writerow([uno["id"], uno["nombre"], c["propiedad"], c["clase"], c["visto"], c["esperado"],
                                c["origen"]])
    filas = [(uno, fila) for uno in resultados for fila in uno["geometria"]]
    medidas = sorted({nombre for _, fila in filas for nombre in fila.get("antes", {})})
    with (carpeta / "geometria.csv").open("w", newline="", encoding="utf-8") as archivo:
        tabla = csv.writer(archivo)
        tabla.writerow(["id", "nombre", "manera", "clase", "fuerza", "segunda_pasada", "empeora"] + [
            f"{nombre}_{cuando}" for nombre in medidas for cuando in ("antes", "despues")])
        for uno, fila in filas:
            tabla.writerow([uno["id"], uno["nombre"], fila["manera"], fila["clase"], fila.get("fuerza"),
                            fila.get("segunda_pasada"), " ".join(fila.get("empeora", []))] + [
                fila.get(cuando, {}).get(nombre) for nombre in medidas for cuando in ("antes", "despues")])
    maneras = {}
    for manera in dict.fromkeys(fila["manera"] for _, fila in filas):
        suyas = [fila for _, fila in filas if fila["manera"] == manera]
        medidos = [fila for fila in suyas if "despues" in fila]
        media = {}
        for nombre in medidas:
            pares = [(f["antes"][nombre], f["despues"][nombre]) for f in medidos if f["despues"][nombre] is not None
                     and f["antes"][nombre] is not None]
            if pares:
                media[nombre] = [round(statistics.fmean(p[k] for p in pares), 3) for k in (0, 1)]
        maneras[manera] = {"clases": Counter(f["clase"] for f in suyas), "medias_antes_y_despues": media,
                           "no_idempotentes": sum((f["segunda_pasada"] or 0) > 0.01 for f in medidos)}
    tiempos = defaultdict(list)
    for uno in resultados:
        for orden, ms in uno["tiempos_ms"].items():
            tiempos[orden].append(ms)
    resumen = {
        "casos": len(resultados), "clases": casos, "propiedades": propiedades, "geometria": maneras,
        "tiempos_ms": {orden: {"mediana": statistics.median(v), "maximo": max(v)} for orden, v in tiempos.items()},
        "memoria_kb_maxima": max((uno["memoria_kb"] for uno in resultados), default=0),
        "graves": [{"id": uno["id"], "nombre": uno["nombre"], **c} for uno in resultados
                   for c in [*uno["comprobaciones"], *uno["geometria"]] if c["clase"] in GRAVES],
        "por_revisar": [{"id": uno["id"], "nombre": uno["nombre"], **c} for uno in resultados
                        for c in uno["comprobaciones"]
                        if c["clase"] == "discrepancia pendiente de revisión humana"
                        and c["propiedad"] != "nombre_sistematico"],
    }
    (carpeta / "resumen.json").write_text(json.dumps(resumen, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    lineas = ["# Informe del CMVL", "", f"{len(resultados)} casos.", "", "| Clase del caso (la peor) | Casos |", "|---|--:|"]
    lineas += [f"| {clase} | {casos[clase]} |" for clase in corrida.CLASES if casos[clase]]
    lineas += ["", "| Propiedad | " + " | ".join(corrida.CLASES) + " |", "|---" * (len(corrida.CLASES) + 1) + "|"]
    lineas += [f"| {nombre} | " + " | ".join(str(cuenta[clase] or "") for clase in corrida.CLASES) + " |"
               for nombre, cuenta in propiedades.items()]
    lineas += ["", "| Deformación | clases | cruces | colisiones | separación mínima | no idempotentes |", "|---|---|---|---|---|--:|"]
    for manera, datos in maneras.items():
        ver = lambda nombre: " → ".join(map(str, datos["medias_antes_y_despues"].get(nombre, ["—"])))  # noqa: E731
        clases = ", ".join(f"{k}: {v}" for k, v in datos["clases"].items())
        lineas.append(f"| {manera} | {clases} | {ver('cruces')} | {ver('colisiones_atomos')} | "
                      f"{ver('separacion_minima')} | {datos['no_idempotentes']} |")
    lineas += ["", "Las medidas geométricas son hechos, no una nota de estética.", ""]
    (carpeta / "INFORME.md").write_text("\n".join(lineas), encoding="utf-8")
    return resumen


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
    uno.add_argument("--id")
    uno.add_argument("--solo", type=int)
    uno.add_argument("--semilla", type=int, default=1)
    uno.add_argument("--hilos", type=int, default=2)
    uno.add_argument("--plazo", type=float, default=20.0)
    uno.add_argument("--sin-geometria", action="store_true")
    uno.add_argument("--sin-laminas", action="store_true")
    uno = ordenes.add_parser("informe")
    uno.add_argument("carpeta")
    a = p.parse_args(argumentos)
    if a.orden == "informe":
        lineas = (Path(a.carpeta) / "resultados.jsonl").read_text(encoding="utf-8").splitlines()
        resumen = informe(a.carpeta, [json.loads(linea) for linea in lineas])
        print(json.dumps(resumen["clases"], ensure_ascii=False))
        return int(bool(resumen["graves"]))
    casos, problemas = comprobar(a.catalogo)
    if a.orden == "comprobar" or problemas:
        print(f"{len(casos)} casos válidos, {len(problemas)} problemas")
        return 2 if problemas else 0
    elegidos = [c for c in casos if a.familia in (None, c["familia"]) and a.id in (None, c["id"])][:a.solo]
    if not elegidos:
        print("ningún caso con ese filtro", file=sys.stderr)
        return 2
    inicio = time.time()
    try:
        prueba = corrida.Corrida(a.cli, a.salida, a.semilla, not a.sin_geometria, a.plazo, laminas=not a.sin_laminas)
    except (OSError, corrida.Fallo) as error:
        print(f"no se puede usar «{a.cli}»: {error}", file=sys.stderr)
        return 2
    resultados, corridos = prueba.correr(elegidos, max(1, min(a.hilos, 8)), lambda uno: print(
        uno["id"], uno["nombre"], "→", uno["clase"], file=sys.stderr))
    registro = {"fecha": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "segundos": round(time.time() - inicio, 1),
                "catalogo": Path(a.catalogo).name, "catalogo_huella": catalogo.huella(Path(a.catalogo).read_bytes()),
                "chemuson": prueba.capacidades["version"], "programa_huella": prueba.programa,
                "laboratorio_huella": prueba.codigo, "rdkit": prueba.referencia.version, "semilla": a.semilla,
                "casos": len(resultados), "corridos_ahora": corridos, "reanudados": len(resultados) - corridos}
    with (Path(a.salida) / "corridas.jsonl").open("a", encoding="utf-8") as archivo:
        archivo.write(json.dumps(registro, ensure_ascii=False) + "\n")
    resumen = informe(a.salida, resultados)
    print(json.dumps({**registro, "clases": resumen["clases"]}, ensure_ascii=False))
    return int(bool(resumen["graves"]))


if __name__ == "__main__":
    sys.exit(main())
