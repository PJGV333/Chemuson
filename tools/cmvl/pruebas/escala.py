#!/usr/bin/env python3
"""Cuánto le cuesta al laboratorio un catálogo grande, con una CLI que contesta al instante.

    escala.py CARPETA_VACIA [CASOS...]        por defecto 100 500 1000 10000

No mide química ni a ChemUSON: mide el catálogo, las claves, el diario, la reanudación y el informe.
"""
import json
import resource
import sys
import time
from pathlib import Path

from comun import caso, documento

import carpeta
import catalogo
import cmvl
import corrida


def rapido(self, caso):
    """Un resultado del tamaño de los de verdad, sin lanzar procesos."""
    trabajo = self.sitio.nueva_temporal()
    archivos = []
    for sub, tipo, texto in (("documentos", "cmsn", DOCUMENTO), ("laminas", "svg", "<svg>" + " " * 20000)):
        (trabajo / "x").write_text(texto)
        archivos.append(self.sitio.guardar(trabajo / "x", sub, f"{carpeta.nombre_interno(caso['id'])}.{tipo}"))
    self.sitio.borrar(trabajo)
    return {"id": caso["id"], "familia": caso["familia"], "nombre": caso["nombre_comun"], "clave": self.clave(caso),
            "entrada": caso["entrada"]["valor"], "clase": "correcto", "archivos": archivos, "tiempos_ms": {"draw": 1.0},
            "memoria_kb": 1, "etapas": [], "chemuson": {}, "geometria": [
                {"manera": m, "clase": "correcto", "detalle": "", "idempotente_quimica": True, "segunda_pasada": 0.0,
                 "etapas": [{"etapa": e, "clase": "correcto", "veredicto": "x", "nivel": "directa", "detalle": ""}
                            for e in ("deformada", "primera limpieza", "segunda limpieza")],
                 **{cuando: MEDIDAS for cuando in ("antes", "despues", "segunda")}} for m in "abcdefghi"],
            "comprobaciones": [{"propiedad": p, "clase": "correcto", "visto": "x" * 40, "esperado": "x" * 40, "origen": "dado"}
                               for p in corrida.propiedades.TABLA]}


DOCUMENTO = json.dumps(documento())
MEDIDAS = dict.fromkeys(("longitudes_rms", "angulos_rms", "cruces", "colisiones_atomos", "colisiones_rotulos_aprox",
                         "separacion_minima", "enlaces_montados", "anillos_rms", "fusionados_peor"), 0.125)


def medir(raiz, cuantos):
    raiz.mkdir()
    cli, archivo = raiz / "cli", raiz / "c.jsonl"
    cli.write_text("#!/bin/sh\necho '{\"ok\":true,\"result\":{\"version\":\"x\"}}'\n")
    cli.chmod(0o755)
    archivo.write_text("".join(json.dumps(caso(id=f"E-{n:06}", referencias={**caso()["referencias"], "inchi": {
        "valor": f"I{n}", "origen": "dado"}})) + "\n" for n in range(cuantos)))
    tiempos = {}

    def tramo(nombre, que):
        inicio = time.perf_counter()
        valor = que()
        tiempos[nombre] = round(time.perf_counter() - inicio, 2)
        return valor
    casos, problemas = tramo("leer el catálogo", lambda: catalogo.leer(archivo))
    assert not problemas and not catalogo.duplicados(casos)
    orden = ["correr", str(archivo), "--cli", str(cli), "--salida", str(raiz / "salida"), "--hilos", "4"]
    mitad = tramo("primera mitad", lambda: cmvl.main([*orden, "--solo", str(cuantos // 2)]))
    diario = raiz / "salida" / "resultados.jsonl"
    with diario.open("r+b") as d:
        d.truncate(diario.stat().st_size - 100)  # como si se hubiera cortado escribiendo
    todo = tramo("el resto", lambda: cmvl.main(orden))
    nada = tramo("reanudar sin nada que hacer", lambda: cmvl.main(orden))
    assert (mitad, todo, nada) == (0, 0, 0)
    corridas = [json.loads(l) for l in (raiz / "salida" / "corridas.jsonl").read_text().splitlines()]
    assert [c["corridos_ahora"] for c in corridas] == [cuantos // 2, cuantos - cuantos // 2 + 1, 0], corridas
    assert corridas[-1]["en_el_informe"] == cuantos
    return {"casos": cuantos, "segundos": tiempos, "diario_mb": round(diario.stat().st_size / 1e6, 1),
            "disco_mb": round(sum(r.stat().st_size for r in (raiz / "salida").rglob("*") if r.is_file()) / 1e6, 1),
            "memoria_pico_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024),
            "restos_en_tmp": len(list((raiz / "salida" / "tmp").iterdir()))}


if __name__ == "__main__":
    corrida.Corrida.uno = rapido
    callado, sys.stderr = sys.stderr, open("/dev/null", "w")
    raiz = Path(sys.argv[1])
    raiz.mkdir(parents=True, exist_ok=True)
    salidas = []
    for cuantos in map(int, sys.argv[2:] or (100, 500, 1000, 10000)):
        from contextlib import redirect_stdout
        with redirect_stdout(sys.stderr):
            una = medir(raiz / str(cuantos), cuantos)
        print(json.dumps(una, ensure_ascii=False), flush=True)
