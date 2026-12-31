#!/usr/bin/env python3
"""Añade a los casos de un catálogo lo que sale de su fórmula y su carga con tablas publicadas.

    derivar.py CATALOGO SALIDA [ID...]

Análisis elemental, átomos totales, distribución isotópica, y m/z si la especie tiene carga. La cuenta es
de aquí: no usa ChemUSON ni RDKit. Un caso con isótopos marcados se deja como está, porque su fórmula de
PubChem no dice cuáles. Lo que no está en las tablas de abajo no se deriva.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import masas  # noqa: E402
import propiedades  # noqa: E402

CITA = "derivado de la fórmula de PubChem con pesos atómicos convencionales y composición isotópica de CIAAW, y masas de AME2020"
PESOS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "P": 30.973762, "S": 32.06, "Cl": 35.45, "Na": 22.98976928,
         "F": 18.998403162, "Br": 79.904}
ISOTOPOS = {"H": ((1.00782503190, 0.999885), (2.01410177784, 0.000115)), "C": ((12.0, 0.9893), (13.00335483534, 0.0107)),
            "N": ((14.00307400425, 0.99636), (15.00010889827, 0.00364)),
            "O": ((15.99491461926, 0.99757), (16.99913175595, 0.00038), (17.99915961214, 0.00205)),
            "P": ((30.97376199768, 1.0),), "Na": ((22.98976928195, 1.0),), "F": ((18.99840316207, 1.0),),
            "S": ((31.97207117354, 0.9499), (32.97145890862, 0.0075), (33.967867011, 0.0425), (35.96708070, 0.0001)),
            "Cl": ((34.96885269, 0.7576), (36.96590258, 0.2424)), "Br": ((78.9183376, 0.5069), (80.9162897, 0.4931))}


def picos(cuenta, carga):
    """Los del patrón que pasan del 1 % del mayor, agrupados por número másico y con su masa media."""
    grupos = {0: (1.0, 0.0)}  # número másico de más: (abundancia, masa media)
    for elemento, veces in cuenta.items():
        ligero = ISOTOPOS[elemento][0][0]
        for _ in range(int(veces)):
            nuevos = {}
            for salto, (parte, masa) in grupos.items():
                for suya, cuanto in ISOTOPOS[elemento]:
                    donde = salto + round(suya - ligero)
                    antes, media = nuevos.get(donde, (0.0, 0.0))
                    total = antes + parte * cuanto
                    nuevos[donde] = total, (antes * media + parte * cuanto * (masa + suya)) / total
            grupos = {k: v for k, v in nuevos.items() if v[0] > 1e-9}
    mayor = max(parte for parte, _ in grupos.values())
    return [[round((masa - carga * masas.ELECTRON) / (abs(carga) or 1), 5), round(100 * parte / mayor, 3)]
            for parte, masa in grupos.values() if parte > 0.01 * mayor]


def derivar(caso):
    refs = caso["referencias"]
    cuenta = propiedades.elementos(refs["formula"]["valor"])
    carga = refs["carga"]["valor"]
    if not cuenta or not set(cuenta) <= set(PESOS) or "[" in refs["smiles_isomerico"]["valor"] and any(
            c.isdigit() for c in (t[:1] for t in refs["smiles_isomerico"]["valor"].split("[")[1:])):
        return caso

    def dato(valor):
        return {"valor": valor, "origen": "independiente", "cita": CITA}
    total = sum(PESOS[e] * n for e, n in cuenta.items())
    nuevas = {"atomos_totales": dato(int(sum(cuenta.values()))),
              "analisis_elemental": dato({e: round(100 * PESOS[e] * n / total, 4) for e, n in sorted(cuenta.items())}),
              "distribucion_isotopica": dato(picos(cuenta, carga))}
    if carga:
        exacta = sum(ISOTOPOS[e][0][0] * n for e, n in cuenta.items())
        nuevas["especie_ionica"] = dato("dibujada")
        nuevas["mz"] = dato(round((exacta - carga * masas.ELECTRON) / abs(carga), 5))
    return {**caso, "esquema": 2, "referencias": {**refs, **nuevas}}


if __name__ == "__main__":
    casos = [json.loads(linea) for linea in Path(sys.argv[1]).read_text(encoding="utf-8").splitlines()]
    elegidos = [c for c in casos if not sys.argv[3:] or c["id"] in sys.argv[3:]]
    with open(sys.argv[2], "x", encoding="utf-8") as salida:  # no pisa nada
        for uno in elegidos:
            salida.write(json.dumps(derivar(uno), ensure_ascii=False) + "\n")
