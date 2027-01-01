"""Estropear un dibujo a propósito, medirlo y medir cómo lo deja Clean 2D.

Las deformaciones sólo mueven átomos: ni el grafo ni las cuñas se tocan. Como moverlos puede decir
otra configuración, quien las use tiene que comprobarla antes de darlas por buenas (`corrida.py`).
"""
import copy
import math
import random

MANERAS = ("compactar", "estirar", "angulos", "longitudes", "solapar", "cruzar", "parcial", "desplazar")
MACROCICLO = 12


def _vecinos(doc):
    out = {atomo["id"]: [] for atomo in doc["model"]["atoms"]}
    for enlace in doc["model"]["bonds"]:
        out[enlace["a1_id"]].append(enlace["a2_id"])
        out[enlace["a2_id"]].append(enlace["a1_id"])
    return out


def _lado(vecinos, desde, hacia):
    """Lo que cuelga de `hacia` sin pasar por `desde`; `None` si el enlace está en un anillo."""
    vistos, pila = {hacia}, [hacia]
    while pila:
        aqui = pila.pop()
        for otro in vecinos[aqui]:
            if aqui == hacia and otro == desde:
                continue
            if otro == desde:
                return None
            if otro not in vistos:
                vistos.add(otro)
                pila.append(otro)
    return vistos


def longitud(doc):
    """La longitud de enlace del dibujo: la mediana de lo que hay."""
    sitio = {a["id"]: (a["x"], a["y"]) for a in doc["model"]["atoms"]}
    todas = sorted(math.dist(sitio[b["a1_id"]], sitio[b["a2_id"]]) for b in doc["model"]["bonds"])
    return todas[len(todas) // 2] if todas else 40.0


def deformar(doc, manera, semilla, fuerza=1.0):
    """Una copia movida. La misma semilla da siempre lo mismo."""
    azar = random.Random(f"{manera}/{semilla}")
    nuevo = copy.deepcopy(doc)
    atomos = {a["id"]: a for a in nuevo["model"]["atoms"]}
    vecinos, largo = _vecinos(nuevo), longitud(nuevo)
    centro = [sum(a[eje] for a in atomos.values()) / len(atomos) for eje in "xy"]
    ramas = []
    for enlace in nuevo["model"]["bonds"]:
        a, b = enlace["a1_id"], enlace["a2_id"]
        lado = _lado(vecinos, a, b)
        if lado is not None:
            if len(lado) * 2 > len(atomos):
                a, b, lado = b, a, _lado(vecinos, b, a)
            ramas.append((a, b, lado))
    azar.shuffle(ramas)

    def mover(ids, dx, dy):
        for uno in ids:
            atomos[uno]["x"] += dx
            atomos[uno]["y"] += dy

    def temblar(ids, cuanto):
        for uno in ids:
            mover([uno], azar.gauss(0, cuanto), azar.gauss(0, cuanto))

    if manera in ("compactar", "estirar"):
        escala = 1 + (0.45 - 1) * fuerza if manera == "compactar" else 1 + 1.2 * fuerza
        for a in atomos.values():
            a["x"], a["y"] = (centro[i] + (a[eje] - centro[i]) * escala for i, eje in enumerate("xy"))
        temblar(atomos, 0.03 * largo * fuerza)
    elif manera == "angulos":
        for a, _, lado in ramas[:max(1, len(ramas) // 2)]:
            giro = azar.uniform(-0.6, 0.6) * fuerza
            for uno in lado:
                x, y = atomos[uno]["x"] - atomos[a]["x"], atomos[uno]["y"] - atomos[a]["y"]
                atomos[uno]["x"] = atomos[a]["x"] + x * math.cos(giro) - y * math.sin(giro)
                atomos[uno]["y"] = atomos[a]["y"] + x * math.sin(giro) + y * math.cos(giro)
        temblar(atomos, 0.08 * largo * fuerza)
    elif manera == "longitudes":
        for a, b, lado in ramas:
            escala = 1 + (azar.uniform(0.5, 1.8) - 1) * fuerza
            mover(lado, *((atomos[b][eje] - atomos[a][eje]) * (escala - 1) for eje in "xy"))
        temblar(atomos, 0.08 * largo * fuerza)
    elif manera in ("solapar", "cruzar"):
        for a, b, lado in ramas:
            lejos = [uno for uno in atomos if uno not in lado and uno != a and uno not in vecinos[b]]
            if not lejos:
                continue
            hasta = atomos[azar.choice(lejos)]
            corto = 0.88 if manera == "solapar" else 1.25
            mover(lado, *((hasta[eje] - atomos[b][eje]) * corto * fuerza for eje in "xy"))
            break
        temblar(atomos, 0.02 * largo)
    elif manera == "parcial":
        temblar(azar.sample(sorted(atomos), max(1, len(atomos) // 3)), 0.35 * largo * fuerza)
    elif manera == "desplazar":
        suelto = _lado(vecinos, None, min(atomos))
        lado = suelto if len(suelto) < len(atomos) else (ramas[0][2] if ramas else [azar.choice(sorted(atomos))])
        angulo = azar.uniform(0, 2 * math.pi)
        mover(lado, 3 * largo * fuerza * math.cos(angulo), 3 * largo * fuerza * math.sin(angulo))
    else:
        raise ValueError(manera)
    return nuevo


def _cruza(p, q, r, s):
    def giro(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return giro(p, q, r) * giro(p, q, s) < 0 and giro(r, s, p) * giro(r, s, q) < 0


def _al_segmento(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = max(0, min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy or 1)))
    return math.dist(p, (a[0] + t * dx, a[1] + t * dy))


def _rotulo(atomo, grado, largo):
    """La caja aproximada de su rótulo, o `None` si no lleva. El ancho se estima: el laboratorio no
    tiene las letras de ChemUSON."""
    simple = atomo["element"] == "C" and grado > 0 and not atomo.get("charge") and not atomo.get("isotope")
    if simple:
        return None
    ancho = 0.18 * largo * (len(atomo["element"]) + bool(atomo.get("charge")) + bool(atomo.get("isotope")))
    return atomo["x"] - ancho, atomo["y"] - 0.2 * largo, atomo["x"] + ancho, atomo["y"] + 0.2 * largo


def medir(doc, anillos, largo):
    """Las medidas del dibujo, en longitudes de enlace y grados. Son hechos, no notas: ninguna dice
    si el dibujo es bonito. `anillos` son listas de átomos en orden; `largo`, el enlace deseado."""
    atomos = {a["id"]: a for a in doc["model"]["atoms"]}
    sitio = {uno: (a["x"], a["y"]) for uno, a in atomos.items()}
    enlaces = [(b["a1_id"], b["a2_id"], b["order"]) for b in doc["model"]["bonds"]]
    vecinos = _vecinos(doc)
    unidos = {frozenset(b[:2]) for b in enlaces}
    chicos = [anillo for anillo in anillos if len(anillo) < MACROCICLO]
    en_anillo = {(x, c, y) for anillo in chicos for i, c in enumerate(anillo)
                 for x in (anillo[i - 1],) for y in (anillo[(i + 1) % len(anillo)],)}

    def raiz(valores):
        valores = list(valores)
        return math.sqrt(sum(v * v for v in valores) / len(valores)) if valores else None

    desvios = []
    ordenes = {}
    for a, b, orden in enlaces:
        ordenes[a, b] = ordenes[b, a] = orden
    for centro, cerca in vecinos.items():
        if not 2 <= len(cerca) <= 3:
            continue  # con cuatro no hay un ángulo ideal en el plano
        suma = sum(ordenes[centro, otro] - 1 for otro in cerca)
        ideal = 180 if len(cerca) == 2 and suma >= 2 else 120
        for i, x in enumerate(cerca):
            for y in cerca[i + 1:]:
                if (x, centro, y) in en_anillo or (y, centro, x) in en_anillo:
                    continue
                if any(centro in anillo for anillo in chicos) and len(cerca) == 3:
                    continue  # fuera de un anillo el ángulo lo fija el anillo
                angulos = [math.atan2(sitio[z][1] - sitio[centro][1], sitio[z][0] - sitio[centro][0])
                           for z in (x, y)]
                visto = abs(math.degrees(angulos[0] - angulos[1])) % 360
                desvios.append(min(visto, 360 - visto) - ideal)
    cruces = montados = 0
    for i, (a, b, _) in enumerate(enlaces):
        for c, d, _ in enlaces[i + 1:]:
            comun = {a, b} & {c, d}
            p, q, r, s = sitio[a], sitio[b], sitio[c], sitio[d]
            if not comun:
                cruces += _cruza(p, q, r, s)
                # Casi paralelos y casi encima.
                if min(math.dist(p, q), math.dist(r, s)) > 0.2 * largo:
                    seno = abs((q[0] - p[0]) * (s[1] - r[1]) - (q[1] - p[1]) * (s[0] - r[0])) / (
                        math.dist(p, q) * math.dist(r, s))
                    medio = [((r[0] + s[0]) / 2, (r[1] + s[1]) / 2), ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2)]
                    cerca = min(_al_segmento(medio[0], p, q), _al_segmento(medio[1], r, s))
                    montados += seno < 0.17 and cerca < 0.1 * largo
            elif len(comun) == 1:
                nudo = comun.pop()
                x, y = (sitio[({a, b} - {nudo}).pop()], sitio[({c, d} - {nudo}).pop()])
                lejos = [math.dist(sitio[nudo], z) for z in (x, y)]
                if min(lejos) > 1e-9:
                    coseno = sum((x[k] - sitio[nudo][k]) * (y[k] - sitio[nudo][k]) for k in (0, 1)) / (
                        lejos[0] * lejos[1])
                    montados += coseno > 0.985
    ids = sorted(atomos)
    lejanias = [math.dist(sitio[a], sitio[b]) for i, a in enumerate(ids) for b in ids[i + 1:]
                if frozenset((a, b)) not in unidos]
    cajas = [caja for a in atomos.values() if (caja := _rotulo(a, len(vecinos[a["id"]]), largo))]
    rotulos = sum(p[0] < q[2] and q[0] < p[2] and p[1] < q[3] and q[1] < p[3]
                  for i, p in enumerate(cajas) for q in cajas[i + 1:])
    irregular = []
    for anillo in chicos:
        cx, cy = (sum(sitio[uno][k] for uno in anillo) / len(anillo) for k in (0, 1))
        radio = largo / (2 * math.sin(math.pi / len(anillo)))
        irregular.append((frozenset(anillo), raiz(math.dist(sitio[uno], (cx, cy)) / radio - 1 for uno in anillo)))
    fusionados = [valor for anillo, valor in irregular
                  if any(len(anillo & otro) >= 2 for otro, _ in irregular if otro is not anillo)]
    return {
        "longitudes_rms": raiz(math.dist(sitio[a], sitio[b]) / largo - 1 for a, b, _ in enlaces),
        "angulos_rms": raiz(desvios), "cruces": cruces,
        "colisiones_atomos": sum(lejos < 0.35 * largo for lejos in lejanias),
        "colisiones_rotulos_aprox": rotulos,
        "separacion_minima": min(lejanias) / largo if lejanias else None,
        "enlaces_montados": montados,
        "anillos_rms": raiz(valor for _, valor in irregular),
        "fusionados_peor": max(fusionados) if fusionados else None,
    }


def movimiento(uno, otro, largo):
    """Cuánto cambia de uno a otro, quitando el traslado: 0 es que quedó igual."""
    a, b = ({x["id"]: (x["x"], x["y"]) for x in doc["model"]["atoms"]} for doc in (uno, otro))
    if set(a) != set(b) or not a:
        return None
    medio = [[sum(p[k] for p in d.values()) / len(d) for k in (0, 1)] for d in (a, b)]
    return math.sqrt(sum(sum((a[i][k] - medio[0][k] - b[i][k] + medio[1][k]) ** 2 for k in (0, 1))
                         for i in a) / len(a)) / largo


def lamina(dibujos, titulos, hueco=1.5):
    """Un documento con varios dibujos en fila, a la misma escala y en celdas iguales. Es un CMSN
    corriente: ChemUSON lo exporta a SVG y a PNG con el mismo encuadre."""
    largo = longitud(dibujos[0])
    cajas = []
    for doc in dibujos:
        xs, ys = ([a[eje] for a in doc["model"]["atoms"]] for eje in "xy")
        cajas.append((min(xs), min(ys), max(xs), max(ys)))
    ancho = max(c[2] - c[0] for c in cajas) + 2 * hueco * largo
    alto = max(c[3] - c[1] for c in cajas) + 2 * hueco * largo
    hoja = copy.deepcopy(dibujos[0])
    hoja["model"]["atoms"], hoja["model"]["bonds"] = [], []
    textos = []
    salto = 0
    for lugar, (doc, caja, titulo) in enumerate(zip(dibujos, cajas, titulos)):
        dx = lugar * ancho + ancho / 2 - (caja[0] + caja[2]) / 2
        dy = alto / 2 - (caja[1] + caja[3]) / 2
        for atomo in doc["model"]["atoms"]:
            hoja["model"]["atoms"].append(
                {**atomo, "id": atomo["id"] + salto, "x": atomo["x"] + dx, "y": atomo["y"] + dy})
        for enlace in doc["model"]["bonds"]:
            donante = enlace.get("donor_atom_id")
            hoja["model"]["bonds"].append(
                {**enlace, "id": enlace["id"] + salto, "a1_id": enlace["a1_id"] + salto,
                 "a2_id": enlace["a2_id"] + salto, "donor_atom_id": donante and donante + salto})
        textos.append({"text": titulo, "x": lugar * ancho + ancho / 2 - 4.2 * len(titulo), "y": alto + 8.0,
                       "rotation": 0.0, "color": "#444444", "text_width": -1.0})
        salto += 1 + max([x["id"] for x in doc["model"]["atoms"] + doc["model"]["bonds"]])
    hoja["model"]["_next_atom_id"] = hoja["model"]["_next_bond_id"] = salto + 1
    hoja["canvas"]["annotations"] = {**hoja["canvas"]["annotations"], "text_items": textos}
    hoja["canvas"]["label_anchors"] = {}
    return hoja
