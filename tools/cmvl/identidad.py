"""¿Son la misma especie dos dibujos? Sólo biblioteca estándar: ni la CLI ni RDKit deciden aquí.

Por niveles, y diciendo en cuál se decidió:

1. *directa*: mismos átomos y enlaces, con los mismos números.
2. *normalizada*: lo mismo, contando igual un hidrógeno corriente dibujado que uno supuesto.
3. *correspondencia*: otra numeración; se busca una correspondencia de toda la estructura a la vez.
4. *Kekulé*: lo único distinto es dónde van los dobles de anillos de 4n+2.

La estereoquímica se compara **por sitio y bajo una sola correspondencia global**, nunca como un
montón de letras. Lo que no se puede demostrar sale `INCOMPLETA`: no es ni igual ni distinto.
"""
from collections import Counter

GRAFICA = "cambio puramente gráfico"
EQUIVALENTE = "representación equivalente"
DISTINTA = "cambio de identidad"
ESTEREO = "cambio estereoquímico"
INCOMPLETA = "comparación incompleta"
FUERA = "fuera de cobertura"
IGUALES = (GRAFICA, EQUIVALENTE)

ESFUERZO = 200_000  # pasos de búsqueda antes de rendirse y decirlo

# Lo que el espejo hace con cada letra. Las pseudoasimétricas no cambian. En un doble enlace cuyos
# extremos sólo se distinguen por R/S, el espejo cambia cuál manda y no cómo está dibujado.
ESPEJO = {"R": "S", "S": "R", "M": "P", "P": "M", "e": "z", "z": "e"}

SIMBOLOS = set("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb
Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir
Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts
Og""".split())
# Los que un dibujo completa con hidrógenos, y su valencia corriente. Una carga los vuelve el elemento de al lado.
COMPLETA = {"B": 5, "C": 6, "N": 7, "O": 8, "Si": 14, "P": 15, "S": 16}
HALOGENOS = {"H", "F", "Cl", "Br", "I", "Se", "Te", "As"}
VALENCIA = {3: 1, 4: 2, 5: 3, 6: 4, 7: 3, 8: 2, 9: 1, 10: 0, 11: 1, 12: 2, 13: 3, 14: 4, 15: 3, 16: 2, 17: 1, 18: 0}

QUIMICOS_ATOMO = {"element", "charge", "formal_charge", "isotope", "radical_electrons", "explicit_h", "no_implicit",
                  "group_h_cap", "is_query", "r_group_substituents", "oxidation_state", "is_coordination_center"}
GRAFICOS_ATOMO = {"id", "x", "y", "is_explicit", "label_scale", "sphere_radius", "sphere_color", "sphere_filled",
                  "sphere_transparent", "opacity", "mapping"}
# Deducidos del dibujo: se comparan por las letras que dé quien lo lea, no por lo que haya guardado.
DEDUCIDOS_ATOMO = {"stereo_cip", "stereo_axial", "stereo_helical", "stereo_si_re"}
QUIMICOS_ENLACE = {"a1_id", "a2_id", "order", "style", "stereo", "is_aromatic", "is_query", "donor_atom_id",
                   "interaction_kind"}
GRAFICOS_ENLACE = {"id", "type", "display_order", "ring_id", "length_px", "stroke_px", "color", "flex_curve_1",
                   "flex_curve_2", "pi_offset_sign", "opacity", "ez_from_drawing", "ez_origin"}
DEDUCIDOS_ENLACE = {"stereo_ez", "stereo_axial", "stereo_endo_exo", "stereo_helical"}


class Grafo:
    """Átomos como tuplas comparables y enlaces como `{(a, b): datos}`, sin los H corrientes."""

    def __init__(self):
        self.atomos, self.hidrogenos, self.enlaces, self.vecinos = {}, {}, {}, {}
        self.raros = set()       # campos que nadie ha dicho si son química o dibujo
        self.abreviaturas = {}   # rótulos que no son un elemento
        self.letras, self.pendientes = {}, set()

    def atomo(self, uno, datos, hidrogenos):
        self.atomos[uno], self.hidrogenos[uno] = datos, hidrogenos
        self.vecinos.setdefault(uno, {})

    def enlace(self, a, b, clase, orden, donante=None, aromatico=False, marca=None):
        dato = {"clase": clase, "orden": orden, "donante": donante, "aromatico": aromatico, "marca": marca}
        self.enlaces[frozenset((a, b))] = dato
        self.vecinos[a][b] = self.vecinos[b][a] = dato

    def formula(self):
        cuenta = Counter(datos[0] for datos in self.atomos.values())
        for clase, *valor in self.hidrogenos.values():
            cuenta["H"] += valor[0] if clase == "total" else 0
        return +cuenta


def de_documento(doc, percibido=None):
    """Del JSON de un `.cmsn`. `percibido` es lo que contesta `perceive`, para las letras."""
    grafo, modelo = Grafo(), doc["model"]
    atomos = {a["id"]: a for a in modelo["atoms"]}
    cerca = {uno: [] for uno in atomos}
    for enlace in modelo["bonds"]:
        cerca[enlace["a1_id"]].append(enlace)
        cerca[enlace["a2_id"]].append(enlace)
        grafo.raros |= {f"enlace.{campo}" for campo, valor in enlace.items() if valor not in (None, False, "", [])
                        and campo not in QUIMICOS_ENLACE | GRAFICOS_ENLACE | DEDUCIDOS_ENLACE}

    def clase(enlace):
        return enlace.get("style") if enlace.get("style") in ("coordination", "interaction") else "covalente"

    def corriente(uno):
        """Un hidrógeno que da igual dibujar: sin isótopo, carga ni radical, y colgado de un solo átomo."""
        a = atomos[uno]
        if a["element"] != "H" or any(a.get(campo) for campo in (
                "charge", "isotope", "radical_electrons", "is_query", "explicit_h", "r_group_substituents",
                "oxidation_state", "group_h_cap", "is_coordination_center")) or len(cerca[uno]) != 1:
            return False
        enlace = cerca[uno][0]
        otro = atomos[enlace["a2_id"] if enlace["a1_id"] == uno else enlace["a1_id"]]
        return (clase(enlace) == "covalente" and enlace.get("order", 1) == 1 and not enlace.get("is_query")
                and otro["element"] in SIMBOLOS and otro["element"] != "H")

    quitados = {uno for uno in atomos if corriente(uno)}
    for uno, a in atomos.items():
        if uno in quitados:
            continue
        grafo.raros |= {f"atomo.{campo}" for campo, valor in a.items() if valor not in (None, False, "", [])
                        and campo not in QUIMICOS_ATOMO | GRAFICOS_ATOMO | DEDUCIDOS_ATOMO}
        carga = a.get("charge") or 0
        if "formal_charge" in a and (a["formal_charge"] or 0) != carga:
            grafo.raros.add("atomo.formal_charge distinta de charge")
        dudosa = any(b.get("style") == "wavy" or (b.get("stereo") == "either" and b.get("order", 1) == 1)
                     for b in cerca[uno] if b["a1_id"] == uno)
        datos = (a["element"], carga, a.get("isotope") or None, a.get("radical_electrons") or 0,
                 bool(a.get("is_query")), tuple(sorted(a.get("r_group_substituents") or ())),
                 a.get("oxidation_state"), bool(a.get("is_coordination_center")), dudosa)
        if a["element"] not in SIMBOLOS:
            grafo.abreviaturas[uno] = a["element"]
        dibujados = sum(1 for b in cerca[uno] if quitados & {b["a1_id"], b["a2_id"]})
        grafo.atomo(uno, datos, _hidrogenos(a, [b for b in cerca[uno] if clase(b) == "covalente"], dibujados))
    for b in modelo["bonds"]:
        if quitados & {b["a1_id"], b["a2_id"]}:
            continue
        marca = (bool(b.get("is_query")), b.get("interaction_kind"),
                 b.get("order", 1) == 2 and (b.get("stereo") == "either" or b.get("style") == "wavy"))
        grafo.enlace(b["a1_id"], b["a2_id"], clase(b), b.get("order", 1), b.get("donor_atom_id"),
                     bool(b.get("is_aromatic")), marca)
    if percibido:
        poner_letras(grafo, percibido, quitados)
    return grafo


def _hidrogenos(a, enlaces, dibujados):
    """`("total", n, declarado, dibujados)`, o `("sin saber", …)` si el dibujo no basta para contarlos."""
    fijo, tope = a.get("explicit_h"), a.get("group_h_cap")
    # Lo que se declaró: sólo se da por igual si lo compensan hidrógenos dibujados.
    declarado = (fijo or 0) + dibujados if fijo is not None or a.get("no_implicit") else None
    if a["element"] not in SIMBOLOS or a["element"] not in COMPLETA or a.get("is_coordination_center"):
        return "total", dibujados + (fijo or tope or 0), declarado, dibujados
    aromaticos = [b for b in enlaces if b.get("is_aromatic")]
    if len(aromaticos) >= 2 and all(b.get("order", 1) == 1 for b in aromaticos):
        # Aromático sin órdenes de Kekulé escritos: contar aquí las líneas daría hidrógenos de más.
        return "sin saber", dibujados, fijo, tope, bool(a.get("no_implicit"))
    suma = sum(b.get("order", 1) for b in enlaces) + (a.get("radical_electrons") or 0)
    valencia = VALENCIA.get(COMPLETA[a["element"]] - (a.get("charge") or 0))
    if valencia is None:
        return "sin saber", dibujados, fijo, tope, bool(a.get("no_implicit"))
    hueco = max(0, valencia - suma)
    if tope is not None:
        return "total", dibujados + min(tope, hueco), declarado, dibujados
    supuestos = 0 if a.get("no_implicit") else max(0, hueco - (fijo or 0))
    return "total", dibujados + (fijo or 0) + supuestos, declarado, dibujados


def poner_letras(grafo, percibido, quitados=()):
    for sitio in percibido["possible_stereo"]:
        if sitio.get("chain"):
            donde = ("eje", frozenset(sitio["chain"]))
        elif sitio.get("bond") is not None:
            donde = ("enlace", _enlace_de(grafo, sitio))
        else:
            donde = ("atomo", sitio["atom"])
        if sitio["configuration"]:
            grafo.letras[donde] = sitio["configuration"]
        elif sitio.get("verdict") != "not-stereogenic":
            grafo.pendientes.add(donde)
    grafo.pendientes |= {("sin cobertura", zona["family"]) for zona in percibido.get("stereo_not_covered", ())}


def _enlace_de(grafo, sitio):
    return frozenset(sitio["ends"]) if sitio.get("ends") else ("id", sitio["bond"])


def situar_enlaces(percibido, doc):
    """`perceive` nombra los enlaces por su número: aquí se dice entre qué átomos están."""
    puntas = {b["id"]: (b["a1_id"], b["a2_id"]) for b in doc["model"]["bonds"]}
    sitios = [{**s, "ends": puntas[s["bond"]]} if s.get("bond") is not None else s
              for s in percibido["possible_stereo"]]
    return {**percibido, "possible_stereo": sitios}


def de_rdkit(mol, Chem, letras=True):
    """De una molécula de RDKit: para comparar con una referencia que no salió de ChemUSON."""
    mol = Chem.Mol(mol)
    grafo = Grafo()
    enlaces = {}
    for b in mol.GetBonds():
        if b.HasProp("_CIPCode"):
            enlaces[b.GetIdx()] = b.GetProp("_CIPCode")
    Chem.Kekulize(mol, clearAromaticFlags=True)
    for a in mol.GetAtoms():
        rotulo = a.GetSymbol() if a.GetAtomicNum() else "*"
        # RDKit le deduce electrones desapareados a un metal —uno al Cu²⁺— que el SMILES no dice.
        radical = a.GetNumRadicalElectrons() if rotulo in COMPLETA or rotulo in HALOGENOS else 0
        grafo.atomo(a.GetIdx(), (rotulo, a.GetFormalCharge(), a.GetIsotope() or None, radical,
                                 False, (), None, False, False), ("total", a.GetTotalNumHs(), None, 0))
        if letras and a.HasProp("_CIPCode"):
            grafo.letras["atomo", a.GetIdx()] = a.GetProp("_CIPCode")
    for b in mol.GetBonds():
        dativo = b.GetBondType() == Chem.BondType.DATIVE
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        grafo.enlace(a, c, "coordination" if dativo else "covalente", 1 if dativo else int(b.GetBondTypeAsDouble()),
                     a if dativo else None, False, (False, None, False))
        if letras and b.GetIdx() in enlaces:
            grafo.letras["enlace", frozenset((a, c))] = enlaces[b.GetIdx()]
    return grafo


def para_referencia(grafo):
    """Lo que un SMILES no sabe decir —esferas de coordinación, estados de oxidación escritos, marcas de
    «no se sabe»— no se le puede reclamar a la referencia."""
    grafo.atomos = {uno: (*datos[:4], False, (), None, False, False) for uno, datos in grafo.atomos.items()}
    grafo.hidrogenos = {uno: (*h[:2], None, 0) if h[0] == "total" else h for uno, h in grafo.hidrogenos.items()}
    for dato in grafo.enlaces.values():
        dato["marca"], dato["aromatico"] = (False, None, False), False
    grafo.raros = set()
    return grafo


def sin_isotopos(grafo):
    """El mismo grafo con todos los isótopos como corrientes, contando los H marcados con los demás."""
    grafo.atomos = {uno: (*datos[:2], None, *datos[3:]) for uno, datos in grafo.atomos.items()}
    for uno in [u for u, datos in grafo.atomos.items() if datos[0] == "H" and not datos[1] and not datos[3]
                and len(grafo.vecinos[u]) == 1]:
        [(otro, dato)] = grafo.vecinos[uno].items()
        if grafo.atomos[otro][0] == "H" or dato["clase"] != "covalente" or grafo.hidrogenos[otro][0] != "total":
            continue
        grafo.hidrogenos[otro] = ("total", grafo.hidrogenos[otro][1] + 1, *grafo.hidrogenos[otro][2:])
        del grafo.atomos[uno], grafo.hidrogenos[uno], grafo.vecinos[uno], grafo.vecinos[otro][uno]
        del grafo.enlaces[frozenset((uno, otro))]
    return grafo


# --- Correspondencias -----------------------------------------------------------------------------


class Agotado(Exception):
    pass


def _marcas(grafo, letras):
    """Las letras, puestas en los átomos y enlaces a los que obligan."""
    atomos, enlaces = {}, {}
    for (clase, donde), letra in letras.items():
        if clase == "atomo":
            atomos.setdefault(donde, []).append(letra)
        elif clase == "eje":
            for uno in donde:
                atomos.setdefault(uno, []).append("eje " + letra)
        else:
            enlaces[donde] = letra
    return {uno: tuple(sorted(v)) for uno, v in atomos.items()}, enlaces


def _colores(grafo, letras, orden, hidrogenos):
    marcas, sobre = _marcas(grafo, letras)

    def rotulo(a, b, dato):
        donante = None if dato["donante"] is None else ("da" if dato["donante"] == a else "recibe")
        # Para Kekulé, un simple y un doble de anillo valen lo mismo aquí; luego se comprueba el ciclo.
        cual = dato["orden"] if orden or dato["orden"] not in (1, 2) else "1|2"
        return repr((dato["clase"], cual, donante, dato["marca"] and tuple(map(repr, dato["marca"])),
                     sobre.get(frozenset((a, b)))))
    rotulos = {(a, b): rotulo(a, b, dato) for a, otros in grafo.vecinos.items() for b, dato in otros.items()}
    color = {uno: repr((datos, grafo.hidrogenos[uno][:2] if hidrogenos else None, marcas.get(uno)))
             for uno, datos in grafo.atomos.items()}
    return color, rotulos


def _refinar(uno, otro):
    """Los dos a la vez, para que los colores signifiquen lo mismo. `None` si ya no pueden coincidir."""
    colores, rotulos = zip(uno, otro)
    colores = [dict(c) for c in colores]
    cuantos = 0
    while True:
        tabla = {}
        nuevos = []
        for color, rotulo, grafo in zip(colores, rotulos, (0, 1)):
            cerca = {}
            for (a, b), r in rotulo.items():
                cerca.setdefault(a, []).append((r, color[b]))
            nuevos.append({a: tabla.setdefault((c, tuple(sorted(cerca.get(a, ()), key=repr))), len(tabla))
                           for a, c in color.items()})
        if Counter(nuevos[0].values()) != Counter(nuevos[1].values()):
            return None
        if len(tabla) == cuantos:
            return nuevos
        colores, cuantos = nuevos, len(tabla)


def correspondencias(uno, otro, letras=(None, None), orden=True, hidrogenos=True, esfuerzo=ESFUERZO):
    """Va dando correspondencias `{átomo: átomo}` de toda la estructura. Lanza `Agotado` si se pasa."""
    if len(uno.atomos) != len(otro.atomos) or len(uno.enlaces) != len(otro.enlaces):
        return
    pintados = [_colores(g, l or {}, orden, hidrogenos) for g, l in zip((uno, otro), letras)]
    colores = _refinar(*pintados)
    if colores is None:
        return
    rotulos = pintados[0][1], pintados[1][1]
    clases = {}
    for a, color in colores[1].items():
        clases.setdefault(color, []).append(a)
    # En orden de cercanía y empezando por lo más raro: casi siempre no hay que elegir nada.
    puestos, camino = set(), []
    for inicio in sorted(uno.atomos, key=lambda a: (len(clases[colores[0][a]]), repr(a))):
        cola = [inicio]
        while cola:
            a = cola.pop(0)
            if a in puestos:
                continue
            puestos.add(a)
            camino.append(a)
            cola += sorted((b for b in uno.vecinos[a] if b not in puestos),
                           key=lambda b: (len(clases[colores[0][b]]), repr(b)))

    def caben(a, mapa, usados):
        for b in clases[colores[0][a]]:
            if b not in usados and all(
                    otro.vecinos[b].get(mapa[v]) is not None and rotulos[0][a, v] == rotulos[1][b, mapa[v]]
                    for v in uno.vecinos[a] if v in mapa) and (
                    sum(v in mapa for v in uno.vecinos[a]) == sum(v in usados for v in otro.vecinos[b])):
                yield b

    if not camino:
        yield {}
        return
    mapa, usados, pasos = {}, set(), 0
    pila = [caben(camino[0], mapa, usados)]
    while pila:
        pasos += 1
        if pasos > esfuerzo:
            raise Agotado
        a = camino[len(pila) - 1]
        if a in mapa:
            usados.discard(mapa.pop(a))
        siguiente = next(pila[-1], None)
        if siguiente is None:
            pila.pop()
            continue
        mapa[a] = siguiente
        usados.add(siguiente)
        if len(pila) == len(camino):
            yield dict(mapa)
        else:
            pila.append(caben(camino[len(pila)], mapa, usados))


def _kekule(uno, otro, mapa):
    """Si lo que cambia de orden son ciclos alternos de 4n+2, el dibujo es otro y la molécula no."""
    cambian = {}
    for enlace, dato in uno.enlaces.items():
        a, b = enlace
        suyo = otro.vecinos[mapa[a]][mapa[b]]
        if dato["orden"] != suyo["orden"]:
            cambian.setdefault(a, []).append((b, dato["orden"]))
            cambian.setdefault(b, []).append((a, dato["orden"]))
    vistos = set()
    for inicio in cambian:
        if inicio in vistos:
            continue
        largo, antes, aqui = 0, None, inicio
        while aqui not in vistos:
            vistos.add(aqui)
            largo += 1
            salidas = cambian[aqui]
            if len(salidas) != 2 or {orden for _, orden in salidas} != {1, 2}:
                return False
            antes, aqui = aqui, next(b for b, _ in salidas if b != antes)
        if aqui != inicio or largo % 4 != 2:
            return False
    return True


# --- El juicio ------------------------------------------------------------------------------------


def _llevar(letras, mapa):
    fuera = {}
    for (clase, donde), letra in letras.items():
        fuera[clase, mapa[donde] if clase == "atomo" else frozenset(mapa[x] for x in donde)] = letra
    return fuera


def _primera(*args, **kwargs):
    return next(correspondencias(*args, **kwargs), None)


def _hay_letras_con(uno, otro, suyas, **como):
    """Una correspondencia que respete además todas las letras a la vez."""
    return _primera(uno, otro, (suyas, otro.letras), **como)


def espejo(letras):
    return {donde: ESPEJO.get(letra, letra) for donde, letra in letras.items()}


def _diferencias(uno, otro, como, tope=2000):
    """Bajo la correspondencia que menos cambia, qué sitios se pierden, se añaden o se modifican."""
    mejor = None
    for numero, mapa in enumerate(correspondencias(uno, otro, **como)):
        aqui, alli = _llevar(uno.letras, mapa), otro.letras
        vuelta = {v: k for k, v in mapa.items()}

        def ver(donde):
            clase, que = donde
            return [clase, vuelta[que] if clase == "atomo" else sorted((vuelta[x] for x in que), key=repr)]
        lista = {"perdidas": [[*ver(d), l] for d, l in aqui.items() if d not in alli],
                 "añadidas": [[*ver(d), l] for d, l in alli.items() if d not in aqui],
                 "modificadas": [[*ver(d), l, alli[d]] for d, l in aqui.items() if d in alli and alli[d] != l]}
        cuantas = sum(map(len, lista.values()))
        if mejor is None or cuantas < mejor[0]:
            mejor = cuantas, lista
        if numero >= tope:
            break
    return mejor[1]


def comparar(uno, otro):
    """`{"veredicto", "nivel", "detalle", "estereo"}`. Nunca da por igual lo que no ha demostrado."""
    raros = sorted(uno.raros ^ otro.raros)
    try:
        salida = _comparar(uno, otro)
    except Agotado:
        return {"veredicto": INCOMPLETA, "nivel": "correspondencia", "estereo": None,
                "detalle": f"no se acabó de buscar la correspondencia en {ESFUERZO} pasos"}
    if salida["veredicto"] in IGUALES and raros:
        return {**salida, "veredicto": INCOMPLETA, "detalle": f"campos que este laboratorio no conoce: {', '.join(raros)}"}
    return salida


def _comparar(uno, otro):
    def fin(veredicto, nivel, detalle="", estereo=None):
        return {"veredicto": veredicto, "nivel": nivel, "detalle": detalle, "estereo": estereo}

    iguales = {a: a for a in uno.atomos}
    if uno.atomos == otro.atomos and uno.enlaces == otro.enlaces and uno.letras == otro.letras:
        if uno.hidrogenos == otro.hidrogenos:
            return fin(GRAFICA, "directa", estereo=_cobertura(uno, otro))
        if all(uno.hidrogenos[a][:2] == otro.hidrogenos[a][:2] for a in iguales):
            return _declarados(uno, otro, iguales) or fin(EQUIVALENTE, "normalizada", "hidrógenos", _cobertura(uno, otro))
    for nivel, orden in (("correspondencia", True), ("Kekulé", False)):
        como = {"orden": orden}
        for numero, mapa in enumerate(correspondencias(uno, otro, (uno.letras, otro.letras), **como)):
            if orden or _kekule(uno, otro, mapa):
                mal = _sin_saber(uno, otro, mapa) or _declarados(uno, otro, mapa)
                return mal or fin(EQUIVALENTE, nivel, estereo=_cobertura(uno, otro))
            if numero > 500:
                raise Agotado
        if not orden:
            continue
        if _primera(uno, otro, **como) is not None:
            enantiomeros = bool(uno.letras) and _hay_letras_con(uno, otro, espejo(uno.letras), **como) is not None
            estereo = {**_diferencias(uno, otro, como), "enantiomeros": enantiomeros, **_cobertura(uno, otro)}
            if not estereo["modificadas"] and (estereo["perdidas"] or estereo["añadidas"]):
                detalle = "configuración perdida" if estereo["perdidas"] else "configuración añadida"
            else:
                detalle = "enantiómeros" if enantiomeros else "otra configuración"
            return fin(ESTEREO, nivel, detalle, estereo)
    # Aquí la constitución ya no es la misma, o no se puede demostrar que lo sea.
    mapa = _primera(uno, otro, orden=False)
    if mapa is not None and any(dato["aromatico"] for dato in (*uno.enlaces.values(), *otro.enlaces.values())):
        return fin(INCOMPLETA, "Kekulé", "cambian los órdenes de un sistema conjugado y no es una forma de Kekulé reconocida")
    mapa = _primera(uno, otro, hidrogenos=False)
    if mapa is not None:
        cambian = [a for a in mapa if uno.hidrogenos[a][:2] != otro.hidrogenos[mapa[a]][:2]]
        if any("sin saber" in (uno.hidrogenos[a][0], otro.hidrogenos[mapa[a]][0]) for a in cambian):
            return fin(INCOMPLETA, "normalizada", f"no se pueden contar los hidrógenos de {cambian}")
        return fin(DISTINTA, "normalizada", f"otros hidrógenos en {cambian}")
    if set(uno.abreviaturas.values()) != set(otro.abreviaturas.values()) and len(uno.atomos) != len(otro.atomos):
        return fin(FUERA, "directa", "una abreviatura se escribe de otra manera y aquí no se expande")
    if "sin saber" in {h[0] for g in (uno, otro) for h in g.hidrogenos.values()} and Counter(
            d[:4] for d in uno.atomos.values()) == Counter(d[:4] for d in otro.atomos.values()):
        return fin(INCOMPLETA, "normalizada", "hay aromáticos sin órdenes escritos y no se pueden contar sus hidrógenos")
    if uno.formula() != otro.formula():
        return fin(DISTINTA, "directa", f"otra composición: {_escribir(uno.formula())} y {_escribir(otro.formula())}")
    return fin(DISTINTA, "correspondencia", "misma composición, otra constitución, carga, isótopo o radical")


def _sin_saber(uno, otro, mapa):
    """Con los hidrógenos sin contar, sólo vale que esté escrito lo mismo."""
    mal = [a for a in mapa if "sin saber" == uno.hidrogenos[a][0] and uno.hidrogenos[a] != otro.hidrogenos[mapa[a]]]
    return {"veredicto": INCOMPLETA, "nivel": "normalizada", "estereo": None,
            "detalle": f"no se pueden contar los hidrógenos de {mal}"} if mal else None


def _declarados(uno, otro, mapa):
    """El total sale igual, pero alguien ha cambiado lo que el átomo **declara**: no se da por bueno solo."""
    ambos = [a for a in mapa if uno.hidrogenos[a][0] == otro.hidrogenos[mapa[a]][0] == "total"]
    mal = [a for a in ambos if None not in (uno.hidrogenos[a][2], otro.hidrogenos[mapa[a]][2])
           and uno.hidrogenos[a][2] != otro.hidrogenos[mapa[a]][2]]
    solo = [a for a in ambos if (uno.hidrogenos[a][2] is None) != (otro.hidrogenos[mapa[a]][2] is None)
            and _declara(uno, otro, a, mapa[a]) != uno.hidrogenos[a][1]]
    return {"veredicto": INCOMPLETA, "nivel": "normalizada", "estereo": None,
            "detalle": f"cambian los hidrógenos declarados de {mal + solo}"} if mal or solo else None


def _declara(uno, otro, a, b):
    return next(h for h in (uno.hidrogenos[a][2], otro.hidrogenos[b][2]) if h is not None)


def _cobertura(uno, otro):
    """Una coincidencia sólo es completa si no queda ningún sitio que nadie supo decidir."""
    faltan = len(uno.pendientes), len(otro.pendientes)
    return {"sitios": len(uno.letras), "sin_decidir": list(faltan), "completa": not any(faltan)}


def _escribir(cuenta):
    orden = sorted(cuenta, key=lambda e: (e != "C", e != "H" or "C" not in cuenta, e))
    return "".join(f"{e}{cuenta[e] if cuenta[e] > 1 else ''}" for e in orden)
