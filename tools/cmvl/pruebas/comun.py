"""Lo que comparten las pruebas: un documento, un caso y una CLI de mentira."""
import copy
import json
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
import corrida  # noqa: E402

FALSA = """#!{python} -I
import json, os, sys, time
args = sys.argv[1:]; orden = args[0]; modo = open({modo!r}).read()
def valor(nombre): return args[args.index(nombre) + 1]
def fin(result=None, error=None, code=0):
    print(json.dumps({{"ok": error is None, "result": result, "error": error}})); sys.exit(code)
open({cuenta!r}, "a").write(orden + "\\n")
doc = {doc!r}
if orden == "capabilities": fin({{"version": "falsa"}})
if orden == "draw":
    if modo == "cuelga": time.sleep(60)
    if modo == "muere": os.abort()
    if modo == "come": time.sleep(0.3); x = b"x" * (600 << 20)
    if modo == "escribe": time.sleep(0.3); open(valor("--out"), "wb").write(b"x" * (3 << 20))
    if modo == "invalida": fin(error={{"code": "x", "message": "no se entiende"}}, code=3)
    open(valor("--out"), "w").write(doc); fin({{}})
if orden == "analyze":
    fin({{"formula": "CO2" if modo == "miente" else "C2H6O", "charge": 0, "composition": [{{"element": "C", "percent": 52.14}}, {{"element": "H", "percent": 13.13}},
         {{"element": "O", "percent": 34.73}}], "weight": 46.068, "monoisotopic": 46.041865,
         "ion": None, "components": [1], "coherence": {{"agree": modo != "incoherente"}},
         "summary": {{"inchi": "I", "inchikey": "K", "descriptors": {{"heavy_atoms": 3}},
         "composition": {{"C": 2, "H": 6, "O": 1}}}}}})
if orden == "perceive":
    dentro = valor("--in")
    malo = {{"invierte": "limpio" in dentro, "invierte la segunda": "limpio-otra" in dentro,
            "reabre mal": "guardado" in dentro}}.get(modo, False)
    fin({{"possible_stereo": [{{"atom": 1, "bond": None, "configuration": "S" if malo else "R", "verdict": "determined"}}],
         "rings": [], "ring_systems": [], "functional_groups": [], "stereo_not_covered": []}})
if orden == "validate": fin({{"valid": True, "issues": []}})
if orden == "name": fin({{"name": None if modo == "sin nombre" else "etanol"}})
if orden == "clean2d":
    d = json.loads(open(valor("--in")).read())
    if modo == "cuelga al limpiar": time.sleep(60)
    if modo == "cambia" or (modo == "cambia la segunda" and "limpio-otra" in valor("--out")): d["model"]["atoms"][0]["charge"] = 1
    open(valor("--out"), "w").write(json.dumps(d)); fin({{"projections_left_alone": 0}})
if orden == "export":
    f = valor("--out")
    if f.endswith("cmsn"): open(f, "w").write(open(valor("--in")).read()); fin({{"losses": None}})
    open(f, "wb").write(b"<svg>" if f.endswith("svg") else b"\\x89PNG" if f.endswith("png") else b"CCO")
    fin({{"losses": None}})
"""


def documento(sitios=((0, 0), (40, 0), (60, 34)), enlaces=((1, 2), (2, 3)), elementos="CCO"):
    return {"canvas": {"settings": {"bond_length": 40.0}, "annotations": {}, "label_anchors": {}},
            "model": {"_next_atom_id": 99, "_next_bond_id": 99,
                      "atoms": [{"id": i + 1, "element": e, "x": float(x), "y": float(y), "charge": 0}
                                for i, (e, (x, y)) in enumerate(zip(elementos, sitios))],
                      "bonds": [{"id": 50 + i, "a1_id": a, "a2_id": b, "order": 1, "style": "plain"}
                                for i, (a, b) in enumerate(enlaces)]}}


def caso(**cambios):
    def dato(valor):
        return {"valor": valor, "origen": "pubchem", "cid": 702}
    return {"esquema": 1, "id": "X-1", "familia": "alcoholes", "subfamilia": "primario", "nombre_comun": "etanol",
            "entrada": {"tipo": "smiles", "valor": "CCO"}, "estado": "sin validar", "tolerancias": {"masa_molar": 0.02},
            "transformaciones": ["estirar"],
            "referencias": {"formula": dato("C2H6O"), "masa_molar": dato(46.07), "inchi": dato("I"),
                            "smiles_isomerico": dato("CCO"), "nombre_sistematico": dato("etanol")}, **cambios}


class ConCLI(unittest.TestCase):
    """Una carpeta temporal con la CLI de mentira. `self.modo` dice en qué miente."""

    def setUp(self):
        self.carpeta = tempfile.TemporaryDirectory(prefix="cmvl-prueba-")
        self.addCleanup(self.carpeta.cleanup)
        self.aqui = Path(self.carpeta.name)
        self.modo, self.cuenta, self.cli = self.aqui / "modo", self.aqui / "cuenta", self.aqui / "cli"
        self.cli.write_text(FALSA.format(python=sys.executable, modo=str(self.modo), cuenta=str(self.cuenta),
                                         doc=json.dumps(documento())))
        self.cli.chmod(self.cli.stat().st_mode | stat.S_IXUSR)
        self.modo.write_text("")
        self.salida = self.aqui / "salida"

    def prueba(self, **como):
        una = corrida.Corrida(self.cli, self.salida, **{"base": self.aqui, **como})
        una.referencia.version = None  # las respuestas falsas no se comparan con RDKit
        return una

    def correr(self, modo="", *casos, **como):
        """Los resultados de estos casos, y cuántos hubo que correr."""
        self.modo.write_text(modo)
        casos = casos or (caso(),)
        with self.prueba(**como) as una:
            corridos, _ = una.correr(casos)
            return list(una.resultados(casos)), corridos

    def ordenes(self):
        return self.cuenta.read_text().split() if self.cuenta.exists() else []
