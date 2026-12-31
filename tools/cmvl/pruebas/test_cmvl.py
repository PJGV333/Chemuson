"""Que el laboratorio acuse lo que tiene que acusar. `python3 -m unittest discover tools/cmvl/pruebas`.

La CLI de mentira contesta bien salvo en lo que diga MENTIRA; así se comprueba cada clase de
fallo sin tocar ChemUSON. Con CMVL_CLI apuntando a la de verdad, corre también un caso real.
"""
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
import catalogo  # noqa: E402
import cmvl  # noqa: E402
import corrida  # noqa: E402
import geometria  # noqa: E402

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
    if modo == "invalida": fin(error={{"code": "x", "message": "no se entiende"}}, code=3)
    open(valor("--out"), "w").write(doc); fin({{}})
if orden == "analyze":
    fin({{"formula": "CO2" if modo == "miente" else "C2H6O", "charge": 0, "weight": 46.068, "monoisotopic": 46.041865,
         "ion": None, "components": [1], "coherence": {{"agree": modo != "incoherente"}},
         "summary": {{"inchi": "I", "inchikey": "K", "descriptors": {{"heavy_atoms": 3}}}}}})
if orden == "perceive":
    limpio = "limpio" in valor("--in")
    letra = "S" if modo == "invierte" and limpio else "R"
    fin({{"possible_stereo": [{{"atom": 1, "bond": None, "configuration": letra, "verdict": "determined"}}],
         "rings": [], "stereo_not_covered": []}})
if orden == "validate": fin({{"valid": True, "issues": []}})
if orden == "name": fin({{"name": None if modo == "sin nombre" else "etanol"}})
if orden == "clean2d":
    d = json.loads(open(valor("--in")).read())
    if modo == "cambia": d["model"]["atoms"][0]["charge"] = 1
    open(valor("--out"), "w").write(json.dumps(d)); fin({{"projections_left_alone": 0}})
if orden == "export":
    f = valor("--out"); open(f, "wb").write(b"<svg>" if f.endswith("svg") else b"\\x89PNG" if f.endswith("png") else b"x")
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


class Esquema(unittest.TestCase):
    def test_un_caso_bueno_pasa_y_cada_defecto_se_dice(self):
        self.assertEqual(catalogo.errores(caso()), [])
        for cambio, dice in (({"esquema": 2}, "esquema"), ({"id": ""}, "id"), ({"raro": 1}, "desconocido"),
                             ({"entrada": {"tipo": "foto", "valor": "x"}}, "entrada"), ({"estado": "bien"}, "estado"),
                             ({"referencias": {"formula": "C2H6O"}}, "origen"),
                             ({"referencias": {"formula": {"valor": "C", "origen": "pubchem"}}}, "CID"),
                             ({"referencias": {"formula": {"valor": "C", "origen": "verificado"}}}, "cita"),
                             ({"referencias": {"carga": {"valor": "0", "origen": "dado"}}}, "int"),
                             ({"tolerancias": {"masa_molar": -1}}, "tolerancia")):
            self.assertTrue(any(dice in malo for malo in catalogo.errores(caso(**cambio))), cambio)

    def test_lo_que_propone_un_modelo_no_es_un_resultado_esperado(self):
        for origen in ("modelo", "chemuson", "rdkit"):
            uno = caso(referencias={"formula": {"valor": "C9", "origen": origen}})
            self.assertEqual(catalogo.errores(uno), [])
            self.assertIsNone(catalogo.esperado(uno, "formula"), origen)

    def test_los_estereoisomeros_no_son_duplicados(self):
        def con(inchi, smiles):
            return caso(id=inchi + smiles, referencias={
                "inchi": {"valor": inchi, "origen": "dado"}, "smiles_isomerico": {"valor": smiles, "origen": "dado"}})
        self.assertEqual(catalogo.duplicados([con("a", "x"), con("a", "y"), con("b", "x")]), [])
        self.assertEqual(len(catalogo.duplicados([con("a", "x"), {**con("a", "x"), "id": "otro"}])), 1)

    def test_el_piloto_esta_bien(self):
        casos, problemas = catalogo.leer(RAIZ / "catalogo" / "piloto.jsonl")
        self.assertEqual((problemas, catalogo.duplicados(casos)), ([], []))
        self.assertGreaterEqual(len(casos), 50)


class Geometria(unittest.TestCase):
    def test_deformar_solo_mueve_y_se_repite_con_la_semilla(self):
        doc = documento()
        for manera in geometria.MANERAS:
            uno, otro = (geometria.deformar(doc, manera, 5) for _ in range(2))
            self.assertEqual(uno, otro, manera)
            self.assertNotEqual(uno, doc, manera)
            quieto = copy.deepcopy(uno)
            for a, b in zip(quieto["model"]["atoms"], doc["model"]["atoms"]):
                a["x"], a["y"] = b["x"], b["y"]
            self.assertEqual(quieto, doc, manera)

    def test_las_medidas_ven_lo_que_hay(self):
        bien = geometria.medir(documento(), [], 40.0)
        self.assertLess(bien["longitudes_rms"], 0.02)
        self.assertEqual((bien["cruces"], bien["colisiones_atomos"], bien["enlaces_montados"]), (0, 0, 0))
        cruz = documento(((0, 0), (40, 40), (40, 0), (0, 40)), ((1, 2), (3, 4)), "CCCC")
        self.assertEqual(geometria.medir(cruz, [], 40.0)["cruces"], 1)
        encima = documento(((0, 0), (40, 0), (2, 0)), ((1, 2), (2, 3)), "CCC")
        self.assertEqual(geometria.medir(encima, [], 40.0)["colisiones_atomos"], 1)
        self.assertEqual(geometria.medir(encima, [], 40.0)["enlaces_montados"], 1)
        cuadro = documento(((0, 0), (40, 0), (40, 40), (0, 40)), ((1, 2), (2, 3), (3, 4), (4, 1)), "CCCC")
        self.assertAlmostEqual(geometria.medir(cuadro, [[1, 2, 3, 4]], 40.0)["anillos_rms"], 0)
        cuadro["model"]["atoms"][0]["x"] = -30.0
        self.assertGreater(geometria.medir(cuadro, [[1, 2, 3, 4]], 40.0)["anillos_rms"], 0.1)

    def test_la_lamina_no_cambia_ninguna_escala(self):
        doc = documento()
        hoja = geometria.lamina([doc, doc, doc], ["a", "b", "c"])
        self.assertEqual(len(hoja["model"]["atoms"]), 9)
        self.assertEqual(len({a["id"] for a in hoja["model"]["atoms"]}), 9)
        self.assertAlmostEqual(geometria.longitud(hoja), geometria.longitud(doc))


class Clases(unittest.TestCase):
    def setUp(self):
        self.carpeta = tempfile.TemporaryDirectory()
        self.addCleanup(self.carpeta.cleanup)
        aqui = Path(self.carpeta.name)
        self.modo, self.cuenta, self.cli = aqui / "modo", aqui / "cuenta", aqui / "cli"
        self.cli.write_text(FALSA.format(python=sys.executable, modo=str(self.modo), cuenta=str(self.cuenta),
                                         doc=json.dumps(documento())))
        self.cli.chmod(self.cli.stat().st_mode | stat.S_IXUSR)
        self.modo.write_text("")
        self.salida = aqui / "salida"

    def correr(self, modo="", uno=None, plazo=20.0):
        self.modo.write_text(modo)
        prueba = corrida.Corrida(self.cli, self.salida, plazo=plazo, reintentos=1)
        prueba.referencia.version = None  # las respuestas falsas no se comparan con RDKit
        return prueba.correr([uno or caso()])

    def test_cada_fallo_cae_en_su_clase(self):
        for modo, clase, donde in (("", "correcto", None), ("miente", "incorrecto", "formula"),
                                   ("incoherente", "incorrecto", "coherencia"),
                                   ("invalida", "entrada no válida", "ejecución"),
                                   ("muere", "error de ejecución", "ejecución"),
                                   ("sin nombre", "capacidad no implementada", "nombre_sistematico")):
            [resultado], _ = self.correr(modo, caso(id="X-" + (modo or "bien").replace(" ", "")))
            self.assertEqual(resultado["clase"], clase, (modo, resultado))
            if donde:
                self.assertIn((donde, clase), [(c["propiedad"], c["clase"]) for c in resultado["comprobaciones"]])

    def test_clean2d_que_cambia_la_quimica_es_incorrecto(self):
        for modo, campo in (("cambia", "grafo_intacto"), ("invierte", "configuracion_intacta")):
            [resultado], _ = self.correr(modo, caso(id="X-" + modo))
            self.assertEqual(resultado["clase"], "incorrecto")
            self.assertTrue(all(not fila[campo] for fila in resultado["geometria"]), modo)

    def test_lo_que_se_cuelga_se_mata_y_se_reintenta_lo_dicho(self):
        [resultado], _ = self.correr("cuelga", plazo=0.6)
        self.assertEqual(resultado["clase"], "timeout")
        self.assertEqual(self.cuenta.read_text().split().count("draw"), 2)

    def test_una_referencia_que_falta_no_es_un_acierto(self):
        [resultado], _ = self.correr(uno=caso(referencias={}))
        clases = {c["propiedad"]: c["clase"] for c in resultado["comprobaciones"]}
        self.assertEqual(clases["formula"], "referencia ausente")

    def test_se_reanuda_sin_repetir_y_un_cambio_obliga_a_repetir(self):
        casos = [caso(), caso(id="X-2")]
        prueba = corrida.Corrida(self.cli, self.salida)
        prueba.referencia.version = None
        self.assertEqual(prueba.correr(casos)[1], 2)
        diario = self.salida / "resultados.jsonl"
        diario.write_text(diario.read_text()[:-40])  # cortada a media línea
        resultados, corridos = prueba.correr(casos)
        self.assertEqual((corridos, [uno["id"] for uno in resultados]), (1, ["X-1", "X-2"]))
        self.assertEqual(prueba.correr(casos)[1], 0)
        self.assertEqual(prueba.correr([caso(tolerancias={"masa_molar": 0.5}), casos[1]])[1], 1)

    def test_la_orden_dice_con_su_codigo_como_fue(self):
        archivo = Path(self.carpeta.name) / "c.jsonl"
        archivo.write_text(json.dumps(caso(), ensure_ascii=False) + "\n")
        orden = ["correr", str(archivo), "--cli", str(self.cli), "--salida", str(self.salida), "--sin-laminas"]
        for modo, codigo in (("miente", 1), ("incoherente", 1)):
            self.modo.write_text(modo)
            self.assertEqual(cmvl.main([*orden, "--semilla", str(len(modo))]), codigo)
        self.assertEqual(cmvl.main([*orden, "--id", "no-esta"]), 2)
        archivo.write_text("{}\n")
        self.assertEqual(cmvl.main(orden), 2)


@unittest.skipUnless(os.environ.get("CMVL_CLI"), "sin CMVL_CLI no se prueba con la CLI de verdad")
class DeVerdad(unittest.TestCase):
    def test_un_caso_entero(self):
        casos, _ = catalogo.leer(RAIZ / "catalogo" / "piloto.jsonl")
        alanina = [uno for uno in casos if uno["nombre_comun"] == "L-alanine"]
        with tempfile.TemporaryDirectory() as carpeta:
            [resultado], _ = corrida.Corrida(os.environ["CMVL_CLI"], carpeta).correr(alanina)
            self.assertEqual(len(list((Path(carpeta) / "laminas").iterdir())), 2)
        malos = [c for c in resultado["comprobaciones"] if c["clase"] in cmvl.GRAVES]
        self.assertEqual((malos, {fila["clase"] for fila in resultado["geometria"]}), ([], {"correcto"}))


if __name__ == "__main__":
    unittest.main()
