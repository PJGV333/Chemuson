"""Que el laboratorio acuse lo que tiene que acusar. `python3 -m unittest discover tools/cmvl/pruebas`.

La CLI de mentira contesta bien salvo en lo que diga MENTIRA; así se comprueba cada clase de
fallo sin tocar ChemUSON. Con CMVL_CLI apuntando a la de verdad, corre también un caso real.
"""
import copy
import json
import os
import tempfile
import unittest
import unittest.mock
from pathlib import Path

from comun import RAIZ, ConCLI, caso, documento

import carpeta
import catalogo
import cmvl
import corrida
import geometria
import masas
import nomenclatura
import programa
import propiedades


class Esquema(unittest.TestCase):
    def test_un_caso_bueno_pasa_y_cada_defecto_se_dice(self):
        self.assertEqual(catalogo.errores(caso()), [])
        for cambio, dice in (({"esquema": 9}, "esquema"), ({"id": ""}, "id"), ({"raro": 1}, "desconocido"),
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
            return caso(id=inchi + "-" + smiles, referencias={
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


class Clases(ConCLI):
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

    def test_se_dice_en_que_etapa_cambia_la_molecula(self):
        for modo, mala in (("cambia", "primera limpieza"), ("cambia la segunda", "segunda limpieza"),
                           ("invierte", "primera limpieza"), ("invierte la segunda", "segunda limpieza")):
            [resultado], _ = self.correr(modo, caso(id="X-" + modo.replace(" ", "")))
            self.assertEqual(resultado["clase"], "incorrecto")
            for fila in resultado["geometria"]:
                self.assertEqual(next(e["etapa"] for e in fila["etapas"] if e["clase"] != "correcto"), mala, modo)
                self.assertFalse(fila["idempotente_quimica"])
        [resultado], _ = self.correr("reabre mal", caso(id="X-reabre"))
        self.assertEqual([(e["etapa"], e["clase"]) for e in resultado["etapas"]][0], ("guardar y reabrir", "incorrecto"))

    def test_lo_que_se_cuelga_se_mata_y_se_reintenta_lo_dicho(self):
        [resultado], _ = self.correr("cuelga", plazo=0.6)
        self.assertEqual(resultado["clase"], "timeout")
        self.assertEqual(self.ordenes().count("draw"), 2)

    def test_los_limites_de_memoria_y_de_disco_se_aplican(self):
        for nombre, modo, tope in (("MEMORIA", "come", 300 << 20), ("ARCHIVO", "escribe", 1 << 20)):
            with unittest.mock.patch.object(programa, nombre, tope):
                [resultado], _ = self.correr(modo, caso(id="X-" + modo))
            self.assertEqual(resultado["clase"], "error de ejecución", modo)

    def test_una_referencia_que_falta_no_es_un_acierto(self):
        [resultado], _ = self.correr("", caso(referencias={}))
        clases = {c["propiedad"]: c["clase"] for c in resultado["comprobaciones"]}
        self.assertEqual({clases[p] for p in propiedades.TABLA}, {"referencia ausente"})

    def test_la_orden_dice_con_su_codigo_como_fue(self):
        archivo = self.aqui / "c.jsonl"
        archivo.write_text(json.dumps(caso(), ensure_ascii=False) + "\n")
        orden = ["correr", str(archivo), "--cli", str(self.cli), "--salida", str(self.salida), "--sin-laminas"]
        for modo, codigo in (("miente", 1), ("incoherente", 1)):
            self.modo.write_text(modo)
            self.assertEqual(cmvl.main([*orden, "--semilla", str(len(modo))]), codigo)
        self.assertEqual(cmvl.main(["informe", str(self.salida)]), 1)
        self.assertEqual(cmvl.main([*orden, "--id", "no-esta"]), 2)
        self.assertEqual(cmvl.main([*orden[:3], "/no/existe", *orden[4:]]), 2)
        archivo.write_text("{}\n")
        self.assertEqual(cmvl.main(orden), 2)


class Reanudar(ConCLI):
    def setUp(self):
        super().setUp()
        self.casos = [caso(id=f"X-{n}", familia="pares" if n % 2 else "nones") for n in range(6)]

    def diario(self):
        return self.salida / "resultados.jsonl"

    def test_un_subconjunto_no_borra_lo_demas_y_lo_hecho_no_se_repite(self):
        self.assertEqual(self.correr("", *self.casos)[1], 6)
        for trozo in (self.casos[:1], self.casos[3:5], [c for c in self.casos if c["familia"] == "pares"],
                      self.casos[::-1], self.casos):
            self.assertEqual(self.correr("", *trozo)[1], 0)
        self.assertEqual([uno["id"] for uno in self.correr("", *self.casos)[0]], [c["id"] for c in self.casos])
        self.assertEqual(self.correr("", *self.casos, caso(id="X-9"))[1], 1)  # ampliar sólo corre lo nuevo
        self.assertEqual(len(self.correr("", *self.casos[:5])[0]), 5)         # quitar no estropea nada
        self.assertEqual(self.correr("", *self.casos)[1], 0)

    def test_lo_que_cambia_el_juicio_obliga_a_repetir_y_lo_demas_no(self):
        dado = {"valor": "C2H6O", "origen": "dado"}
        self.correr("", caso())
        for cambio, corre in (({"nombre_comun": "alcohol etílico"}, 0), ({"familia": "otra"}, 0), ({"notas": "x"}, 0),
                              ({"estado": "validado"}, 0), ({"tolerancias": {"masa_molar": 0.5}}, 1),
                              ({"referencias": {"formula": dado}}, 1),
                              ({"referencias": {"formula": {**dado, "origen": "modelo"}}}, 1),
                              ({"transformaciones": ["compactar"]}, 1),
                              ({"entrada": {"tipo": "smiles", "valor": "OCC"}}, 1)):
            antes, _ = self.correr("", caso())
            [resultado], corridos = self.correr("", caso(**cambio))
            self.assertEqual(corridos, corre, cambio)
            if cambio.get("familia"):
                self.assertEqual(resultado["familia"], "otra")  # y el informe usa lo nuevo
        self.correr("", caso())
        for como in ({"semilla": 2}, {"geometrica": False}, {"plazo": 7.0}, {"reintentos": 0}, {"laminas": 0}):
            self.assertEqual(self.correr("", caso(), **como)[1], 1, como)
            self.assertEqual(self.correr("", caso())[1], 1)
        for cita, corre in (("una", 1), ("otra", 0)):  # la cita no cambia el valor ni el origen
            self.assertEqual(self.correr("", caso(referencias={"formula": {**dado, "cita": cita}}))[1], corre)
        self.correr("", caso())
        self.cli.write_text(self.cli.read_text() + "# otro binario\n")
        self.assertEqual(self.correr("", caso())[1], 1)

    def test_cambia_el_contenido_del_cmsn_y_se_nota(self):
        uno = caso(entrada={"tipo": "cmsn", "valor": "m.cmsn"})
        (self.aqui / "m.cmsn").write_text(json.dumps(documento()))
        self.assertEqual((self.correr("", uno)[1], self.correr("", uno)[1]), (1, 0))
        (self.aqui / "m.cmsn").write_text(json.dumps(documento(elementos="CCN")))
        self.assertEqual(self.correr("", uno)[1], 1)

    def test_un_diario_danado_solo_pierde_lo_danado(self):
        self.correr("", *self.casos)
        entero = self.diario().read_bytes()
        lineas = entero.splitlines(keepends=True)
        en_medio = b"".join([*lineas[:2], lineas[2].replace(b"correcto", b"incorrec", 1), *lineas[3:]])
        for nombre, malo, repite in (("cortado", entero[:-40], 1), ("sin salto final", entero[:-1], 1),
                                     ("cambiado a mano", en_medio, 1), ("basura", b"\x00\xff{\n" + entero, 0),
                                     ("vacío", b"", 6)):
            self.diario().write_bytes(malo)
            resultados, corridos = self.correr("", *self.casos)
            self.assertEqual((corridos, len(resultados)), (repite, 6), nombre)
            self.assertEqual(self.correr("", *self.casos)[1], 0, nombre)

    def test_si_falta_o_cambia_un_archivo_se_repite_el_caso(self):
        self.correr("", *self.casos)
        [uno, otro, *_] = sorted((self.salida / "documentos").iterdir())
        uno.unlink()
        otro.write_text("{}")
        self.assertEqual(self.correr("", *self.casos)[1], 2)

    def test_un_fallo_del_equipo_no_se_reutiliza_y_uno_quimico_si(self):
        self.correr("muere", caso())
        self.assertEqual(self.correr("", caso())[0][0]["clase"], "correcto")
        self.correr("miente", caso(id="X-2"))
        self.assertEqual(self.correr("", caso(id="X-2"))[1], 0)

    def test_compactar_deja_lo_mismo_en_menos_sitio(self):
        for semilla in (1, 2, 3):
            self.correr("", *self.casos, semilla=semilla)
        antes = self.correr("", *self.casos, semilla=3)[0]
        self.assertEqual(carpeta.Diario(self.diario()).compactar(), 12)
        self.assertEqual(self.correr("", *self.casos, semilla=3), (antes, 0))

    def test_el_informe_no_cuenta_lo_caducado(self):
        archivo = self.aqui / "c.jsonl"
        casos = [caso(id=f"X-{n}", entrada={"tipo": "smiles", "valor": "C" * n}, referencias={}) for n in range(1, 5)]
        archivo.write_text("".join(json.dumps(c) + "\n" for c in casos))
        orden = ["correr", str(archivo), "--cli", str(self.cli), "--salida", str(self.salida)]

        def resumen():
            return json.loads((self.salida / "resumen.json").read_text())
        cmvl.main(orden)
        self.assertEqual((resumen()["casos"], resumen()["sin_resultado_vigente"]), (4, 0))
        cmvl.main([*orden, "--solo", "1"])
        self.assertEqual(resumen()["casos"], 4)
        cmvl.main([*orden, "--solo", "1", "--semilla", "2"])
        self.assertEqual((resumen()["casos"], resumen()["sin_resultado_vigente"]), (1, 3))


class Propiedades(unittest.TestCase):
    def ver(self, nombre, esperado, visto, **mas):
        uno = caso(referencias={nombre: {"valor": esperado, "origen": "dado"},
                                **{k: {"valor": v, "origen": "dado"} for k, v in mas.items()}})
        return next(c for c in corrida.comparar(uno, {nombre: visto}, None, mas.get("masa_monoisotopica"))
                    if c["propiedad"] == nombre)["clase"]

    def test_todo_lo_que_admite_el_esquema_tiene_su_fila(self):
        self.assertEqual(set(propiedades.TABLA), set(catalogo.DATOS))
        filas = propiedades.matriz()
        self.assertEqual([f["propiedad"] for f in filas], list(propiedades.TABLA))
        for fila in filas:
            self.assertTrue(fila["se_compara"] or fila["observacion"], fila)

    def test_cada_dato_se_compara_de_verdad(self):
        for nombre, bueno, malo in (
                ("formula", "H10CuO9S", "H10CuO8S"), ("carga", 1, -1), ("atomos_pesados", 3, 4), ("atomos_totales", 9, 8),
                ("enlaces", 2, 3), ("componentes", 1, 2), ("inchi", "a", "b"), ("inchikey", "a", "b"),
                ("masa_molar", 46.07, 46.2), ("masa_monoisotopica", 46.0419, 46.05),
                ("analisis_elemental", {"C": 52.14, "H": 47.86}, {"C": 52.0, "H": 48.0}),
                ("distribucion_isotopica", [[46.04, 100.0], [47.045, 2.2]], [[46.04, 100.0], [47.045, 5.0]]),
                ("centros_definidos", 2, 1), ("dobles_definidos", 1, 0)):
            self.assertEqual((self.ver(nombre, bueno, bueno), self.ver(nombre, bueno, malo)), ("correcto", "incorrecto"), nombre)
        # Otro catálogo de grupos u otra cuenta de sitios: lo mira una persona, pero no se calla.
        for nombre, bueno, malo in (("grupos_funcionales", ["a", "b"], ["a"]), ("sistemas_de_anillos", [2], [1, 1]),
                                    ("centros_sin_definir", 0, 1)):
            self.assertEqual((self.ver(nombre, bueno, bueno), self.ver(nombre, bueno, malo)), ("correcto", propiedades.REVISAR))
        self.assertEqual(self.ver("formula", "CuSO4.5H2O", "H10CuO9S"), "referencia no fiable")
        self.assertEqual(self.ver("formula", "C7H7+", "C7H5+"), "incorrecto")  # la carga no se lleva una cifra
        self.assertEqual((propiedades.elementos("O4S-2"), propiedades.elementos("O4S 2-")), ({"O": 4, "S": 1},) * 2)
        self.assertEqual(self.ver("formula", "O9SCuH10", "H10CuO9S"), "correcto")
        self.assertEqual(self.ver("carga", 0, None), "indeterminado")

    def test_un_monton_de_letras_es_solo_una_comprobacion_parcial(self):
        self.assertEqual(self.ver("configuraciones", ["R", "S"], ["S", "R"]), "coincidencia parcial")
        self.assertEqual(self.ver("configuraciones", ["R", "S"], ["R", "R"]), "incorrecto")

    def test_mz_solo_se_juzga_sabiendo_de_que_especie_es(self):
        self.assertEqual(self.ver("mz", 100.0, 200.0), "referencia no fiable")
        self.assertEqual(self.ver("mz", 100.0, 200.0, especie_ionica="dibujada"), "incorrecto")
        self.assertEqual(self.ver("mz", 100.0, None, especie_ionica="dibujada"), "incorrecto")
        self.assertEqual(self.ver("mz", 100.0, 100.0004, especie_ionica="dibujada"), "correcto")
        cafeina = 194.080376
        self.assertEqual(self.ver("mz", 195.0877, None, especie_ionica="[M+H]+", masa_monoisotopica=cafeina), "capacidad no implementada")
        # La referencia también se revisa: sumar un átomo de H en vez de un protón se nota.
        self.assertEqual(self.ver("mz", 195.0977, None, especie_ionica="[M+H]+", masa_monoisotopica=cafeina), "referencia no fiable")
        self.assertEqual(self.ver("mz", 195.0877, None, especie_ionica="[M+H]-", masa_monoisotopica=cafeina), "referencia no fiable")
        self.assertTrue(catalogo.errores(caso(esquema=2, referencias={"mz": {"valor": 1.0, "origen": "dado"}})))

    def test_masas_de_los_aductos(self):
        glucosa = 180.063388  # C6H12O6; los m/z son los tabulados corrientes, con la masa del electrón
        for especie, mz in (("[M+H]+", 181.0707), ("[M-H]-", 179.0561), ("[M+Na]+", 203.0526), ("[M+K]+", 219.0265),
                            ("[M+NH4]+", 198.0972), ("[M+Cl]-", 215.0328), ("[M+HCOO]-", 225.0616), ("[M+2H]2+", 91.0390),
                            ("[M-2H]2-", 89.0244), ("[M]+•", 180.0628), ("[M]-•", 180.0639)):
            self.assertAlmostEqual(masas.mz(glucosa, especie), mz, 4, especie)
        for mala in ("[M+H]", "[M+H]2+", "[M+2H]+", "[M-H]+", "[M]+", "[M+Xx]+", "[2M+H]+", "M+H", "[M+H]+•"):
            self.assertIsNone(masas.mz(glucosa, mala), mala)


class Nombres(unittest.TestCase):
    def test_un_texto_distinto_no_es_un_error(self):
        referencia = nomenclatura.Referencia()

        def ver(nuestro, suyo, entrada="C[C@H](O)CC", leidos=None, elementos=("C", "H", "O"), componentes=1):
            return nomenclatura.categoria(nuestro, suyo, elementos, componentes, entrada, leidos, referencia)[0]
        self.assertEqual(ver("a", "a"), "coincidente")
        self.assertEqual(ver("a", "b"), "no evaluado")
        self.assertEqual(ver(None, "b"), "ausente")
        self.assertEqual(ver(None, "b", elementos=("C", "Fe")), "familia fuera de cobertura")
        self.assertEqual(ver(None, "b", componentes=2), "familia fuera de cobertura")
        if not referencia.version:
            self.skipTest("lo demás necesita RDKit")
        self.assertEqual(ver("a", "b", leidos={}), "ambiguo")
        self.assertEqual(ver("a", None, leidos={}), "referencia insuficiente")
        for smiles, categoria in (("CC[C@@H](C)O", "estructuralmente incorrecto"), ("CC[C@H](C)O", "variante potencialmente válida"),
                                  ("CCC(C)O", "nombre incompleto"), ("CCCCO", "estructuralmente incorrecto")):
            self.assertEqual(ver("a", "b", leidos={"a": smiles}), categoria, smiles)
        avisado = nomenclatura.categoria("a", "b", ("C",), 1, "CCO", {"a": "CC"}, referencia, ["algún sustituyente"])
        self.assertEqual(avisado[0], "nombre incompleto")


@unittest.skipUnless(os.environ.get("CMVL_CLI"), "sin CMVL_CLI no se prueba con la CLI de verdad")
class DeVerdad(unittest.TestCase):
    def test_un_caso_entero(self):
        casos, _ = catalogo.leer(RAIZ / "catalogo" / "piloto.jsonl")
        alanina = [uno for uno in casos if uno["nombre_comun"] == "L-alanine"]
        with tempfile.TemporaryDirectory() as carpeta:
            with corrida.Corrida(os.environ["CMVL_CLI"], carpeta) as prueba:
                prueba.correr(alanina)
                [resultado] = prueba.resultados(alanina)
            self.assertEqual(len(list((Path(carpeta) / "laminas").iterdir())), 2)
        malos = [c for c in resultado["comprobaciones"] if c["clase"] in cmvl.GRAVES]
        self.assertEqual((malos, {fila["clase"] for fila in (*resultado["geometria"], *resultado["etapas"])}),
                         ([], {"correcto"}))

    def test_cada_trampa_salta_donde_tiene_que_saltar(self):
        casos, problemas = catalogo.leer(RAIZ / "catalogo" / "trampas.jsonl")
        self.assertEqual((problemas, len(casos)), ([], 4))
        with tempfile.TemporaryDirectory() as carpeta, corrida.Corrida(
                os.environ["CMVL_CLI"], carpeta, geometrica=False) as prueba:
            if not prueba.referencia.version:
                self.skipTest("dos de las trampas necesitan RDKit")
            prueba.correr(casos)
            malas = {uno["id"]: [(c["propiedad"], c["clase"]) for c in uno["comprobaciones"]
                                 if c["clase"] in ("incorrecto", propiedades.REVISAR)]
                     for uno in prueba.resultados(casos)}
        for ident, propiedad, clase in (("TRAMPA-1", "smiles_isomerico", "incorrecto"), ("TRAMPA-2", "mz", "incorrecto"),
                                        ("TRAMPA-3", "formula", propiedades.REVISAR),
                                        ("TRAMPA-4", "smiles_isomerico", "incorrecto")):
            self.assertIn((propiedad, clase), malas[ident])


if __name__ == "__main__":
    unittest.main()
