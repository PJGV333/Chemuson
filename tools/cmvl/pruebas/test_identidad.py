"""Los controles del comparador: lo que tiene que ver distinto, lo que tiene que ver igual y lo que
tiene que negarse a decidir. Los primeros no necesitan nada; las baterías de permutaciones usan RDKit."""
import copy
import itertools
import random
import unittest

import comun  # noqa: F401 — pone la ruta

import identidad as I

try:
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
except ImportError:
    Chem = None


def doc(atomos, enlaces, **campos):
    """`doc("C C O", "1-2 2=3")`. `campos` pone datos a un átomo: `_1={"charge": 1}`."""
    ordenes = {"-": 1, "=": 2, "#": 3}
    out = {"model": {"atoms": [{"id": n, "element": e, "x": 40.0 * n, "y": 0.0, "charge": 0, **campos.get(f"_{n}", {})}
                               for n, e in enumerate(atomos.split(), 1)], "bonds": []}}
    for n, texto in enumerate(enlaces.split(), 1):
        signo = next(s for s in ordenes if s in texto)
        a, b = map(int, texto.split(signo))
        out["model"]["bonds"].append({"id": 100 + n, "a1_id": a, "a2_id": b, "order": ordenes[signo], "style": "plain",
                                      **campos.get(f"b{n}", {})})
    return out


def con(documento, **letras):
    """El grafo con letras puestas a mano: `_2="R"` en un átomo, `e2_3="E"` en un enlace."""
    grafo = I.de_documento(documento)
    for donde, letra in letras.items():
        if donde.startswith("e"):
            grafo.letras["enlace", frozenset(map(int, donde[1:].split("_")))] = letra
        else:
            grafo.letras["atomo", int(donde[1:])] = letra
    return grafo


def renumerar(documento, azar):
    nuevo = copy.deepcopy(documento)
    ids = [a["id"] for a in nuevo["model"]["atoms"]]
    otros = dict(zip(ids, azar.sample(range(1000, 1000 + 3 * len(ids)), len(ids))))
    for a in nuevo["model"]["atoms"]:
        a["id"] = otros[a["id"]]
    for b in nuevo["model"]["bonds"]:
        b["a1_id"], b["a2_id"] = otros[b["a1_id"]], otros[b["a2_id"]]
        if b.get("donor_atom_id"):
            b["donor_atom_id"] = otros[b["donor_atom_id"]]
    azar.shuffle(nuevo["model"]["atoms"])
    azar.shuffle(nuevo["model"]["bonds"])
    return nuevo


ETANOL = doc("C C O", "1-2 2-3")
BENCENO = doc("C C C C C C", "1=2 2-3 3=4 4-5 5=6 6-1")


class Juicios(unittest.TestCase):
    def ver(self, uno, otro, veredicto, detalle=""):
        grafos = [x if isinstance(x, I.Grafo) else I.de_documento(x) for x in (uno, otro)]
        for a, b in (grafos, grafos[::-1]):
            salida = I.comparar(a, b)
            self.assertEqual(salida["veredicto"], veredicto, salida)
        self.assertIn(detalle, I.comparar(*grafos)["detalle"])
        return I.comparar(*grafos)

    def test_lo_que_es_otra_molecula(self):
        acido = doc("C C O O", "1-2 2=3 2-4")
        for nombre, uno, otro in (
                ("etanol y éter dimetílico", ETANOL, doc("C O C", "1-2 2-3")),
                ("H y D", ETANOL, doc("C C O H", "1-2 2-3 1-4", _4={"isotope": 2})),
                ("D y T", doc("C H", "1-2", _2={"isotope": 2}), doc("C H", "1-2", _2={"isotope": 3})),
                ("un H dibujado y un D", doc("C H", "1-2"), doc("C H", "1-2", _2={"isotope": 2})),
                ("carbono 13", ETANOL, doc("C C O", "1-2 2-3", _1={"isotope": 13})),
                ("neutro y catión", doc("C N", "1-2"), doc("C N", "1-2", _2={"charge": 1})),
                ("ácido y carboxilato", acido, doc("C C O O", "1-2 2=3 2-4", _4={"charge": -1})),
                ("radical y capa cerrada", ETANOL, doc("C C O", "1-2 2-3", _1={"radical_electrons": 1})),
                ("carbeno y metilo", doc("C C", "1-2", _1={"radical_electrons": 2}),
                 doc("C C", "1-2", _1={"radical_electrons": 1})),
                ("doble y simple", doc("C C", "1=2"), doc("C C", "1-2")),
                ("sal y ácido", doc("Na Cl", "", _1={"charge": 1}, _2={"charge": -1}), doc("Na Cl", "1-2")),
                ("un componente de más", ETANOL, doc("C C O O", "1-2 2-3")),
                ("R1 y R2", doc("C R1", "1-2"), doc("C R2", "1-2")),
                ("Me y Et sin expandir", doc("C Me", "1-2"), doc("C Et", "1-2")),
                ("la dativa al revés", doc("N B", "1-2", b1={"style": "coordination", "donor_atom_id": 1}),
                 doc("N B", "1-2", b1={"style": "coordination", "donor_atom_id": 2})),
                ("dativa y covalente", doc("N B", "1-2", b1={"style": "coordination", "donor_atom_id": 1}), doc("N B", "1-2")),
                ("puente de hidrógeno y nada", doc("O O", "1-2", b1={"style": "interaction"}), doc("O O", "")),
                ("hidrógeno declarado de más", doc("P C", "1-2"), doc("P C", "1-2", _1={"explicit_h": 4})),
                ("orto y meta", doc("C C C C C C Cl Cl", "1=2 2-3 3=4 4-5 5=6 6-1 1-7 2-8"),
                 doc("C C C C C C Cl Cl", "1=2 2-3 3=4 4-5 5=6 6-1 1-7 3-8")),
                ("decalina y ciclodecilo", doc("C C C C C C", "1-2 2-3 3-1 4-5 5-6 6-4"),
                 doc("C C C C C C", "1-2 2-3 3-4 4-5 5-6 6-1"))):
            with self.subTest(nombre):
                self.ver(uno, otro, I.DISTINTA)

    def test_lo_que_es_la_misma(self):
        movido = copy.deepcopy(ETANOL)
        for a in movido["model"]["atoms"]:
            a["x"], a["y"], a["label_scale"], a["is_explicit"] = 3 * a["y"], a["x"], 2.0, True
        movido["model"]["bonds"][0].update(color="#ff0000", stroke_px=3.0, length_px=80.0)
        self.assertEqual(self.ver(ETANOL, movido, I.GRAFICA)["nivel"], "directa")
        for nombre, uno, otro, nivel in (
                ("H dibujados", ETANOL, doc("C C O H H", "1-2 2-3 1-4 3-5"), None),
                ("H declarados como estaban", ETANOL, doc("C C O", "1-2 2-3", _1={"explicit_h": 3}), "normalizada"),
                ("dos formas de Kekulé", BENCENO, doc("C C C C C C", "1-2 2=3 3-4 4=5 5-6 6=1"), None),
                ("otra numeración", ETANOL, renumerar(ETANOL, random.Random(1)), "correspondencia"),
                ("una sal en otro orden", doc("Na Cl", "", _1={"charge": 1}, _2={"charge": -1}),
                 doc("Cl Na", "", _1={"charge": -1}, _2={"charge": 1}), "correspondencia"),
                ("dos fragmentos", doc("C O C C", "1-2 3-4"), doc("C C C O", "1-2 3-4"), "correspondencia"),
                ("la misma abreviatura", doc("C R1 R2", "1-2 1-3"), doc("C R2 R1", "1-2 1-3"), "correspondencia")):
            with self.subTest(nombre):
                salida = self.ver(uno, otro, I.EQUIVALENTE)
                if nivel:
                    self.assertEqual(salida["nivel"], nivel)

    def test_kekule_solo_vale_en_ciclos_de_4n_mas_2(self):
        # En un sustituido dos formas de Kekulé no son una renumeración: ahí se ve la regla.
        orto = doc("C C C C C C Cl Br", "1=2 2-3 3=4 4-5 5=6 6-1 1-7 2-8")
        otra = doc("C C C C C C Cl Br", "1-2 2=3 3-4 4=5 5-6 6=1 1-7 2-8")
        self.assertEqual(self.ver(orto, otra, I.EQUIVALENTE)["nivel"], "Kekulé")
        # El ciclobutadieno sustituido tiene dos isómeros de verdad, y no tiene 4n+2.
        self.ver(doc("C C C C Cl Br", "1=2 2-3 3=4 4-1 1-5 2-6"), doc("C C C C Cl Br", "1-2 2=3 3-4 4=1 1-5 2-6"), I.DISTINTA)
        # Dobles que cambian de sitio en una cadena: otro compuesto, aunque la fórmula cuadre.
        self.ver(doc("C C C C O", "1=2 2-3 3-4 4-5"), doc("C C C C O", "1-2 2=3 3-4 4-5"), I.DISTINTA)

    def test_lo_que_no_se_puede_demostrar_se_queda_sin_decidir(self):
        self.ver(ETANOL, doc("C C O", "1-2 2-3", _1={"campo_nuevo": 7}), I.INCOMPLETA, "campo_nuevo")
        self.ver(doc("C Ph", "1-2"), doc("C C C C C C C", "1-2 2=3 3-4 4=5 5-6 6=7 7-2"), I.FUERA)
        sin_ordenes = doc("C C C C C C", "1-2 2-3 3-4 4-5 5-6 6-1", **{f"b{n}": {"is_aromatic": True} for n in range(1, 7)})
        self.ver(BENCENO, sin_ordenes, I.INCOMPLETA)
        self.ver(doc("C C O", "1-2 2-3", _1={"explicit_h": 2}), doc("C C O", "1-2 2-3", _1={"explicit_h": 3}), I.INCOMPLETA,
                 "declarados")

    def test_agotar_la_busqueda_no_es_un_acierto(self):
        malla = doc(" ".join(["C"] * 12), " ".join(f"{a}-{b}" for a, b in itertools.combinations(range(1, 13), 2) if (a + b) % 2))
        antes, I.ESFUERZO = I.ESFUERZO, 3
        self.addCleanup(setattr, I, "ESFUERZO", antes)
        with self.assertRaises(I.Agotado):
            next(I.correspondencias(I.de_documento(malla), I.de_documento(malla), esfuerzo=3))

    def test_estereo(self):
        cadena = doc("F C C C Cl", "1-2 2-3 3-4 4-5", )
        self.ver(con(cadena, _2="R"), con(cadena, _2="S"), I.ESTEREO, "enantiómeros")
        salida = self.ver(con(cadena, _2="R", _3="R"), con(cadena, _2="R", _3="S"), I.ESTEREO, "otra configuración")
        self.assertFalse(salida["estereo"]["enantiomeros"])
        self.assertEqual(salida["estereo"]["modificadas"], [["atomo", 3, "R", "S"]])
        perdida = I.comparar(con(cadena, _2="R", _3="R"), con(cadena, _2="R"))
        self.assertEqual((perdida["detalle"], perdida["estereo"]["perdidas"]), ("configuración perdida", [["atomo", 3, "R"]]))
        self.assertEqual(I.comparar(con(cadena, _2="R"), con(cadena, _2="R", _3="R"))["detalle"], "configuración añadida")
        buteno = doc("C C C C", "1-2 2=3 3-4")
        salida = self.ver(con(buteno, e2_3="E"), con(buteno, e2_3="Z"), I.ESTEREO, "otra configuración")
        self.assertFalse(salida["estereo"]["enantiomeros"])

    def test_las_mismas_letras_en_otro_sitio_no_son_lo_mismo(self):
        # Asimétrica: cambiar R y S de sitio da el enantiómero. Es la observación C de la auditoría.
        asimetrica = doc("F C C C Cl", "1-2 2-3 3-4 4-5")
        self.ver(con(asimetrica, _2="R", _3="S"), con(asimetrica, _2="S", _3="R"), I.ESTEREO, "enantiómeros")
        # Simétrica: ese mismo cambio es la misma meso, vista del otro lado.
        meso = doc("C C C C O O", "1-2 2-3 3-4 2-5 3-6")
        self.ver(con(meso, _2="R", _3="S"), con(meso, _2="S", _3="R"), I.EQUIVALENTE)
        # Y una sola correspondencia para todo: aquí cada mitad cuadra por separado, y juntas no.
        largo = doc("C C C C C C O O O O", "1-2 2-3 3-4 4-5 5-6 2-7 3-8 4-9 5-10")
        self.ver(con(largo, _2="R", _3="R", _4="S", _5="R"), con(largo, _2="R", _3="S", _4="R", _5="R"), I.EQUIVALENTE)
        self.ver(con(largo, _2="R", _3="R", _4="S", _5="S"), con(largo, _2="R", _3="S", _4="R", _5="S"), I.ESTEREO)

    def test_no_todas_las_letras_se_reflejan_igual(self):
        self.assertEqual(I.espejo({1: "R", 2: "s", 3: "E", 4: "M", 5: "z", 6: "seqCis"}),
                         {1: "S", 2: "s", 3: "E", 4: "P", 5: "e", 6: "seqCis"})
        triol = doc("C C C C C O O O", "1-2 2-3 3-4 4-5 2-6 3-7 4-8")
        self.ver(con(triol, _2="R", _3="s", _4="S"), con(triol, _2="S", _3="s", _4="R"), I.EQUIVALENTE)
        self.ver(con(triol, _2="R", _3="s", _4="S"), con(triol, _2="R", _3="r", _4="S"), I.ESTEREO, "otra configuración")

    def test_un_sitio_sin_decidir_no_deja_la_comparacion_completa(self):
        uno, otro = con(ETANOL), con(ETANOL)
        otro.pendientes.add(("atomo", 2))
        self.assertFalse(I.comparar(uno, otro)["estereo"]["completa"])
        self.assertTrue(I.comparar(uno, con(ETANOL))["estereo"]["completa"])


MOLECULAS = {
    "asimétrica": "C[C@H](O)[C@@H](N)CC(=O)O", "meso tartárico": "O[C@@H]([C@@H](O)C(=O)O)C(=O)O",
    "hexitol": "OC[C@@H](O)[C@H](O)[C@@H](O)[C@@H](O)CO", "meso galactitol": "OC[C@@H](O)[C@H](O)[C@H](O)[C@@H](O)CO",
    "glucosa": "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "inositol": "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@H](O)[C@@H]1O",
    "colesterol": "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    "trueque E y Z": "C/C=C/C(O)/C=C\\C", "ciclohexanos": "C[C@H]1CC[C@@H](C)CC1",
    "BINOL en corona": "C1COc2ccc3ccccc3c2-c2c(OCCOCCO1)ccc1ccccc21", "dos fragmentos": "C[C@H](N)C(=O)O.C[C@@H](O)CC",
    "crown quiral": "C[C@H]1CO[C@@H](C)CO[C@H](C)CO[C@@H](C)CO1"}


@unittest.skipUnless(Chem, "sin RDKit")
class ContraRDKit(unittest.TestCase):
    """La estereoquímica de verdad es la del SMILES canónico: el comparador tiene que decir lo mismo."""

    def grafo(self, mol):
        rdCIPLabeler.AssignCIPLabels(mol)
        return I.de_rdkit(mol, Chem)

    def test_trueques_deliberados(self):
        juicios = 0
        for nombre, smiles in MOLECULAS.items():
            base = Chem.MolFromSmiles(smiles)
            centros = [a.GetIdx() for a in base.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
            dobles = [b.GetIdx() for b in base.GetBonds() if b.GetStereo() != Chem.BondStereo.STEREONONE]
            azar = random.Random(nombre)
            todas = [*[(c, 0) for c in centros], *[(d, 1) for d in dobles]]
            elecciones = [[], todas, *([x] for x in todas), *(azar.sample(todas, azar.randint(1, len(todas))) for _ in range(6) if todas)]
            suyo = self.grafo(Chem.Mol(base))
            for elegidos in elecciones:
                otra = Chem.Mol(base)
                for donde, doble in elegidos:
                    if doble:
                        enlace = otra.GetBondWithIdx(donde)
                        enlace.SetStereo(Chem.BondStereo.STEREOZ if enlace.GetStereo() == Chem.BondStereo.STEREOE
                                         else Chem.BondStereo.STEREOE)
                    else:
                        otra.GetAtomWithIdx(donde).InvertChirality()
                orden = list(range(otra.GetNumAtoms()))
                azar.shuffle(orden)
                otra = Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RenumberAtoms(otra, orden), canonical=False))
                misma = Chem.CanonSmiles(smiles) == Chem.CanonSmiles(Chem.MolToSmiles(otra))
                salida = I.comparar(suyo, self.grafo(otra))
                juicios += 1
                with self.subTest(f"{nombre} {elegidos}"):
                    self.assertEqual(salida["veredicto"] in I.IGUALES, misma, salida)
        self.assertGreater(juicios, 100)

    def test_una_numeracion_al_azar_no_cambia_nada_ni_un_atomo_cambiado_se_escapa(self):
        for nombre, smiles in MOLECULAS.items():
            mol, azar = Chem.MolFromSmiles(smiles), random.Random(nombre)
            suyo = self.grafo(Chem.Mol(mol))
            for _ in range(3):
                orden = list(range(mol.GetNumAtoms()))
                azar.shuffle(orden)
                self.assertIn(I.comparar(suyo, self.grafo(Chem.RenumberAtoms(mol, orden)))["veredicto"], I.IGUALES, nombre)
                otra = Chem.RWMol(mol)
                atomo = otra.GetAtomWithIdx(azar.randrange(otra.GetNumAtoms()))
                atomo.SetIsotope(atomo.GetIsotope() + 17)
                otra = otra.GetMol()
                Chem.SanitizeMol(otra)
                self.assertEqual(I.comparar(suyo, self.grafo(otra))["veredicto"], I.DISTINTA, nombre)

    def test_lo_que_un_smiles_no_dice_no_se_le_reclama(self):
        agua_pesada = I.sin_isotopos(self.grafo(Chem.MolFromSmiles("[2H]O[2H]")))
        self.assertIn(I.comparar(self.grafo(Chem.MolFromSmiles("O")), agua_pesada)["veredicto"], I.IGUALES)
        self.assertEqual(I.comparar(self.grafo(Chem.MolFromSmiles("O")), self.grafo(Chem.MolFromSmiles("[2H]O[2H]")))["veredicto"], I.DISTINTA)
        self.assertIn(I.comparar(self.grafo(Chem.MolFromSmiles("[Cu+2]")), I.de_documento(doc("Cu", "", _1={"charge": 2})))["veredicto"], I.IGUALES)
        self.assertEqual(I.comparar(self.grafo(Chem.MolFromSmiles("[CH3]")), self.grafo(Chem.MolFromSmiles("C")))["veredicto"], I.DISTINTA)


if __name__ == "__main__":
    unittest.main()
