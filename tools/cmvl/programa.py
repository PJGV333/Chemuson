"""Llamar a la CLI de ChemUSON con límites, y al RDKit de referencia si lo hay."""
import json
import os
import resource
import signal
import subprocess
import tempfile
import threading
import time
from pathlib import Path

MEMORIA = 4 << 30


class Fallo(Exception):
    """La orden no dio una respuesta utilizable. `clase` es la del informe."""

    def __init__(self, clase, detalle, codigo=None):
        super().__init__(detalle)
        self.clase, self.detalle, self.codigo = clase, detalle, codigo


class ChemUSON:
    def __init__(self, ruta, plazo=20.0, reintentos=1):
        self.ruta, self.plazo, self.reintentos = str(Path(ruta).resolve()), plazo, reintentos
        self.medidas = []

    def crudo(self, *args):
        """Una ejecución: código, JSON, milisegundos y kB de pico. Mata al grupo si se pasa."""
        with tempfile.TemporaryFile() as salida, tempfile.TemporaryFile() as error:
            inicio = time.monotonic()
            hijo = subprocess.Popen(
                [self.ruta, *map(str, args), "--quiet"], stdin=subprocess.DEVNULL, stdout=salida, stderr=error,
                start_new_session=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (MEMORIA,) * 2))
            pasado = threading.Event()

            def matar():
                pasado.set()
                try:
                    os.killpg(hijo.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            reloj = threading.Timer(self.plazo, matar)
            reloj.start()
            _, estado, uso = os.wait4(hijo.pid, 0)
            reloj.cancel()
            hijo.returncode = os.waitstatus_to_exitcode(estado)
            ms = (time.monotonic() - inicio) * 1000
            salida.seek(0)
            texto = salida.read().decode("utf-8", "replace")
        if pasado.is_set():
            raise Fallo("timeout", f"{args[0]}: más de {self.plazo:g} s")
        try:
            datos = json.loads(texto)
        except ValueError:
            raise Fallo("error de ejecución", f"{args[0]}: código {hijo.returncode} y sin JSON", hijo.returncode)
        self.medidas.append((args[0], ms, uso.ru_maxrss))
        return hijo.returncode, datos, ms, uso.ru_maxrss

    def orden(self, *args):
        """El resultado de una orden que tiene que salir bien. Sólo se reintenta lo que pudo ser del
        equipo —plazo, muerte sin respuesta—, y las veces dichas: un error químico no cambia."""
        for intento in range(self.reintentos + 1):
            try:
                codigo, datos, ms, kb = self.crudo(*args)
                break
            except Fallo:
                if intento == self.reintentos:
                    raise
        if codigo == 0 and datos.get("ok"):
            return {**datos["result"], "_ms": ms, "_kb": kb}
        error = datos.get("error") or {}
        clase = {2: "entrada no válida", 3: "entrada no válida", 4: "capacidad no implementada"}.get(
            codigo, "error de ejecución")
        raise Fallo(clase, f"{args[0]}: {error.get('code')}: {error.get('message')}", codigo)


class Referencia:
    """RDKit, si está. Es otro cálculo, no una referencia independiente: ChemUSON lo lleva dentro."""

    def __init__(self):
        try:
            from rdkit import Chem, RDLogger, rdBase
            from rdkit.Chem import Descriptors, rdCIPLabeler, rdMolDescriptors
        except ImportError:
            self.version = None
            return
        RDLogger.DisableLog("rdApp.*")
        self.version = rdBase.rdkitVersion
        self.Chem, self.D, self.R, self.C = Chem, Descriptors, rdMolDescriptors, rdCIPLabeler

    def mirar(self, smiles):
        if not self.version:
            return None
        mol = self.Chem.MolFromSmiles(smiles)
        return self.datos(mol) if mol else None

    def del_mol(self, bloque):
        if not self.version:
            return None
        mol = self.Chem.MolFromMolBlock(bloque)
        return self.datos(mol) if mol else None

    def datos(self, mol):
        letras = None
        try:
            self.C.AssignCIPLabels(mol, maxRecursiveIterations=1_250_000)
            letras = sorted(cosa.GetProp("_CIPCode") for cosas in (mol.GetAtoms(), mol.GetBonds())
                            for cosa in cosas if cosa.HasProp("_CIPCode"))
        except Exception:  # noqa: BLE001 — RDKit lanza tipos propios al agotar su límite
            pass
        inchi = self.Chem.MolToInchi(mol)
        return {"smiles_isomerico": self.Chem.MolToSmiles(mol), "formula": self.R.CalcMolFormula(mol),
                "carga": self.Chem.GetFormalCharge(mol), "masa_molar": self.D.MolWt(mol),
                "masa_monoisotopica": self.R.CalcExactMolWt(mol), "atomos_pesados": mol.GetNumHeavyAtoms(),
                "componentes": len(self.Chem.GetMolFrags(mol)), "inchi": inchi,
                "inchikey": self.Chem.InchiToInchiKey(inchi) if inchi else "", "configuraciones": letras}
