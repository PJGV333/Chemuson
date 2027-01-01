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

import identidad

MEMORIA = 4 << 30
ARCHIVO = 256 << 20  # lo más que puede escribir una orden


class Fallo(Exception):
    """La orden no dio una respuesta utilizable. `clase` es la del informe."""

    def __init__(self, clase, detalle, codigo=None):
        super().__init__(detalle)
        self.clase, self.detalle, self.codigo = clase, detalle, codigo


class Cancelado(BaseException):
    """La corrida se está cerrando: lo que quedaba a medias no es un resultado."""


def _limitar(pid, plazo):
    """Desde fuera y no con `preexec_fn`, que en un programa con hilos puede dejar al hijo bloqueado antes de
    arrancar, y con él a quien espera. El de procesador es por si el laboratorio muere sin poder matarlo."""
    try:
        for cual, cuanto in ((resource.RLIMIT_CPU, int(4 * plazo) + 10), (resource.RLIMIT_AS, MEMORIA),
                             (resource.RLIMIT_FSIZE, ARCHIVO)):
            resource.prlimit(pid, cual, (cuanto, cuanto))
    except ProcessLookupError:
        pass  # ya acabó


class ChemUSON:
    def __init__(self, ruta, plazo=20.0, reintentos=1):
        self.ruta, self.plazo, self.reintentos = str(Path(ruta).resolve()), plazo, reintentos
        self._vivos, self._cerrojo, self._cerrado = set(), threading.Lock(), False

    def cerrar(self):
        """Mata lo que siga corriendo. Los hijos van en su propia sesión: un Ctrl-C no les llega."""
        with self._cerrojo:
            self._cerrado = True
            for pid in self._vivos:
                try:
                    os.killpg(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass

    def crudo(self, *args):
        """Una ejecución: código, JSON, milisegundos y kB de pico. Mata al grupo si se pasa."""
        with tempfile.TemporaryFile() as salida, tempfile.TemporaryFile() as error:
            inicio = time.monotonic()
            with self._cerrojo:  # para que cerrar no se cruce con una orden que está naciendo
                if self._cerrado:
                    raise Cancelado
                hijo = subprocess.Popen(
                    [self.ruta, *map(str, args), "--quiet"], stdin=subprocess.DEVNULL, stdout=salida, stderr=error,
                    start_new_session=True)
                _limitar(hijo.pid, self.plazo)
                self._vivos.add(hijo.pid)
            pasado = threading.Event()

            def matar():
                pasado.set()
                try:
                    os.killpg(hijo.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            reloj = threading.Timer(self.plazo, matar)
            reloj.start()
            os.waitid(os.P_PID, hijo.pid, os.WEXITED | os.WNOWAIT)  # acabó, pero su número sigue siendo suyo
            reloj.cancel()
            reloj.join()
            with self._cerrojo:
                self._vivos.discard(hijo.pid)
            _, estado, uso = os.wait4(hijo.pid, 0)
            if self._cerrado:
                raise Cancelado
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


def reponer_ctrl_c():
    """RDKit pone su manejador de Ctrl-C al calcular las letras CIP y no devuelve el que había: desde ahí la
    corrida no se podría cancelar. Sólo lo puede reponer el hilo principal; en otro no hace nada."""
    if threading.current_thread() is threading.main_thread():
        signal.signal(signal.SIGINT, signal.getsignal(signal.SIGINT))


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
        mol = self.leer(smiles)
        return self.datos(mol) if mol else None

    def leer(self, smiles):
        return self.Chem.MolFromSmiles(smiles) if self.version else None

    def grafo(self, mol):
        """La molécula con sus letras, como la entiende `identidad`. `completa` es falso si no las pudo dar."""
        completa = self._letras(mol) is not None
        return identidad.de_rdkit(mol, self.Chem), completa

    def del_mol(self, bloque):
        if not self.version:
            return None
        mol = self.Chem.MolFromMolBlock(bloque)
        return self.datos(mol) if mol else None

    def _letras(self, mol):
        try:
            self.C.AssignCIPLabels(mol, maxRecursiveIterations=1_250_000)
        except Exception:  # noqa: BLE001 — RDKit lanza tipos propios al agotar su límite
            return None
        finally:
            reponer_ctrl_c()
        return sorted(cosa.GetProp("_CIPCode") for cosas in (mol.GetAtoms(), mol.GetBonds())
                      for cosa in cosas if cosa.HasProp("_CIPCode"))

    def datos(self, mol):
        letras = self._letras(mol)
        inchi = self.Chem.MolToInchi(mol)
        return {"smiles_isomerico": self.Chem.MolToSmiles(mol), "formula": self.R.CalcMolFormula(mol),
                "carga": self.Chem.GetFormalCharge(mol), "masa_molar": self.D.MolWt(mol),
                "masa_monoisotopica": self.R.CalcExactMolWt(mol), "atomos_pesados": mol.GetNumHeavyAtoms(),
                "componentes": len(self.Chem.GetMolFrags(mol)), "inchi": inchi,
                "inchikey": self.Chem.InchiToInchiKey(inchi) if inchi else "", "configuraciones": letras}
