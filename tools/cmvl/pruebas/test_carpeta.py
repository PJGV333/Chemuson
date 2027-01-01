"""Que el laboratorio no pueda tocar nada fuera de su carpeta. Todo pasa en carpetas temporales, con
centinelas inventados que tienen que seguir igual al acabar."""
import json
import os
import signal
import subprocess
import sys
import time
import unittest

from comun import RAIZ, ConCLI, caso

import carpeta
import catalogo
import cmvl

HOSTILES = ("../../ajena", "..", ".", "/etc/cmvl", "a/b", "a\\b", "C:\\ajena", "C:ajena", "con", "NUL", "Lpt1", "x.",
            ".oculto", "-opcion", "a b", "a\nb", "a\0b", "ñ", "a" * 65, "", " ", "~", "$HOME", "a;b", "..%2f")


class Centinelas(ConCLI):
    def setUp(self):
        super().setUp()
        self.base = self.aqui / "usuario"
        self.salida = self.base / "salida"
        for ruta in ("ajena/tesis.cmsn", "usuario/tesis.cmsn", "usuario/documentos/tesis.cmsn", "ajena/tmp/x/nota", "mio.cmsn"):
            (self.aqui / ruta).parent.mkdir(parents=True, exist_ok=True)
            (self.aqui / ruta).write_text(f"no tocar {ruta}")
        self.addCleanup(self.comprobar, self.foto())

    def foto(self):
        return {str(r): (r.read_bytes(), r.stat().st_mtime_ns) for r in self.aqui.rglob("*")
                if r.is_file() and not r.is_symlink() and "salida" not in r.parts
                and r.name not in ("modo", "cuenta", "c.jsonl")}

    def comprobar(self, antes):
        self.assertEqual(self.foto(), antes)

    def test_un_id_no_es_una_ruta(self):
        for ident in HOSTILES:
            self.assertFalse(carpeta.id_valido(ident), ident)
            self.assertTrue(catalogo.errores(caso(id=ident)), ident)
            nombre = carpeta.nombre_interno(ident)
            self.assertTrue(carpeta.id_valido(nombre), (ident, nombre))
        for ident in ("CMVL-0001", "a", "A_b-3", "a" * 64):
            self.assertTrue(carpeta.id_valido(ident), ident)
        self.assertNotEqual(carpeta.nombre_interno("caso").lower(), carpeta.nombre_interno("CASO").lower())

    def test_aunque_el_catalogo_no_lo_frene_no_sale_de_la_carpeta(self):
        # La segunda barrera, sin la primera: se corre directamente un id que el esquema rechaza.
        for ident in ("../../ajena", str(self.aqui / "ajena"), "..", "con"):
            [resultado], _ = self.correr("", caso(id=ident))
            for datos in resultado["archivos"]:
                self.assertTrue((self.salida / datos["ruta"]).resolve().is_relative_to(self.salida.resolve()))

    def test_dos_ids_que_en_windows_serian_el_mismo_se_rechazan(self):
        archivo = self.aqui / "c.jsonl"
        archivo.write_text("".join(json.dumps(caso(id=uno)) + "\n" for uno in ("Caso", "caso")))
        self.assertEqual(len(catalogo.leer(archivo)[1]), 1)

    def test_una_carpeta_con_cosas_de_otro_no_se_usa(self):
        for ruta in (self.aqui / "ajena", self.base):
            with self.assertRaises(carpeta.Insegura):
                carpeta.Carpeta(ruta).__enter__()
        archivo = self.aqui / "c.jsonl"
        archivo.write_text(json.dumps(caso()) + "\n")
        self.assertEqual(cmvl.main(["correr", str(archivo), "--cli", str(self.cli), "--salida", str(self.aqui / "ajena")]), 2)

    def test_un_enlace_simbolico_no_lleva_a_ningun_sitio(self):
        ajena = self.aqui / "ajena"
        (self.aqui / "atajo").symlink_to(ajena)
        with self.assertRaises(carpeta.Insegura):
            carpeta.Carpeta(self.aqui / "atajo").__enter__()
        self.correr()
        for sub in ("tmp", "documentos", "laminas"):
            suya = self.salida / sub
            suya.rename(self.salida / f"{sub}-de-verdad")
            suya.symlink_to(ajena)
            with self.assertRaises(carpeta.Insegura, msg=sub):
                carpeta.Carpeta(self.salida).__enter__()
            suya.unlink()
            (self.salida / f"{sub}-de-verdad").rename(suya)
        for nombre in ("resultados.jsonl", ".cerrojo"):
            (self.salida / nombre).unlink()
            (self.salida / nombre).symlink_to(ajena / "tesis.cmsn")
            with self.assertRaises((carpeta.Insegura, OSError), msg=nombre):
                self.correr()
            (self.salida / nombre).unlink()

    def test_un_enlace_puesto_donde_va_un_documento_se_cambia_sin_seguirlo(self):
        self.correr()
        [documento] = (self.salida / "documentos").iterdir()
        documento.unlink()
        documento.symlink_to(self.aqui / "ajena" / "tesis.cmsn")
        self.assertEqual(self.correr()[1], 1)  # ya no es el archivo que se guardó: se repite
        self.assertFalse(documento.is_symlink())

    def test_borrar_solo_quita_lo_que_creo_esta_corrida(self):
        with carpeta.Carpeta(self.salida) as sitio:
            for ruta in (self.aqui / "ajena", self.salida / "documentos", self.salida / "tmp", self.base):
                with self.assertRaises(carpeta.Insegura):
                    sitio.borrar(ruta)
            suya = sitio.nueva_temporal()
            (suya / "atajo").symlink_to(self.aqui / "ajena")
            sitio.borrar(suya)
            self.assertFalse(suya.exists())
            for sub, nombre in (("documentos", "../x"), ("..", "x"), ("documentos", ".cmvl.json"), ("tmp/..", "x")):
                with self.assertRaises(carpeta.Insegura):
                    sitio.guardar(self.cli, sub, nombre)

    def test_en_tmp_solo_se_limpian_los_restos_marcados(self):
        self.correr()
        ajeno, resto = self.salida / "tmp" / "corrida-de-alguien", self.salida / "tmp" / "corrida-muerta"
        for ruta in (ajeno, resto):
            ruta.mkdir()
            (ruta / "cosa").write_text("x")
        (resto / carpeta.TEMPORAL).write_text("1")
        self.correr()
        self.assertEqual((ajeno.exists(), resto.exists()), (True, False))

    def test_el_cmsn_de_entrada_solo_se_lee_y_solo_si_es_del_catalogo(self):
        for valor in ("../fuera.cmsn", "/etc/passwd", "usuario/../mio.cmsn", "no-esta.cmsn", "usuario", "C:x.cmsn"):
            [resultado], _ = self.correr("", caso(id="E-1", entrada={"tipo": "cmsn", "valor": valor}))
            self.assertEqual(resultado["clase"], "entrada no válida", valor)
        (self.aqui / "sub").mkdir()
        (self.aqui / "sub" / "enlace.cmsn").symlink_to("/etc/hostname")
        self.assertEqual(self.correr("", caso(id="E-1", entrada={"tipo": "cmsn", "valor": "sub/enlace.cmsn"}))[0][0]["clase"],
                         "entrada no válida")
        (self.aqui / "sub" / "enlace.cmsn").unlink()

    def test_los_restos_se_quitan_pase_lo_que_pase(self):
        for modo in ("", "muere", "invalida", "miente", "cuelga"):
            self.correr(modo, caso(id="R-" + (modo or "bien")), plazo=0.6)
            self.assertEqual(list((self.salida / "tmp").iterdir()), [], modo)

    def test_dos_corridas_no_comparten_carpeta(self):
        with self.prueba():
            with self.assertRaises(carpeta.Insegura):
                self.prueba().__enter__()
        self.correr()

    def test_cancelar_mata_a_los_hijos_y_deja_todo_en_orden(self):
        archivo = self.aqui / "c.jsonl"
        archivo.write_text("".join(json.dumps(caso(id=f"X-{n}", referencias={})) + "\n" for n in range(6)))
        self.modo.write_text("cuelga al limpiar")
        for senal in (signal.SIGINT, signal.SIGTERM):
            hijo = subprocess.Popen(
                [sys.executable, "-B", str(RAIZ / "cmvl.py"), "correr", str(archivo), "--cli", str(self.cli),
                 "--salida", str(self.salida), "--plazo", "50"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                # Quien lanza las pruebas en segundo plano nos deja SIGINT ignorada, y se hereda.
                preexec_fn=lambda: signal.signal(signal.SIGINT, signal.SIG_DFL))
            limite = time.monotonic() + 15
            while "clean2d" not in self.ordenes() and hijo.poll() is None and time.monotonic() < limite:
                time.sleep(0.05)
            time.sleep(0.8)  # con RDKit, Ctrl-C sólo vuelve a oírse cuando el hilo principal la repone
            hijo.send_signal(senal)
            self.assertEqual(hijo.wait(15), 130)
            self.cuenta.unlink()
            self.assertEqual(list((self.salida / "tmp").iterdir()), [])
            vivos = subprocess.run(["pgrep", "-f", str(self.cli)], capture_output=True, text=True).stdout
            self.assertEqual(vivos, "")

    def test_morir_sin_avisar_no_estropea_la_siguiente(self):
        archivo = self.aqui / "c.jsonl"
        archivo.write_text(json.dumps(caso()) + "\n")
        self.modo.write_text("cuelga al limpiar")
        orden = [sys.executable, "-B", str(RAIZ / "cmvl.py"), "correr", str(archivo), "--cli", str(self.cli),
                 "--salida", str(self.salida), "--plazo", "2"]
        hijo = subprocess.Popen(orden, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        while "clean2d" not in self.ordenes():
            time.sleep(0.05)
        os.kill(hijo.pid, signal.SIGKILL)
        hijo.wait()
        self.assertEqual(len(list((self.salida / "tmp").iterdir())), 1)
        subprocess.run(["pkill", "-9", "-f", str(self.cli)])
        self.assertEqual((self.correr()[1], list((self.salida / "tmp").iterdir())), (1, []))


del ConCLI
if __name__ == "__main__":
    unittest.main()
