"""La carpeta de una corrida: qué puede escribir el laboratorio, dónde, y qué puede borrar.

Las rutas se hacen aquí y sólo aquí. El id de un caso viene de un catálogo, que puede haber escrito
un modelo: es un dato, no una ruta. Sólo se borra lo que este proceso creó en su carpeta temporal,
o lo que otra corrida del laboratorio dejó en la misma, con su marca.
"""
import contextlib
import errno
import hashlib
import json
import os
import re
import shutil
import stat
import tempfile
from pathlib import Path

MARCA = ".cmvl.json"
TEMPORAL = ".cmvl-temporal"
FORMATO = 2
ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}")
RESERVADOS = {"con", "prn", "aux", "nul", *(f"{uno}{n}" for uno in ("com", "lpt") for n in range(1, 10))}


class Insegura(Exception):
    """La carpeta o la entrada no se puede usar sin arriesgar algo que no es del laboratorio."""


def id_valido(texto):
    """Letras sin acento, cifras, guion y guion bajo. Vale igual como nombre en Linux y en Windows."""
    return isinstance(texto, str) and bool(ID.fullmatch(texto)) and texto.lower() not in RESERVADOS


def nombre_interno(ident):
    """Un nombre de archivo que decide el laboratorio. Nunca lleva dentro nada que no sea seguro, y dos
    ids distintos —aunque sólo cambien en mayúsculas— no pueden coincidir."""
    resumen = hashlib.sha256(str(ident).encode("utf-8", "surrogatepass")).hexdigest()[:12]
    return f"{ident if id_valido(ident) else 'caso'}-{resumen}"


def huella_archivo(ruta):
    suma = hashlib.sha256()
    with open(ruta, "rb") as archivo:
        for trozo in iter(lambda: archivo.read(1 << 20), b""):
            suma.update(trozo)
    return suma.hexdigest()


def entrada_segura(valor, base):
    """La ruta de un `.cmsn` de un catálogo: relativa, dentro de la carpeta del catálogo y un archivo de
    verdad. Así un catálogo no puede hacer que se copie un documento cualquiera del usuario."""
    pedida = Path(valor)
    base = Path(base).resolve()
    if pedida.is_absolute() or "\\" in valor or ":" in valor or ".." in pedida.parts:
        raise Insegura(f"«{valor}»: la entrada tiene que ser una ruta relativa a la carpeta del catálogo")
    ruta = (base / pedida).resolve()
    if not ruta.is_relative_to(base):
        raise Insegura(f"«{valor}» sale de la carpeta del catálogo")
    if not ruta.is_file():
        raise Insegura(f"«{valor}» no es un archivo")
    return ruta


class Carpeta:
    """Una sola corrida a la vez por carpeta. Se usa con `with`."""

    SUBCARPETAS = ("documentos", "laminas", "tmp")

    def __init__(self, ruta):
        self.raiz = Path(os.path.abspath(ruta))
        self.creadas, self._cerrojo, self.temporal = set(), None, None

    def __enter__(self):
        self._tomar()
        try:
            self._cerrar_a_otros()
            for sub in self.SUBCARPETAS:
                self._carpeta(self.raiz / sub)
            self._limpiar_restos()
            self.temporal = self.nueva_temporal(self.raiz / "tmp", "corrida-")
        except BaseException:
            self._soltar()
            raise
        return self

    def __exit__(self, *_):
        try:
            for ruta in sorted(self.creadas, reverse=True):
                self.borrar(ruta)
        finally:
            self._soltar()

    def _tomar(self):
        """La carpeta es nueva, está vacía o la hizo el laboratorio. Cualquier otra se rechaza."""
        if self.raiz.is_symlink():
            raise Insegura(f"«{self.raiz}» es un enlace simbólico")
        if self.raiz == Path(self.raiz.anchor) or self.raiz == Path.home():
            raise Insegura(f"«{self.raiz}» no puede ser la carpeta de salida")
        self.raiz.mkdir(parents=True, exist_ok=True)
        marca = self.raiz / MARCA
        if marca.is_symlink():
            raise Insegura(f"«{marca}» es un enlace simbólico")
        if not marca.exists():
            if any(self.raiz.iterdir()):
                raise Insegura(f"«{self.raiz}» ya tiene archivos y no la hizo el laboratorio: elige otra o una vacía")
            marca.write_text(json.dumps({"laboratorio": "cmvl", "formato": FORMATO}) + "\n", encoding="utf-8")
        try:
            suya = json.loads(marca.read_text(encoding="utf-8"))
        except ValueError:
            suya = None
        if not isinstance(suya, dict) or suya.get("laboratorio") != "cmvl" or suya.get("formato") != FORMATO:
            raise Insegura(f"«{self.raiz}» es de otra versión del laboratorio o no es suya: elige otra")

    def _cerrar_a_otros(self):
        import fcntl
        descriptor = os.open(self.raiz / ".cerrojo", os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW, 0o600)
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            os.close(descriptor)
            if error.errno in (errno.EAGAIN, errno.EACCES):
                raise Insegura(f"otra corrida está usando «{self.raiz}»") from None
            raise
        self._cerrojo = descriptor

    def _soltar(self):
        if self._cerrojo is not None:
            os.close(self._cerrojo)
            self._cerrojo = None

    @staticmethod
    def _carpeta(ruta):
        with contextlib.suppress(FileExistsError):
            ruta.mkdir()
        if not stat.S_ISDIR(ruta.lstat().st_mode):
            raise Insegura(f"«{ruta}» no es una carpeta de verdad")

    def nueva_temporal(self, dentro=None, prefijo="caso-"):
        """Una carpeta que no existía, con nombre al azar y con marca."""
        ruta = Path(tempfile.mkdtemp(prefix=prefijo, dir=dentro or self.temporal))
        (ruta / TEMPORAL).write_text(str(os.getpid()), encoding="utf-8")
        self.creadas.add(ruta)
        return ruta

    def borrar(self, ruta):
        """Borra una temporal de este proceso. Cualquier otra cosa es un error del laboratorio."""
        if ruta not in self.creadas:
            raise Insegura(f"«{ruta}» no la creó esta corrida")
        self._quitar(ruta)
        self.creadas.discard(ruta)

    def _quitar(self, ruta):
        dentro = self.raiz / "tmp"
        if dentro.is_symlink() or not ruta.parent.resolve().is_relative_to(dentro.resolve()):
            raise Insegura(f"«{ruta}» no está en la carpeta temporal")
        if ruta.is_symlink() or not ruta.exists():
            return
        # `rmtree` no entra por los enlaces simbólicos: quita el enlace y deja lo que señala.
        shutil.rmtree(ruta, ignore_errors=True)

    def _limpiar_restos(self):
        """Lo que dejó una corrida que murió. Con el cerrojo tomado, nadie más lo está usando."""
        for resto in (self.raiz / "tmp").iterdir():
            if resto.name.startswith("corrida-") and not resto.is_symlink() and (resto / TEMPORAL).is_file():
                self._quitar(resto)

    def guardar(self, hecho, sub, nombre):
        """Lleva un archivo ya terminado a su sitio, de una vez. Si allí hay un enlace simbólico se cambia
        el enlace, no lo que señala. Devuelve lo que hace falta para comprobarlo después."""
        if sub not in self.SUBCARPETAS or Path(nombre).name != nombre or nombre.startswith("."):
            raise Insegura(f"nombre de salida «{sub}/{nombre}»")
        self._carpeta(self.raiz / sub)
        datos = {"ruta": f"{sub}/{nombre}", "bytes": Path(hecho).stat().st_size, "sha256": huella_archivo(hecho)}
        os.replace(hecho, self.raiz / sub / nombre)
        return datos

    def sigue_igual(self, datos):
        """Si un archivo guardado sigue ahí y es el mismo."""
        partes = Path(datos["ruta"]).parts
        if len(partes) != 2 or partes[0] not in self.SUBCARPETAS:
            return False
        ruta = self.raiz.joinpath(*partes)
        try:
            return (not ruta.is_symlink() and ruta.stat().st_size == datos["bytes"]
                    and huella_archivo(ruta) == datos["sha256"])
        except OSError:
            return False

    def escribir(self, nombre, texto):
        """Un informe de la raíz, entero o nada."""
        nuevo = self.raiz / f".{nombre}.nuevo"
        with contextlib.suppress(FileNotFoundError):
            nuevo.unlink()
        nuevo.write_text(texto, encoding="utf-8")
        os.replace(nuevo, self.raiz / nombre)


class Diario:
    """Los resultados, uno por línea y sólo añadiendo. En memoria se guarda dónde está cada uno, no el
    resultado: vale igual para cien casos que para diez mil. La última línea de un caso es la buena."""

    def __init__(self, ruta):
        self.ruta, self.sitios, self.danadas = Path(ruta), {}, 0
        if self.ruta.is_symlink():
            raise Insegura(f"«{self.ruta}» es un enlace simbólico")
        if self.ruta.exists():
            with self.ruta.open("rb") as archivo:
                inicio = 0
                for linea in archivo:
                    uno = self._leer(linea)
                    if uno:
                        self.sitios[uno["id"]] = (uno.get("clave"), inicio, len(linea))
                    else:
                        self.danadas += 1
                    inicio += len(linea)

    @staticmethod
    def suma(uno):
        limpio = {k: v for k, v in uno.items() if k != "suma"}
        return hashlib.sha256(json.dumps(limpio, sort_keys=True, ensure_ascii=False).encode()).hexdigest()[:16]

    @classmethod
    def _leer(cls, linea):
        """El registro, o `None` si está cortado, cambiado o a medias."""
        try:
            uno = json.loads(linea)
            return uno if linea.endswith(b"\n") and uno["id"] and uno["suma"] == cls.suma(uno) else None
        except (ValueError, KeyError, TypeError):
            return None

    def __contains__(self, ident):
        return ident in self.sitios

    def clave(self, ident):
        return self.sitios.get(ident, (None,))[0]

    def leer(self, ident):
        _, inicio, largo = self.sitios[ident]
        with self.ruta.open("rb") as archivo:
            archivo.seek(inicio)
            return self._leer(archivo.read(largo))

    def compactar(self):
        """Quita las líneas viejas y las dañadas. El archivo nuevo sustituye al otro cuando está entero."""
        with self.ruta.open("rb") as archivo:
            antes = sum(1 for _ in archivo)
        nuevo = self.ruta.with_name(f".{self.ruta.name}.nuevo")
        nuevo.unlink(missing_ok=True)
        with self.ruta.open("rb") as viejo, nuevo.open("xb") as limpio:
            for _, inicio, largo in sorted(self.sitios.values(), key=lambda s: s[1]):
                viejo.seek(inicio)
                limpio.write(viejo.read(largo))
            limpio.flush()
            os.fsync(limpio.fileno())
        os.replace(nuevo, self.ruta)
        cuantos = len(self.sitios)
        self.__init__(self.ruta)
        return antes - cuantos

    def anadir(self, uno):
        uno["suma"] = self.suma(uno)
        linea = (json.dumps(uno, ensure_ascii=False) + "\n").encode("utf-8")
        with self.ruta.open("ab") as archivo:
            inicio = archivo.tell()
            if inicio:
                with self.ruta.open("rb") as ver:
                    ver.seek(-1, os.SEEK_END)
                    if ver.read(1) != b"\n":  # la corrida anterior se cortó a media línea
                        archivo.write(b"\n")
                        inicio += 1
            archivo.write(linea)
            archivo.flush()
            os.fsync(archivo.fileno())
        self.sitios[uno["id"]] = (uno.get("clave"), inicio, len(linea))
