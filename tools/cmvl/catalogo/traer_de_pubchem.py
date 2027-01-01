"""Construye `piloto.jsonl` preguntando a PubChem por cada nombre de `nombres.tsv`.

    python3 traer_de_pubchem.py nombres.tsv piloto.jsonl [--solo N]

Quien escribe la lista sólo elige compuestos por su nombre. La estructura, la fórmula, las masas y
el nombre sistemático —con sus R/S y E/Z— son los de PubChem, con su CID y la fecha. Nada de lo que
calcula ChemUSON entra aquí. Sólo se envía el nombre del compuesto. Biblioteca estándar.
"""
import datetime, json, re, sys, time, urllib.error, urllib.parse, urllib.request
from pathlib import Path

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}/property/{}/JSON"
FIELDS = ("SMILES,ConnectivitySMILES,InChI,InChIKey,MolecularFormula,MolecularWeight,"
          "MonoisotopicMass,Charge,IUPACName,HeavyAtomCount,DefinedAtomStereoCount,"
          "UndefinedAtomStereoCount,DefinedBondStereoCount,UndefinedBondStereoCount,CovalentUnitCount")


def ask(name, tries=3):
    url = BASE.format(urllib.parse.quote(name, safe=""), FIELDS)
    for attempt in range(tries):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "cmvl/1 (python-urllib)"})
            with urllib.request.urlopen(request, timeout=20) as answer:
                return json.load(answer)["PropertyTable"]["Properties"]
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return []
            time.sleep(1 + 2 * attempt)
        except (urllib.error.URLError, TimeoutError):
            time.sleep(1 + 2 * attempt)
    raise SystemExit(f"PubChem no contesta a «{name}»")


def descriptors(name):
    """Los descriptores CIP que lleva el nombre sistemático, sin sus localizadores: la numeración
    del nombre no es la de los átomos. `None` si alguno no se entiende."""
    letters = []
    for group in re.findall(r"[\(\[]([0-9a-zA-Z',]*?[RSEZrs])[\)\]]", name or ""):
        parts = group.split(",")
        if all(re.fullmatch(r"\d*[a-z]?'*[RSEZrs]", part) for part in parts):
            letters += [part[-1] for part in parts]
    return sorted(letters)


def main():
    source, target = Path(sys.argv[1]), Path(sys.argv[2])
    limit = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[3] == "--solo" else None
    today = datetime.date.today().isoformat()
    rows, seen, missing = [], {}, []
    lines = [line for line in source.read_text().splitlines() if line and not line.startswith("#")]
    for line in lines[:limit]:
        family, sub, name = line.split("\t")
        found = ask(name)
        time.sleep(0.25)
        if not found:
            missing.append(name)
            continue
        # Con varios CID para un nombre, el primero es el que PubChem prefiere; se dice cuántos.
        one = found[0]
        if one["InChIKey"] in seen:
            missing.append(f"{name} (la misma estructura que {seen[one['InChIKey']]})")
            continue
        seen[one["InChIKey"]] = name
        given = {"origen": "pubchem", "cid": one["CID"], "fecha": today, "confianza": "calculado por PubChem"}
        values = {
            "smiles": one["ConnectivitySMILES"], "smiles_isomerico": one["SMILES"],
            "inchi": one["InChI"], "inchikey": one["InChIKey"], "formula": one["MolecularFormula"],
            "carga": one["Charge"], "masa_molar": float(one["MolecularWeight"]),
            "masa_monoisotopica": float(one["MonoisotopicMass"]), "atomos_pesados": one["HeavyAtomCount"],
            "componentes": one["CovalentUnitCount"],
            "centros_definidos": one["DefinedAtomStereoCount"],
            "centros_sin_definir": one["UndefinedAtomStereoCount"],
            "dobles_definidos": one["DefinedBondStereoCount"],
            "nombre_sistematico": one.get("IUPACName"),
        }
        letters = descriptors(one.get("IUPACName"))
        if letters and len(letters) == one["DefinedAtomStereoCount"] + one["DefinedBondStereoCount"]:
            values["configuraciones"] = letters
        rows.append({
            "esquema": 1, "id": f"CMVL-{len(rows) + 1:04d}", "familia": family, "subfamilia": sub,
            "nombre_comun": name, "entrada": {"tipo": "smiles", "valor": one["SMILES"]},
            "referencias": {key: {"valor": value, **given} for key, value in values.items() if value is not None},
            "tolerancias": {"masa_molar": 0.02, "masa_molar_relativa": 0.0002, "masa_monoisotopica": 0.0005},
            "transformaciones": ["compactar", "estirar", "angulos", "longitudes", "solapar", "cruzar",
                                 "parcial", "desplazar"],
            "candidatos_en_pubchem": len(found), "estado": "sin validar",
        })
        print(len(rows), name, one["MolecularFormula"], file=sys.stderr)
    target.write_text("".join(json.dumps(row, ensure_ascii=False, sort_keys=True) + "\n" for row in rows))
    for name in missing:
        print("sin entrada:", name, file=sys.stderr)


if __name__ == "__main__":
    main()
