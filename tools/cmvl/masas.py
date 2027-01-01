"""m/z de una especie dicha con todas las letras. Es la cuenta del laboratorio, no la de ChemUSON.

Convenios: la masa es la monoisotópica; un ion pierde o gana **electrones**, así que la masa de un
catión es la de sus átomos menos la de los electrones que le faltan. `[M+H]+` suma un átomo de
hidrógeno y quita un electrón, o sea, un protón: 1,007276 u y no 1,007825. m/z va en valor absoluto.
"""
import re

ELECTRON = 0.000548579909065
# Masas atómicas monoisotópicas (AME2020) de lo que entra y sale en los aductos admitidos.
PARTES = {"H": 1.00782503190, "Na": 22.98976928, "K": 38.96370649, "NH4": 14.00307400425 + 4 * 1.00782503190,
          "Li": 7.01600343, "Cl": 34.96885269, "HCOO": 12 + 1.00782503190 + 2 * 15.99491461926}
FORMA = re.compile(r"\[M(?:([+-])(\d*)([A-Z][A-Za-z0-9]*))?\](\d*)([+-])(•?)")
CARGA = {"H": 1, "Na": 1, "K": 1, "NH4": 1, "Li": 1, "Cl": -1, "HCOO": -1}


def leer(especie):
    """`(masa que se suma, carga)` de `[M+H]+`, `[M-2H]2-`, `[M]+•`…, o `None` si no se entiende.

    `M` es la especie neutra. No se admite lo que no cuadra: `[M+H]-` tiene la carga cambiada."""
    visto = FORMA.fullmatch(especie.strip().replace("−", "-").replace(".", "•"))
    if not visto:
        return None
    signo, veces, parte, cuanta, polo, radical = visto.groups()
    carga = int(cuanta or 1) * (1 if polo == "+" else -1)
    if parte is None:
        return (0.0, carga) if radical else None  # sin perder ni ganar nada, un ion es radical: se dice
    if parte not in PARTES or radical:
        return None
    suma = int(veces or 1) * (1 if signo == "+" else -1)
    return (suma * PARTES[parte], carga) if suma * CARGA[parte] == carga else None


def mz(neutra, especie):
    """El m/z de un aducto o un ion a partir de la masa monoisotópica **neutra**."""
    leido = leer(especie)
    if leido is None:
        return None
    suma, carga = leido
    return (neutra + suma - carga * ELECTRON) / abs(carga)
