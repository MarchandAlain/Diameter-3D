"""
noms.py - correspondence between the series and the names of the paper (noms_formes.tsv), and decoding
of the parameters (axis, e, d, W) read in the key and the variant (26/11/2026).
"""
import csv
import re
from typing import Dict, List, NamedTuple, Tuple

ORDRE_GROUPES = ("volume", "surface", "modèle", "hors article")   # order of the rows in the tables (values of
                                                                  # the groupe column of noms_formes.tsv)


class Nom(NamedTuple):
    """Name of a series in the paper."""
    nom: str
    groupe: str
    rang: int          # rank of the line in noms_formes.tsv: order of the rows in the tables


class Params(NamedTuple):
    """Base key (for noms_formes.tsv) and decoded parameters ('' if absent)."""
    cle_base: str
    axe: str
    e: str
    d: str
    W: str


RE_ETIRE = re.compile(r"^(etire/.+)_e([0-9.e+-]+)$")
RE_SPHERE = re.compile(r"^sphere d=(.+)$")
RE_SPHERE_W = re.compile(r"^sphere w=(.+)$")   # noisy sphere (11/12/2026)
RE_VAR_ELONG = re.compile(r"^a([gxz])_e([0-9.e+-]+)$")
RE_VAR_BRUIT = re.compile(r"^w([0-9.e+-]+)$")
AXES = {"z": "z", "x": "x", "g": "(1,3,7)"}   # convention of the variants of the bishop


def charger_noms(path: str) -> Dict[Tuple[str, str], Nom]:
    """
    Reads noms_formes.tsv (columns famille, cle, nom, groupe, remarque).
    Parameters: path  file
    Returns: {(famille, cle): Nom}
    Raises ValueError if a column is missing, a group is unknown or a key is duplicated.
    Side effect: reads the file.
    """
    res = {}   # type: Dict[Tuple[str, str], Nom]
    with open(path, encoding="utf-8", newline="") as f:
        lignes = list(csv.DictReader(f, delimiter="\t"))
    for i, l in enumerate(lignes):
        if not {"famille", "cle", "nom", "groupe"} <= set(l):
            raise ValueError("%s: columns famille, cle, nom, groupe expected" % path)
        if l["groupe"] not in ORDRE_GROUPES:
            raise ValueError("%s line %d: unknown group %r" % (path, i + 2, l["groupe"]))
        k = (l["famille"], l["cle"])
        if k in res:
            raise ValueError("%s line %d: duplicate key %r" % (path, i + 2, k))
        res[k] = Nom(l["nom"], l["groupe"], i)
    return res


def decoder(famille: str, serie: str, variante: str, e_colonne: str = "") -> Params:
    """
    Base key and parameters of a series.
    Parameters:
        famille    family of the inventory (fN, fou, formes, sphere, cone_e, reels)
        serie      series as read in the TSV (etire/cone_e3, sphere d=1e-05, sphere w=1e-05, fou, ...)
        variante   variant of the inventory (az_e0.3, w0.01, '' ...)
        e_colonne  elongation read in a column of the TSV (mb_cone_e), '' otherwise
    Returns:
        Params; e = elongation, d = stretch of the sphere, W = noise, axe = axis of the elongation of the bishop
    No side effects.
    """
    base, axe, e, d, w = serie, "", e_colonne, "", ""
    m = RE_ETIRE.match(serie)
    if m:
        base, e = m.group(1), m.group(2)
    m = RE_SPHERE.match(serie)
    if m:
        base, d = "sphere", m.group(1)
    m = RE_SPHERE_W.match(serie)
    if m:
        base, w = "sphere_w", m.group(1)
    m = RE_VAR_ELONG.match(variante)
    if m:
        axe, e = AXES[m.group(1)], m.group(2)
    m = RE_VAR_BRUIT.match(variante)
    if m:
        w = m.group(1)
    return Params(base, axe, e, d, w)


def nommer(noms: Dict[Tuple[str, str], Nom], cles: List[Tuple[str, str]]) -> Dict[Tuple[str, str], Nom]:
    """
    Names of a list of (famille, cle_base).
    Parameters: noms  table of charger_noms; cles  keys to name
    Returns: {key: Nom}
    Raises ValueError with the full list of the keys without a name. No side effects.
    """
    manquantes = sorted(set(c for c in cles if c not in noms))
    if manquantes:
        raise ValueError("series missing from noms_formes.tsv:\n  " +
                         "\n  ".join("%s\t%s" % c for c in manquantes))
    return {c: noms[c] for c in cles}
