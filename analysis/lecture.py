"""
lecture.py - reading of the reference raw results (status brut-ref of fichiers.tsv) into uniform
records, resolution of duplicates and check of the diameters (26/11/2026).
"""
import csv
import os
from collections import Counter, defaultdict
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

N_CONE_E = "51200"   # value of the campaigns: mb_cone_e.sh runs at N = 51 200 (no N column in its times)


class Mesure(NamedTuple):
    """One line of a raw TSV: one run of one method on one cloud."""
    famille: str
    variante: str
    serie: str
    ordre: str          # file order (bishop: mel, bh, mel-rx45...; real models: ref, mel); '-' otherwise
    N: int
    nuage: str
    methode: str        # radial, exact, peled
    reglage: str        # setting of the radial filter (def, file, fileN); '-' for exact and peled
    lancement: int
    valeur: float       # time in ms, or distances per point
    mesure: str         # temps (time), dist (distances)
    e_colonne: str      # elongation read in a column (mb_cone_e); '' otherwise
    squared: str
    fichier: str


class Spec(NamedTuple):
    """Columns of a format: 'col:<name>' (column), 'const:<value>', 'fichier' (N of fichiers.tsv), 'nuages'
    (N read in nuages.tsv), or None (absent)."""
    serie: str
    ordre: Optional[str]
    N: str
    nuage: str
    methode: Optional[str]
    lancement: Optional[str]
    valeur: str
    facteur: float      # 1000: seconds -> ms
    e: Optional[str]


_T, _D = 1000.0, 1.0
ADAPTATEURS = {
    "fN_dist": Spec("col:serie", None, "fichier", "nuage", "methode", None, "dn", _D, None),
    "fN_temps": Spec("col:serie", None, "fichier", "nuage", "methode", "k", "secondes", _T, None),
    "fou_dist": Spec("const:fou", "ordre", "col:N", "nuage", "methode", None, "dn", _D, None),
    "fou_dist_ab": Spec("const:fou", "ordre", "col:N", "nuage", "methode", None, "dn", _D, None),
    "fou_temps": Spec("const:fou", "ordre", "col:N", "nuage", "methode", "k", "secondes", _T, None),
    "formes_dist": Spec("col:forme", None, "col:N", "nuage", "methode", None, "dist_par_point", _D, None),
    "formes_temps": Spec("col:forme", None, "col:N", "nuage", "methode", "k", "secondes", _T, None),
    "sphere_dist": Spec("col:forme", None, "col:N", "rep", "methode", None, "dist_par_point", _D, None),
    "sphere_temps": Spec("col:forme", None, "col:N", "rep", "methode", "k", "secondes", _T, None),
    "cone_e_dist": Spec("const:cone_creux_w0", None, "col:N", "nuage", None, None, "dn", _D, "e"),
    "cone_e_temps": Spec("const:cone_creux_w0", None, "const:" + N_CONE_E, "nuage", "methode", "k", "secondes",
                         _T, "e"),
    "reels_dist": Spec("col:modele", "variante", "nuages", "const:0", None, None, "dist_par_point", _D, None),
    "reels_temps": Spec("col:modele", "variante", "nuages", "const:0", "methode", "k", "secondes", _T, None),
}
# formats not read (radial + peled hybrid, not in the paper): counted in the summary, never silently ignored


class Chargement(NamedTuple):
    """Result of charger()."""
    mesures: List[Mesure]
    lus: Counter             # files read per format
    non_lus: Counter         # brut-ref files of a format without adapter
    doublons: Counter        # (competing files, file kept) -> number of keys


def _lire_tsv(path: str) -> List[Dict[str, str]]:
    """Rows of a TSV (CRLF or LF line ends, fields stripped). Side effect: reads the file."""
    with open(path, encoding="utf-8", newline="") as f:
        return [{k.strip(): (v or "").strip() for k, v in r.items() if k is not None}
                for r in csv.DictReader(f, delimiter="\t")]


def _champ(spec: Optional[str], r: Dict[str, str], ctx: str) -> Optional[str]:
    """Value of a field from its specification ('col:' or 'const:'). Raises ValueError. No side effects."""
    if spec is None:
        return None
    if spec.startswith("const:"):
        return spec[len("const:"):]
    nom = spec[len("col:"):] if spec.startswith("col:") else spec
    if nom not in r:
        raise ValueError("%s: column %r missing" % (ctx, nom))
    return r[nom]


def methode_reglage(m: Optional[str]) -> Tuple[str, str]:
    """
    Normalized method and setting: pipeline -> (radial, def); pipeline_file -> (radial, file);
    exact -> (exact, -); peled, peled_max-exact -> (peled, -).
    Raises ValueError for an unknown method. No side effects.
    """
    if m is None or m == "pipeline":
        return "radial", "def"
    if m.startswith("pipeline_"):
        return "radial", m[len("pipeline_"):]
    if m == "exact":
        return "exact", "-"
    if m == "peled" or m == "peled_max-exact":
        return "peled", "-"
    raise ValueError("unknown method: %r" % m)


def _cle_inventaire(**champs: str) -> str:
    """Text key in the format of nuages.tsv ('name=value|...'). No side effects."""
    return "|".join("%s=%s" % kv for kv in champs.items())


def lire_n_nuages(path: str) -> Dict[Tuple[str, str, str], int]:
    """
    Number of points of each linked cloud of nuages.tsv.
    Returns: {(famille, variante, cle): n}. Side effect: reads the file.
    """
    res = {}
    for r in _lire_tsv(path):
        if r.get("famille") and r.get("n"):
            res[(r["famille"], r["variante"], r["cle"])] = int(r["n"])
    return res


def lire_fichier(f: Dict[str, str], runs: str, n_nuages: Dict[Tuple[str, str, str], int]) -> List[Mesure]:
    """
    Records of a raw TSV.
    Parameters:
        f         row of fichiers.tsv (chemin, format, mesure, famille, variante, N)
        runs      folder of the results
        n_nuages  table of lire_n_nuages (for the N of the real models)
    Returns: list of Mesure
    Raises ValueError (missing column, non-numeric value, N not found) with the file and the line.
    Side effect: reads the file.
    """
    sp = ADAPTATEURS[f["format"]]
    res = []
    for i, r in enumerate(_lire_tsv(os.path.join(runs, f["chemin"])), 2):
        ctx = "%s line %d" % (f["chemin"], i)
        methode, reglage = methode_reglage(_champ(sp.methode, r, ctx))
        serie, ordre = _champ(sp.serie, r, ctx), _champ(sp.ordre, r, ctx) or "-"
        res.append(Mesure(
            famille=f["famille"], variante=f["variante"], serie=serie, ordre=ordre,
            N=_taille(sp.N, r, f, serie, ordre, n_nuages, ctx), nuage=_champ(sp.nuage, r, ctx),
            methode=methode, reglage=reglage, lancement=int(_champ(sp.lancement, r, ctx) or 1),
            valeur=_nombre(_champ(sp.valeur, r, ctx), ctx) * sp.facteur, mesure=f["mesure"],
            e_colonne=_champ(sp.e, r, ctx) or "", squared=r.get("squared", "-"), fichier=f["chemin"]))
    return res


def _taille(spec: str, r: Dict[str, str], f: Dict[str, str], serie: str, ordre: str,
            n_nuages: Dict[Tuple[str, str, str], int], ctx: str) -> int:
    """N of a line according to the specification of the format. Raises ValueError if not found. No side effects."""
    if spec == "fichier":
        if not f.get("N", "").isdigit():
            raise ValueError("%s: N missing from fichiers.tsv" % ctx)
        return int(f["N"])
    if spec == "nuages":
        cle = (f["famille"], f["variante"], _cle_inventaire(modele=serie, variante=ordre))
        if cle not in n_nuages:
            raise ValueError("%s: cloud %r missing from nuages.tsv" % (ctx, cle))
        return n_nuages[cle]
    return int(_champ(spec, r, ctx))


def _nombre(s: str, ctx: str) -> float:
    """Conversion to a number. Raises ValueError with the context. No side effects."""
    try:
        return float(s)
    except ValueError:
        raise ValueError("%s: non-numeric value %r" % (ctx, s))


def lire_priorites(path: Optional[str]) -> List[str]:
    """
    Paths of priorites.tsv, from the highest to the lowest priority (column 'chemin'; empty lines and
    '#' comments ignored). None -> empty list. Side effect: reads the file.
    """
    if path is None:
        return []
    with open(path, encoding="utf-8") as fh:
        lignes = [l.rstrip("\r\n") for l in fh]
    chemins = [l for l in lignes if l.strip() and not l.startswith("#")]
    if not chemins or chemins[0] != "chemin":
        raise ValueError("%s: first line 'chemin' expected" % path)
    return chemins[1:]


def _cle_doublon(m: Mesure) -> Tuple:
    """What identifies a measurement independently of its file and of its run. No side effects."""
    return (m.famille, m.variante, m.serie, m.e_colonne, m.ordre, m.N, m.nuage, m.methode, m.reglage, m.mesure)


def resoudre_doublons(mesures: List[Mesure], priorites: List[str]) -> Tuple[List[Mesure], Counter]:
    """
    When the same measurement (same cloud, method, setting) comes from several files, keeps only one:
    distances: identical values required, file kept = first in priorites, otherwise alphabetical;
    times: file kept = the first one listed in priorites, which must list it.
    Parameters: mesures, priorites (paths, from the highest to the lowest priority)
    Returns: (kept measurements, Counter {(files, file kept): number of keys})
    Raises ValueError with the list of the unresolved cases. No side effects.
    """
    par_cle = defaultdict(lambda: defaultdict(list))   # type: Dict[Tuple, Dict[str, List[float]]]
    for m in mesures:
        par_cle[_cle_doublon(m)][m.fichier].append(m.valeur)
    rang = {c: i for i, c in enumerate(priorites)}
    retenu, bilan, erreurs = {}, Counter(), []
    for cle, fichiers in par_cle.items():
        if len(fichiers) == 1:
            continue
        choix = _choisir(cle, fichiers, rang)
        if choix.startswith("ERROR"):
            erreurs.append(choix)
            continue
        retenu[cle] = choix
        bilan[(tuple(sorted(fichiers)), choix)] += 1
    if erreurs:
        raise ValueError("unresolved duplicates (%d):\n  " % len(erreurs) + "\n  ".join(sorted(set(erreurs))))
    garde = [m for m in mesures if retenu.get(_cle_doublon(m), m.fichier) == m.fichier]
    return garde, bilan


def _choisir(cle: Tuple, fichiers: Dict[str, List[float]], rang: Dict[str, int]) -> str:
    """File kept for a duplicated key, or 'ERROR: ...'. No side effects."""
    noms = sorted(fichiers, key=lambda c: (rang.get(c, len(rang)), c))
    if cle[-1] == "dist":
        valeurs = {tuple(sorted(v)) for v in fichiers.values()}
        if len(valeurs) > 1:
            return "ERROR: different distances in %s" % ", ".join(sorted(fichiers))
        return noms[0]
    if noms[0] not in rang:
        return "ERROR: duplicated times, no file in priorites.tsv: %s" % ", ".join(sorted(fichiers))
    return noms[0]


def groupe_squared(m: Mesure) -> Tuple:
    """
    Lines that must have a single diameter: the cloud; the orders of the bishop with the same rotation and
    ref / mel of a real model have the same points. No side effects.
    """
    ordre = m.ordre
    if m.famille == "fou":
        i = ordre.find("-r")
        ordre = ordre[i + 1:] if i >= 0 else "-"
    elif m.famille == "reels":
        ordre = "-"
    return (m.famille, m.variante, m.serie, m.e_colonne, ordre, m.N, m.nuage)


def controler_squared(mesures: List[Mesure]) -> None:
    """
    A single squared diameter per group (groupe_squared), all files together.
    Raises ValueError with the groups in disagreement. No side effects.
    """
    sq = defaultdict(set)   # type: Dict[Tuple, Set[str]]
    for m in mesures:
        if m.squared not in ("-", ""):
            sq[groupe_squared(m)].add(m.squared)
    ecarts = [g for g, v in sq.items() if len(v) > 1]
    if ecarts:
        raise ValueError("different diameters in %d groups, for instance %r" % (len(ecarts), ecarts[:3]))


def charger(inventaire: str, runs: str, priorites: Optional[str], motif: Optional[str]) -> Chargement:
    """
    Loads every brut-ref TSV of the inventory (or those whose path contains motif).
    Parameters:
        inventaire  folder of fichiers.tsv and nuages.tsv
        runs        folder of the results
        priorites   file priorites.tsv (None: none)
        motif       substring of the path (None: all)
    Returns: Chargement
    Raises ValueError (reading, duplicates, diameters). Side effect: reads the files.
    """
    n_nuages = lire_n_nuages(os.path.join(inventaire, "nuages.tsv"))
    prio = lire_priorites(priorites)
    mesures, lus, non_lus = [], Counter(), Counter()
    for f in _lire_tsv(os.path.join(inventaire, "fichiers.tsv")):
        if f["statut"] != "brut-ref" or (motif and motif not in f["chemin"]):
            continue
        if f["format"] not in ADAPTATEURS:
            non_lus[f["format"]] += 1
            continue
        mesures.extend(lire_fichier(f, runs, n_nuages))
        lus[f["format"]] += 1
    mesures, doublons = resoudre_doublons(mesures, prio)
    controler_squared(mesures)
    return Chargement(mesures, lus, non_lus, doublons)
