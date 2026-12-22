#!/usr/bin/env python3
"""
inventaire.py - inventory of the measurement results and of the clouds (25/11/2026).

    python inventaire.py RUNS ENTETES SORTIE [--ecraser]

    RUNS     folder of the results (code/runs), read only
    ENTETES  file made by the extraction of the .pts headers (entetes_pts.txt, see README):
             blocks "=== <path>\t<bytes>\t<date>", '#' lines of the file, "DATA1: <n> <dim>",
             and "=== RACINE ABSENTE : <folder>" (missing root)
    SORTIE   folder where fichiers.tsv and nuages.tsv are written (created if absent; must not be in RUNS)

fichiers.tsv: one row per file of RUNS (recognized format, summary of the content, status, copy).
nuages.tsv  : one row per .pts cloud found in ENTETES (parameters of the generation, key).
Link between the two: (famille, variante, cle). A result line of a file of family F and variant V refers
to the cloud whose key is built by cle_resultat(); the column nuages_trouves of fichiers.tsv counts the keys
present in nuages.tsv.

Statuses (in this order of priority; the values are kept in French, read by lecture.py):
    script / journal / verrou / autre   non-TSV file (script / log / lock / other, from the extension)
    copie        same content (line ends normalized) as another file, named in copie_de
    ancien       under old/ (former version)
    reglage      tuning test made before the reference version (list REGLAGES)
    derive       summary computed from other files (non-raw format)
    inconnu      TSV of unknown format
    a-verifier   in a gathering folder (AGREGATS) without an original elsewhere
    brut-ref     raw result of the reference version
No writing in RUNS. Stops with a message if SORTIE already holds outputs (unless --ecraser).
"""
import argparse
import csv
import hashlib
import os
import re
import sys
from collections import Counter, defaultdict
from typing import Callable, Dict, List, NamedTuple, Optional, Set, Tuple

AGREGATS = {"elong_tsv", "elong_tsv0", "hybride_tsv", "hyb_fou_tsv"}   # gathering folders (copies)
REGLAGES = {"mb_copy_temps.tsv", "mb_cskip_temps.tsv", "mb_kmx_temps.tsv",
            "mb_reels_temps_mach_2.tsv", "mb_reels_temps_machine_2.tsv"}  # tuning tests of 10-11/11/2026
DATE_REF = "2026-11-11"     # practical value, tunable: reference version of the C radial filter
RE_DERIVE = re.compile(r"medianes|synthese|^ab_")
EXT_STATUT = {".sh": "script", ".py": "script", ".txt": "journal", ".log": "journal", ".lock": "verrou"}


class Format(NamedTuple):
    """Format of a raw TSV: columns of the key of the cloud, of the method, of the run, of the squared."""
    ident: str
    mesure: str                 # dist, temps, surv
    famille: str                # link with nuages.tsv
    nuage: Tuple[str, ...]      # columns that identify the cloud (with the order or the variant)
    methode: Optional[str]
    lancement: Optional[str]
    squared: Optional[str]
    groupe_sq: str              # grouping rule for the check of the squared (see groupe_squared)


_DIST_FN = ("serie nuage methode dn md filtre C D mx mx_run survivants_filtre0 el_filtre0 el_compact "
            "el_vol el_C el_local copied compactions squared")
_DIST_ORDRE = ("N nuage ordre methode dn md filtre C D mx mx_run survivants_filtre0 el_filtre0 el_compact "
               "el_vol el_C el_local copied compactions k k_mx order_s squared")
FORMATS = {
    _DIST_FN: Format("fN_dist", "dist", "fN", ("serie", "nuage"), "methode", None, "squared", "nuage"),
    "serie nuage methode k secondes squared":
        Format("fN_temps", "temps", "fN", ("serie", "nuage"), "methode", "k", "squared", "nuage"),
    _DIST_ORDRE:
        Format("fou_dist", "dist", "fou", ("N", "nuage", "ordre"), "methode", None, "squared", "rotation"),
    _DIST_ORDRE + " ab2 r2":
        Format("fou_dist_ab", "dist", "fou", ("N", "nuage", "ordre"), "methode", None, "squared", "rotation"),
    "N nuage ordre methode k secondes squared":
        Format("fou_temps", "temps", "fou", ("N", "nuage", "ordre"), "methode", "k", "squared", "rotation"),
    "N nuage ordre methode k secondes md prep filter0 total_interne squared":
        Format("hyb_temps", "temps", "hyb", ("N", "nuage", "ordre"), "methode", "k", "squared", "rotation"),
    "N nuage ordre n_surv squared":
        Format("hyb_surv", "surv", "hyb", ("N", "nuage", "ordre"), None, None, "squared", "rotation"),
    ("forme N nuage methode dist_par_point md_par_point mx_par_point mx_run survivants_filtre0 copied "
     "compactions squared"):
        Format("formes_dist", "dist", "formes", ("forme", "N", "nuage"), "methode", None, "squared", "nuage"),
    "forme N nuage methode k secondes squared":
        Format("formes_temps", "temps", "formes", ("forme", "N", "nuage"), "methode", "k", "squared", "nuage"),
    ("forme N rep methode dist_par_point md_par_point mx_par_point mx_run survivants_filtre0 copied "
     "compactions squared"):
        Format("sphere_dist", "dist", "sphere", ("forme", "N", "rep"), "methode", None, "squared", "nuage"),
    "table forme N rep methode k secondes squared":
        Format("sphere_temps", "temps", "sphere", ("forme", "N", "rep"), "methode", "k", "squared", "nuage"),
    ("e nuage N dn dn_sur_n md filtre C D part_md part_filtre part_C part_D mx_run el_filtre0 el_compact "
     "el_vol el_C el_local jamais compactions squared"):
        Format("cone_e_dist", "dist", "cone_e", ("e", "nuage"), None, None, "squared", "nuage"),
    "e nuage methode k secondes squared":
        Format("cone_e_temps", "temps", "cone_e", ("e", "nuage"), "methode", "k", "squared", "nuage"),
    "modele variante dist_par_point md_par_point mx_par_point mx_run survivants_filtre0 copied compactions squared":
        Format("reels_dist", "dist", "reels", ("modele", "variante"), None, None, "squared", "modele"),
    "modele variante methode k secondes squared":
        Format("reels_temps", "temps", "reels", ("modele", "variante"), "methode", "k", "squared", "modele"),
}

COLS_FICHIERS = ["chemin", "octets", "date", "md5", "crlf", "statut", "copie_de", "format", "mesure", "famille",
                 "variante", "N", "lignes", "nuages", "methodes", "lancements", "squared_multiples",
                 "nuages_trouves", "remarque"]
COLS_NUAGES = ["chemin", "octets", "date", "n", "dim", "generateur", "export", "forme", "N_entete", "rep",
               "graine", "W", "Radius", "Z_height", "e", "axe", "derive", "source", "commande",
               "famille", "variante", "cle", "remarque"]


# ----------------------------------------------------------------------------------------------- clouds
# Header lines written by the generators (format kept: these regular expressions read them).
# 'export of' (export_shapes.py, 21/12/2026) is accepted beside 'export du' (former driver).
RE_EXPORT = re.compile(r"^(\S+\.py) - (?:export du |export of )?(\d{4}-\d\d-\d\d .+)$")
RE_SHAPE = re.compile(r"Shape = (\S+)\s+Dimension = (\d+)\s+N = (\d+)\s+rep = (\d+)\s+graine = (\d+)")
RE_WIDTH = re.compile(r"Width = (\S+)\s+Radius = (\S+)\s+Z_height = (\S+)")
RE_ELONG = re.compile(r"Elongation = (\S+)\s+Elong_axis = \(([^)]*)\)")
RE_GENER = re.compile(r"(\S*gener-points\s.*)$")
RE_SEED = re.compile(r"Random seed = (\d+)")
RE_PLY = re.compile(r"ply2pts\.py - vertices of (\S+)")
RE_ORDONNE = re.compile(r"ordonne_pts\.py : ordre (\w+).*depuis (\S+)$")
RE_TOURNE = re.compile(r"tourne_pts\.py : rotation (\w+).*depuis (\S+)$")
RE_ETIRE = re.compile(r"source = (\S+)\s+x multiplie par e = (\S+)")
RE_BRUIT = re.compile(r"source = (\S+)\s+bruit normal W = (\S+)")   # bruite_pts.py (11/12/2026)
RE_DATA = re.compile(r"^DATA1: (\d+)\s+(\d+)")


def lire_entetes(path: str) -> Tuple[List[Tuple[str, str, str, List[str]]], List[str]]:
    """
    Cuts the file of the headers into blocks.
    Parameters:
        path    file made by the extraction command (entetes_pts.txt)
    Returns:
        ([(path, bytes, date, lines of the block)], [missing roots])
    Raises ValueError if a line precedes the first block or if a block is malformed.
    Side effect: reads the file.
    """
    blocs = []        # type: List[Tuple[str, str, str, List[str]]]
    absentes = []     # type: List[str]
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for num, ligne in enumerate(f, 1):
            ligne = ligne.rstrip("\r\n")
            if ligne.startswith("=== RACINE ABSENTE : "):
                absentes.append(ligne[len("=== RACINE ABSENTE : "):])
            elif ligne.startswith("=== "):
                blocs.append(_ouvrir_bloc(ligne, path, num))
            elif not blocs:
                raise ValueError("%s:%d: line before the first block: %r" % (path, num, ligne))
            else:
                blocs[-1][3].append(ligne)
    return blocs, absentes


def _ouvrir_bloc(ligne: str, path: str, num: int) -> Tuple[str, str, str, List[str]]:
    """
    New block from its line "=== <path>\t<bytes>\t<date>".
    Raises ValueError if the line does not have three fields. No side effects.
    """
    champs = ligne[4:].split("\t")
    if len(champs) != 3:
        raise ValueError("%s:%d: malformed block: %r" % (path, num, ligne))
    return champs[0], champs[1], champs[2][:19], []


def analyser_entete(lignes: List[str]) -> Dict[str, str]:
    """
    Generation parameters read in the lines of a header.
    Parameters:
        lignes  lines of the block ('#' comments and DATA1)
    Returns:
        dictionary (columns of COLS_NUAGES; absent = not found; 'remarque' if DATA1 is missing)
    No side effects.
    """
    d = {}   # type: Dict[str, str]
    for ligne in lignes:
        s = ligne[1:].strip() if ligne.startswith("#") else ligne
        for regex, action in _ACTIONS:
            m = regex.search(s)
            if m:
                action(d, m)
    if "n" not in d:
        d["remarque"] = "data line missing"
    return d


def _a_export(d: Dict[str, str], m: "re.Match") -> None:
    d["generateur"], d["export"] = m.group(1), m.group(2)


def _a_shape(d: Dict[str, str], m: "re.Match") -> None:
    d["forme"], d["N_entete"], d["rep"], d["graine"] = m.group(1), m.group(3), m.group(4), m.group(5)


def _a_width(d: Dict[str, str], m: "re.Match") -> None:
    d["W"], d["Radius"], d["Z_height"] = m.group(1), m.group(2), m.group(3)


def _a_elong(d: Dict[str, str], m: "re.Match") -> None:
    d["e"], d["axe"] = m.group(1), m.group(2).replace(" ", "")


def _a_gener(d: Dict[str, str], m: "re.Match") -> None:
    cmd = m.group(1)
    d["generateur"], d["commande"] = "gener-points", cmd
    opt = re.search(r"-dist (\S+)", cmd)
    if opt:
        d["forme"] = "gener-points:" + opt.group(1)
    opt = re.search(r"-ply (\S+)", cmd)
    if opt:
        d["forme"] = "ply:" + opt.group(1)
    opt = re.search(r"-p (\d+)", cmd)
    if opt:
        d["N_entete"] = opt.group(1)


def _a_seed(d: Dict[str, str], m: "re.Match") -> None:
    d["graine"] = m.group(1)


def _a_ply(d: Dict[str, str], m: "re.Match") -> None:
    d["generateur"], d["forme"] = "ply2pts.py", "ply:" + m.group(1)


def _a_ordonne(d: Dict[str, str], m: "re.Match") -> None:
    d["derive"], d["source"] = "ordre " + m.group(1), m.group(2)


def _a_tourne(d: Dict[str, str], m: "re.Match") -> None:
    d["derive"], d["source"] = "rotation " + m.group(1), m.group(2).replace("\\", "/")


def _a_etire(d: Dict[str, str], m: "re.Match") -> None:
    d["derive"], d["source"] = "x * " + m.group(2), m.group(1)


def _a_bruit(d: Dict[str, str], m: "re.Match") -> None:
    d["derive"], d["source"] = "bruit normal W = " + m.group(2), m.group(1)


def _a_data(d: Dict[str, str], m: "re.Match") -> None:
    d["n"], d["dim"] = m.group(1), m.group(2)


_ACTIONS = [(RE_EXPORT, _a_export), (RE_SHAPE, _a_shape), (RE_WIDTH, _a_width), (RE_ELONG, _a_elong),
            (RE_GENER, _a_gener), (RE_SEED, _a_seed), (RE_PLY, _a_ply), (RE_ORDONNE, _a_ordonne),
            (RE_TOURNE, _a_tourne), (RE_ETIRE, _a_etire), (RE_BRUIT, _a_bruit), (RE_DATA, _a_data)]


def variante_fou(dossier: str) -> str:
    """
    Variant of a cloud of the bishop from its folder: 'fou' -> ''; 'fou_az_e0.3' or 'fou_elong/fou_az_e0.3'
    -> 'az_e0.3'; 'fou_bruit/fou_w0.01' -> 'w0.01'. No side effects.
    """
    dernier = dossier.split("/")[-1]
    return "" if dernier == "fou" else dernier[len("fou_"):]


def _k(**champs: str) -> str:
    """Text key 'name=value|...' in the order of the arguments (Python >= 3.7). No side effects."""
    return "|".join("%s=%s" % (k, v) for k, v in champs.items())


RE_FN = re.compile(r"/f(\d+)/(vol|surf|prisme|etire)/(.+)_(\d+)_s(\d+)\.pts$")
RE_FORMES = re.compile(r"/pts_formes/(.+)_(\d+)_s(\d+)\.pts$")
RE_SPHERE = re.compile(r"/pts_sphere/sphere_x([^_]+)_(\d+)_s(\d+)\.pts$")
RE_SPHERE_W = re.compile(r"/pts_sphere/sphere_w([^_]+)_(\d+)_s(\d+)\.pts$")   # noisy sphere (11/12/2026)
RE_CONE_E = re.compile(r"/pts_cone_e/cone_creux_w0_e([^_]+)_(\d+)_s(\d+)\.pts$")
RE_FOU = re.compile(r"/pts/(fou[^/]*(?:/fou_[^/]+)?)/fou_(\d+)_s(\d+)_([\w.-]+)\.pts$")
RE_REEL = re.compile(r"^/home/[^/]+/([^/]+)\.pts$")


def cle_nuage(chemin: str) -> Tuple[str, str, str, str]:
    """
    Family, variant, key and remark of a cloud from its path (conventions of the measurement scripts:
    mb_fN.sh, mb_formes.sh, mb_sphere_ref.sh, mb_cone_e.sh, mb_var.sh, mb_reels_ref.sh).
    Parameters:
        chemin  absolute path of the cloud (as written in ENTETES)
    Returns:
        (famille, variante, cle, remarque); famille '' if the cloud belongs to no known campaign
    No side effects.
    """
    m = RE_FN.search(chemin)
    if m:
        rem = "" if m.group(1) == m.group(4) else "N of the folder differs from the N of the name"
        return "fN", "", _k(N=m.group(4), serie=m.group(2) + "/" + m.group(3), nuage=m.group(5)), rem
    m = RE_FORMES.search(chemin)
    if m:
        return "formes", "", _k(forme=m.group(1), N=m.group(2), nuage=m.group(3)), ""
    m = RE_SPHERE.search(chemin)
    if m:
        return "sphere", "", _k(forme="sphere d=" + m.group(1), N=m.group(2), rep=m.group(3)), \
            "d read in the name"
    m = RE_SPHERE_W.search(chemin)
    if m:
        return "sphere", "", _k(forme="sphere w=" + m.group(1), N=m.group(2), rep=m.group(3)), \
            "W read in the name"
    m = RE_CONE_E.search(chemin)
    if m:
        return "cone_e", "", _k(e=m.group(1), N=m.group(2), nuage=m.group(3)), ""
    m = RE_FOU.search(chemin)
    if m:
        return "fou", variante_fou(m.group(1)), _k(N=m.group(2), nuage=m.group(3), ordre=m.group(4)), ""
    m = RE_REEL.search(chemin)
    if m:
        return cle_reel(m.group(1))
    return "", "", "", ""


def cle_reel(stem: str) -> Tuple[str, str, str, str]:
    """
    Key of a real model (mb_reels_ref.sh): <model>_s0 = ref; <base>_blk1_<N>_s1 or <base>_blk1_s1 = mel.
    The other copies (blk16, blk256, mel_...) serve no reference campaign.
    No side effects.
    """
    if stem.endswith("_s0"):
        return "reels", "", _k(modele=stem, variante="ref"), ""
    m = re.match(r"^(.*)_blk1_(\d+)_s1$", stem)
    if m:
        return "reels", "", _k(modele="%s_%s_s0" % (m.group(1), m.group(2)), variante="mel"), ""
    m = re.match(r"^(.*)_blk1_s1$", stem)
    if m:
        return "reels", "", _k(modele=m.group(1) + "_s0", variante="mel"), ""
    return "", "", "", "order copy outside the reference campaigns"


def table_nuages(blocs: List[Tuple[str, str, str, List[str]]]) -> List[Dict[str, str]]:
    """
    Rows of nuages.tsv. Parameters: blocks of lire_entetes. Returns: rows (dict). No side effects.
    """
    lignes = []
    for chemin, octets, date, contenu in blocs:
        d = analyser_entete(contenu)
        famille, variante, cle, rem = cle_nuage(chemin)
        rems = [r for r in (d.get("remarque", ""), rem) if r]
        if not d.get("generateur"):
            rems.append("generator not found in the header")
        d.update(chemin=chemin, octets=octets, date=date, famille=famille, variante=variante, cle=cle,
                 remarque="; ".join(rems))
        lignes.append(d)
    return lignes


# -------------------------------------------------------------------------------------------------- files
def lire_tsv(path: str) -> Tuple[bytes, List[str], List[List[str]]]:
    """
    Reads a file (raw bytes) and, if it is text, its header and its TSV lines.
    Parameters:
        path    file
    Returns:
        (raw bytes, header, lines); CRLF or LF line ends; empty lines ignored
    Side effect: reads the file.
    """
    brut = open(path, "rb").read()
    texte = brut.decode("utf-8", errors="replace").replace("\r\n", "\n")
    lignes = [l.split("\t") for l in texte.split("\n") if l.strip()]
    if not lignes:
        return brut, [], []
    return brut, lignes[0], lignes[1:]


def rotation(ordre: str) -> str:
    """Rotation of an order of the bishop: 'mel-rx45' -> 'rx45'; mel, bh, hb, tour -> '-'. No side effects."""
    i = ordre.find("-r")
    return ordre[i + 1:] if i >= 0 else "-"


def groupe_squared(fmt: Format, rec: Dict[str, str]) -> Tuple[str, ...]:
    """
    Group of lines that must have a single squared diameter: the cloud; for the bishop, (N, cloud, rotation);
    for the real models, the model (ref and mel have the same points). No side effects.
    """
    if fmt.groupe_sq == "rotation":
        return rec["N"], rec["nuage"], rotation(rec["ordre"])
    if fmt.groupe_sq == "modele":
        return (rec["modele"],)
    return tuple(rec[c] for c in fmt.nuage)


def resumer(fmt: Format, entete: List[str], lignes: List[List[str]]) -> Dict[str, str]:
    """
    Summary of the content of a raw TSV: N, number of clouds, methods, runs, multiple squared diameters.
    Parameters:
        fmt, entete, lignes   recognized format, header, data lines
    Returns:
        columns of fichiers.tsv ('remarque' if some lines do not have the right number of fields)
    No side effects.
    """
    recs = [dict(zip(entete, l)) for l in lignes if len(l) == len(entete)]
    mal = len(lignes) - len(recs)
    nuages = {tuple(r[c] for c in fmt.nuage) for r in recs}
    meth = Counter(r[fmt.methode] for r in recs) if fmt.methode else Counter({"-": len(recs)})
    lanc = defaultdict(Counter)   # type: Dict[str, Counter]
    for r in recs:
        lanc[r[fmt.methode] if fmt.methode else "-"][tuple(r[c] for c in fmt.nuage)] += 1
    sq = defaultdict(set)         # type: Dict[Tuple[str, ...], Set[str]]
    for r in recs:
        if fmt.squared and r[fmt.squared] not in ("-", ""):
            sq[groupe_squared(fmt, r)].add(r[fmt.squared])
    res = {
        "N": ",".join(sorted({r["N"] for r in recs}, key=int)) if "N" in entete else "",
        "nuages": str(len(nuages)),
        "methodes": ";".join("%s:%d" % kv for kv in sorted(meth.items())),
        # method:clouds x runs min-max (a method may not cover every cloud)
        "lancements": ";".join("%s:%dx%d-%d" % (m, len(c), min(c.values()), max(c.values()))
                               for m, c in sorted(lanc.items())),
        "squared_multiples": str(sum(1 for v in sq.values() if len(v) > 1)),
    }
    if mal:
        res["remarque"] = "%d lines of wrong length ignored" % mal
    return res


RE_DOSSIER_VAR = re.compile(r"^(?:%s)_(?:fou_)?(.+)$" % "|".join(("res", "hyb")))
RE_SUFFIXE_VAR = re.compile(r"_(?:%s)_?((?:a[gxz]_e|w)[0-9.e+-]+)\.tsv$" % "|".join(("dist", "temps", "surv")))


def variante_fichier(rel: str) -> str:
    """
    Variant of a results file from its folder res_.../hyb_... or from the suffix of its name:
    res_w0.01 -> 'w0.01'; res_fou_az_e0.3 -> 'az_e0.3'; ..._temps_ax_e2.tsv -> 'ax_e2'. No side effects.
    """
    for partie in reversed(rel.split("/")[:-1]):
        m = RE_DOSSIER_VAR.match(partie)
        if m and m.group(1) not in ("fou", "etire204800", "etire_cercle_apex"):
            return m.group(1)
    m = RE_SUFFIXE_VAR.search(rel)
    return m.group(1) if m else ""


def n_du_nom(rel: str) -> str:
    """N of an mb_fN file from its name (mb_f12800_...); '' otherwise. No side effects."""
    m = re.search(r"mb_f(\d+)_", rel.split("/")[-1])
    return m.group(1) if m else ""


def cle_resultat(fmt: Format, rec: Dict[str, str], n_fichier: str) -> Optional[str]:
    """
    Key of the cloud of a result line, built as cle_nuage() (None for the hybrid, whose clouds depend on
    the options of the run). No side effects.
    """
    f = fmt.famille
    if f == "fN":
        return _k(N=n_fichier, serie=rec["serie"], nuage=rec["nuage"])
    if f == "fou":
        return _k(N=rec["N"], nuage=rec["nuage"], ordre=rec["ordre"])
    if f == "formes":
        return _k(forme=rec["forme"], N=rec["N"], nuage=rec["nuage"])
    if f == "sphere":
        return _k(forme=rec["forme"], N=rec["N"], rep=rec["rep"])
    if f == "cone_e":
        return _k(e=rec["e"], N=rec.get("N", "51200"), nuage=rec["nuage"])
    if f == "reels":
        return _k(modele=rec["modele"], variante=rec["variante"])
    return None


def nuages_trouves(fmt: Format, entete: List[str], lignes: List[List[str]], n_fichier: str, variante: str,
                   connus: Set[Tuple[str, str, str]]) -> str:
    """
    'found/total' of the distinct clouds of a raw TSV present in nuages.tsv ('-' for the hybrid).
    No side effects.
    """
    cles = set()
    for l in lignes:
        if len(l) == len(entete):
            c = cle_resultat(fmt, dict(zip(entete, l)), n_fichier)
            if c is None:
                return "-"
            cles.add(c)
    return "%d/%d" % (sum(1 for c in cles if (fmt.famille, variante, c) in connus), len(cles))


def score_canonique(rel: str, groupe: List[str]) -> int:
    """
    Penalty of a file among identical copies (the smallest score is the original):
    old/ +8, gathering folder +4, name with ' (' +2, name not starting with 'mb_' +1,
    name without a variant suffix while another copy has one +1. No side effects.
    """
    parties = rel.split("/")
    nom = parties[-1]
    s = 8 if parties[0] == "old" else 0
    s += 4 if AGREGATS & set(parties[:-1]) else 0
    s += 2 if " (" in nom else 0
    s += 0 if nom.startswith("mb_") else 1
    avec_suffixe = [g for g in groupe if variante_fichier("x/" + g.split("/")[-1])]
    if avec_suffixe and not variante_fichier("x/" + nom):
        s += 1
    return s


def table_fichiers(runs: str, connus: Set[Tuple[str, str, str]]) -> List[Dict[str, str]]:
    """
    Rows of fichiers.tsv for every file of RUNS.
    Parameters:
        runs    folder of the results
        connus  set of the (famille, variante, cle) of nuages.tsv
    Returns:
        rows (dict), sorted by path
    Side effect: reads every file of RUNS.
    """
    lignes = {}       # type: Dict[str, Dict[str, str]]
    par_md5 = defaultdict(list)   # type: Dict[str, List[str]]
    for dp, _, noms in os.walk(runs):
        for nom in noms:
            p = os.path.join(dp, nom)
            rel = os.path.relpath(p, runs).replace(os.sep, "/")
            lignes[rel] = decrire_fichier(p, rel, connus)
            if rel.endswith(".tsv"):
                par_md5[lignes[rel]["md5"]].append(rel)
    for groupe in par_md5.values():
        marquer_copies(groupe, lignes)
    return [lignes[k] for k in sorted(lignes)]


def decrire_fichier(p: str, rel: str, connus: Set[Tuple[str, str, str]]) -> Dict[str, str]:
    """
    Row of fichiers.tsv of one file, without the copy status (set later by marquer_copies).
    Side effect: reads the file.
    """
    brut, entete, data = lire_tsv(p)
    st = os.stat(p)
    d = {"chemin": rel, "octets": str(st.st_size), "md5": hashlib.md5(brut.replace(b"\r\n", b"\n")).hexdigest(),
         "date": _date(st.st_mtime), "crlf": "1" if b"\r\n" in brut else "0", "variante": variante_fichier(rel),
         "lignes": str(len(data)), "remarque": ""}
    ext = os.path.splitext(rel)[1]
    if ext != ".tsv":
        d.update(statut=EXT_STATUT.get(ext, "autre"), lignes="")
        return d
    fmt = FORMATS.get(" ".join(entete))
    d["statut"] = statut_tsv(rel, fmt)
    if fmt is None:
        return d
    d.update(format=fmt.ident, mesure=fmt.mesure, famille=fmt.famille)
    d.update(resumer(fmt, entete, data))
    n_f = n_du_nom(rel)
    if fmt.famille == "fN":
        d["N"] = n_f
    d["nuages_trouves"] = nuages_trouves(fmt, entete, data, n_f, d["variante"], connus)
    if d["statut"] == "brut-ref" and d["date"] < DATE_REF:
        d["remarque"] = _ajoute(d["remarque"], "date before the reference version")
    return d


def statut_tsv(rel: str, fmt: Optional[Format]) -> str:
    """Status of a TSV apart from copies (ancien, reglage, derive, inconnu, a-verifier, brut-ref). No side effects."""
    parties = rel.split("/")
    if parties[0] == "old":
        return "ancien"
    if parties[-1] in REGLAGES:
        return "reglage"
    if fmt is None:
        return "derive" if RE_DERIVE.search(parties[-1]) else "inconnu"
    if AGREGATS & set(parties[:-1]):
        return "a-verifier"
    return "brut-ref"


def marquer_copies(groupe: List[str], lignes: Dict[str, Dict[str, str]]) -> None:
    """
    In a group of TSV with the same content, keeps the original (smallest score_canonique, then
    alphabetical order) and marks the others 'copie'. A tie on the score is reported in the remark.
    Side effect: modifies the rows of the group in 'lignes'.
    """
    if len(groupe) < 2:
        return
    tri = sorted(groupe, key=lambda r: (score_canonique(r, groupe), r))
    canon = tri[0]
    if score_canonique(tri[1], groupe) == score_canonique(canon, groupe):
        lignes[canon]["remarque"] = _ajoute(lignes[canon]["remarque"], "original chosen by alphabetical order")
    for r in tri[1:]:
        lignes[r]["statut"], lignes[r]["copie_de"] = "copie", canon
        if lignes[r]["crlf"] != lignes[canon]["crlf"]:
            lignes[r]["remarque"] = _ajoute(lignes[r]["remarque"], "identical up to the line ends")


def _ajoute(rem: str, texte: str) -> str:
    """Adds 'texte' to a remark. No side effects."""
    return texte if not rem else rem + "; " + texte


def _date(t: float) -> str:
    """Local date 'YYYY-MM-DD HH:MM:SS' of a POSIX time. No side effects."""
    import time
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t))


# --------------------------------------------------------------------------------------------------- main
def ecrire(path: str, colonnes: List[str], lignes: List[Dict[str, str]]) -> None:
    """Writes a TSV (fixed columns, missing fields empty). Side effect: writes the file."""
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
        w.writerow(colonnes)
        for l in lignes:
            w.writerow([l.get(c, "") for c in colonnes])


def verifier_sortie(runs: str, sortie: str, ecraser: bool) -> None:
    """
    Stops (SystemExit) if SORTIE is in RUNS, or already holds fichiers.tsv / nuages.tsv without --ecraser.
    Side effect: creates SORTIE if absent.
    """
    r, s = os.path.realpath(runs), os.path.realpath(sortie)
    if s == r or s.startswith(r + os.sep):
        sys.exit("SORTIE (%s) is in RUNS: stop (no writing in RUNS)." % sortie)
    for nom in ("fichiers.tsv", "nuages.tsv"):
        if os.path.exists(os.path.join(sortie, nom)) and not ecraser:
            sys.exit("%s already exists in %s: stop (--ecraser to replace it)." % (nom, sortie))
    os.makedirs(sortie, exist_ok=True)


def bilan(fichiers: List[Dict[str, str]], nuages: List[Dict[str, str]], absentes: List[str]) -> None:
    """Summary on screen. Side effect: writes on stdout."""
    print("Files: %d" % len(fichiers))
    for st, n in sorted(Counter(f["statut"] for f in fichiers).items()):
        print("  %-12s %d" % (st, n))
    bruts = [f for f in fichiers if f["statut"] == "brut-ref"]
    print("Raw reference TSV per family and quantity:")
    for k, n in sorted(Counter((f["famille"], f["mesure"]) for f in bruts).items()):
        print("  %-8s %-6s %d" % (k[0], k[1], n))
    sq = [f["chemin"] for f in bruts if f.get("squared_multiples", "0") != "0"]
    print("Raw TSV with several squared diameters in a group (expected 0): %d" % len(sq))
    for c in sq:
        print("  " + c)
    inc = [f for f in bruts if f.get("nuages_trouves", "-") != "-"
           and f["nuages_trouves"].split("/")[0] != f["nuages_trouves"].split("/")[1]]
    print("Raw TSV with clouds missing from the headers: %d" % len(inc))
    for f in inc:
        print("  %s  %s" % (f["nuages_trouves"], f["chemin"]))
    print("Clouds: %d; without family: %d; with a remark: %d"
          % (len(nuages), sum(1 for n in nuages if not n["famille"]), sum(1 for n in nuages if n["remarque"])))
    print("Roots missing from the headers: %s" % (", ".join(absentes) if absentes else "none"))


def main() -> None:
    """Entry point. Side effects: reads RUNS and ENTETES, writes SORTIE/fichiers.tsv and SORTIE/nuages.tsv."""
    ap = argparse.ArgumentParser(description="Inventory of the results (RUNS) and of the clouds (ENTETES).")
    ap.add_argument("runs")
    ap.add_argument("entetes")
    ap.add_argument("sortie")
    ap.add_argument("--ecraser", action="store_true", help="replace existing fichiers.tsv and nuages.tsv")
    a = ap.parse_args()
    if not os.path.isdir(a.runs):
        sys.exit("RUNS (%s) is not a folder: stop." % a.runs)
    try:
        blocs, absentes = lire_entetes(a.entetes)
    except (OSError, ValueError) as e:
        sys.exit("ENTETES unreadable: %s" % e)
    verifier_sortie(a.runs, a.sortie, a.ecraser)   # after reading: no empty folder created on error
    nuages = table_nuages(blocs)
    connus = {(n["famille"], n["variante"], n["cle"]) for n in nuages if n["famille"]}
    fichiers = table_fichiers(a.runs, connus)
    ecrire(os.path.join(a.sortie, "fichiers.tsv"), COLS_FICHIERS, fichiers)
    ecrire(os.path.join(a.sortie, "nuages.tsv"), COLS_NUAGES, nuages)
    bilan(fichiers, nuages, absentes)


if __name__ == "__main__":
    main()
