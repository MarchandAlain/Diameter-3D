"""
tables.py - building of the tables (26/11/2026): times or distances per series and per size, with
quartiles over the clouds and paired ratios; exponents per series. No input or output.
To add or remove a column: METHODES, RAPPORTS, COLS_ID.
"""
import math
from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import noms as nm
import stats
from lecture import Mesure

METHODES = {"temps": ("radial", "exact", "peled"), "dist": ("radial", "exact")}   # methods per quantity
PREFIXE = {"radial": "Rad", "exact": "MB", "peled": "Pel"}
RAPPORTS = {"temps": (("exact", "radial"), ("peled", "radial")), "dist": (("exact", "radial"),)}
COLS_ID = ["nom", "groupe", "famille", "cle", "variante", "ordre", "axe", "e", "d", "W"]
UNITE = {"temps": "ms", "dist": "D/N"}

Ligne = Dict[str, object]


def _filtrer(mesures: List[Mesure], mesure: str, reglage: str, ns: Optional[Sequence[int]]) -> List[Mesure]:
    """Measurements of one quantity, radial with the requested setting, requested sizes (None: all). No side effects."""
    meth = METHODES[mesure]
    return [m for m in mesures if m.mesure == mesure and m.methode in meth
            and (m.methode != "radial" or m.reglage == reglage) and (ns is None or m.N in ns)]


def _serie(m: Mesure) -> Tuple:
    """Identity of a series (without the size). No side effects."""
    return (m.famille, m.variante, m.serie, m.e_colonne, m.ordre)


def _identite(cle: Tuple, table_noms: Dict[Tuple[str, str], nm.Nom]) -> Tuple[Ligne, Tuple]:
    """
    Identity columns of a series and sort key (group, rank in noms_formes.tsv, variant, order, e, d, W).
    No side effects.
    """
    famille, variante, serie, e_col, ordre = cle
    p = nm.decoder(famille, serie, variante, e_col)
    n = table_noms[(famille, p.cle_base)]
    ident = {"nom": n.nom, "groupe": n.groupe, "famille": famille, "cle": serie, "variante": variante,
             "ordre": ordre, "axe": p.axe, "e": p.e, "d": p.d, "W": p.W}
    tri = (nm.ORDRE_GROUPES.index(n.groupe), n.rang, variante, ordre, _num(p.e), _num(p.d), _num(p.W))
    return ident, tri


def _num(s: str) -> float:
    """Number for sorting ('' -> -1). No side effects."""
    return float(s) if s else -1.0


def _noms_des(series: List[Tuple], table_noms: Dict[Tuple[str, str], nm.Nom]) -> None:
    """Checks that every series has a name (ValueError otherwise, with the list). No side effects."""
    nm.nommer(table_noms, [(c[0], nm.decoder(c[0], c[2], c[1], c[3]).cle_base) for c in series])


def table_mesures(mesures: List[Mesure], mesure: str, reglage: str, ns: Optional[Sequence[int]],
                  table_noms: Dict[Tuple[str, str], nm.Nom], methode_q: str) -> List[Ligne]:
    """
    One row per (series, N): for each method, number of clouds and median, Q1, Q3 over the clouds of the
    medians of the runs; for each ratio (num / den), median, Q1, Q3 and number of the ratios computed
    cloud by cloud on the common clouds.
    Parameters:
        mesures     records (lecture.charger)
        mesure      'temps' (times) or 'dist' (distances per point)
        reglage     setting of the radial filter (def, file, fileN)
        ns          sizes kept (None: all)
        table_noms  noms.charger_noms
        methode_q   'inclusive' or 'exclusive'
    Returns: rows sorted by (group, order of noms_formes.tsv, variant, order, e, d, W, N)
    Raises ValueError (series without a name, statistics impossible). No side effects.
    """
    par = defaultdict(lambda: defaultdict(list))   # type: Dict[Tuple, Dict[str, List[Tuple[str, float]]]]
    for m in _filtrer(mesures, mesure, reglage, ns):
        par[_serie(m) + (m.N,)][m.methode].append((m.nuage, m.valeur))
    _noms_des([k[:-1] for k in par], table_noms)
    lignes = []
    for cle, par_meth in par.items():
        ident, tri = _identite(cle[:-1], table_noms)
        ligne = dict(ident, N=cle[-1])
        ligne.update(_colonnes(mesure, par_meth, methode_q))
        lignes.append((tri + (cle[-1],), ligne))
    return [l for _, l in sorted(lignes, key=lambda t: t[0])]


def _colonnes(mesure: str, par_meth: Dict[str, List[Tuple[str, float]]], methode_q: str) -> Ligne:
    """Statistical columns of a row (missing method: empty cells). No side effects."""
    med = {m: stats.mediane_par_nuage(v) for m, v in par_meth.items()}
    col = {}   # type: Ligne
    for m in METHODES[mesure]:
        p = PREFIXE[m]
        col[p + "_nuages"] = len(med.get(m, {}))
        if med.get(m):
            q1, q2, q3 = stats.quartiles(list(med[m].values()), methode_q)
            col.update({p + "_med": q2, p + "_Q1": q1, p + "_Q3": q3})
    for num, den in RAPPORTS[mesure]:
        p = PREFIXE[num] + "/" + PREFIXE[den]
        r = stats.rapports_apparies(med.get(num, {}), med.get(den, {}))
        col[p + "_nuages"] = len(r)
        if r:
            q1, q2, q3 = stats.quartiles(r, methode_q)
            col.update({p + "_med": q2, p + "_Q1": q1, p + "_Q3": q3})
    return col


def colonnes_mesures(mesure: str) -> List[str]:
    """Order of the columns of table_mesures. No side effects."""
    cols = COLS_ID + ["N"]
    for m in METHODES[mesure]:
        cols += [PREFIXE[m] + s for s in ("_med", "_Q1", "_Q3", "_nuages")]
    for num, den in RAPPORTS[mesure]:
        cols += [PREFIXE[num] + "/" + PREFIXE[den] + s for s in ("_med", "_Q1", "_Q3", "_nuages")]
    return cols


def table_exposants(mesures: List[Mesure], mesure: str, reglage: str, ns: Optional[Sequence[int]],
                    table_noms: Dict[Tuple[str, str], nm.Nom], tirages: int = 0, graine: int = 1) -> List[Ligne]:
    """
    One row per series: for each method, exponent k (least squares in log-log over the available sizes,
    at least two) and slopes between consecutive sizes. Fitted quantity: median over the clouds of the
    medians of the runs, multiplied by N for the distances (D/N x N = distances).
    95 % confidence interval (k_IC_bas, k_IC_haut) by bootstrap over the clouds (stats.ic_bootstrap_pente)
    if tirages > 0.
    Parameters: as table_mesures (without the quartiles); tirages (0: no interval), graine
    Returns: rows sorted as table_mesures
    Raises ValueError (series without a name). No side effects.
    """
    par = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for m in _filtrer(mesures, mesure, reglage, ns):
        par[_serie(m)][m.methode][m.N].append((m.nuage, m.valeur))
    _noms_des(list(par), table_noms)
    lignes = []
    for cle, par_meth in par.items():
        ident, tri = _identite(cle, table_noms)
        ligne = dict(ident)
        for meth in METHODES[mesure]:
            ligne.update(_exposant(PREFIXE[meth], par_meth.get(meth, {}), mesure, tirages, graine))
        lignes.append((tri, ligne))
    return [l for _, l in sorted(lignes, key=lambda t: t[0])]


def _exposant(prefixe: str, par_n: Dict[int, List[Tuple[str, float]]], mesure: str, tirages: int,
              graine: int) -> Ligne:
    """Exponent columns of one method (fewer than two sizes: k and interval empty). No side effects."""
    ns = sorted(par_n)
    # values per cloud (median of the runs), x N for the distances (D/N x N = distances)
    par_taille = {n: [v * (n if mesure == "dist" else 1) for v in stats.mediane_par_nuage(par_n[n]).values()]
                  for n in ns}
    ys = [stats.mediane(par_taille[n]) for n in ns]
    col = {prefixe + "_tailles": ",".join(str(n) for n in ns)}   # type: Ligne
    if len(ns) >= 2:
        col[prefixe + "_k"] = stats.pente(ns, ys)
        col[prefixe + "_pentes"] = "; ".join("%d-%d:%.3f" % p for p in stats.pentes_consecutives(ns, ys))
        if tirages > 0:
            lo, hi = stats.ic_bootstrap_pente(par_taille, tirages, graine)
            col.update({prefixe + "_k_IC_bas": lo, prefixe + "_k_IC_haut": hi})
    return col


def colonnes_exposants(mesure: str) -> List[str]:
    """Order of the columns of table_exposants. No side effects."""
    cols = list(COLS_ID)
    for m in METHODES[mesure]:
        cols += [PREFIXE[m] + s for s in ("_k", "_k_IC_bas", "_k_IC_haut", "_pentes", "_tailles")]
    return cols


def formater(x: object, chiffres: int, virgule: bool) -> str:
    """
    Text of a cell: number with 'chiffres' significant digits, without exponential notation
    (readable by Excel), integers as they are, optional decimal comma. No side effects.
    """
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return "" if x is None else str(x)
    if isinstance(x, int):
        return str(x)
    if x == 0 or not math.isfinite(x):
        s = "0" if x == 0 else str(x)
    else:
        dec = max(0, chiffres - 1 - int(math.floor(math.log10(abs(x)))))
        s = "%.*f" % (dec, x)
    return s.replace(".", ",") if virgule else s
