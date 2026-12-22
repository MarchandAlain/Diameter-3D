"""
stats.py - pure statistical functions (26/11/2026): median, quartiles, median per cloud,
paired ratios, exponents and their bootstrap confidence interval. No input or output.
"""
import math
import random
import statistics
from typing import Dict, Hashable, Iterable, List, Sequence, Tuple

METHODES_QUARTILES = ("inclusive", "exclusive")


def mediane(xs: Sequence[float]) -> float:
    """
    Median.
    Parameters: xs  values (at least one)
    Returns: the median
    Raises ValueError if xs is empty. No side effects.
    """
    if not xs:
        raise ValueError("median of an empty list")
    return statistics.median(xs)


def quartiles(xs: Sequence[float], methode: str = "inclusive") -> Tuple[float, float, float]:
    """
    First quartile, median and third quartile.
    Parameters:
        xs       values (at least one; a single value gives (x, x, x))
        methode  'inclusive' (Excel QUARTILE.INC, numpy default) or 'exclusive' (Excel QUARTILE.EXC)
    Returns:
        (q1, median, q3)
    Raises ValueError if xs is empty or the method is unknown. No side effects.
    """
    if methode not in METHODES_QUARTILES:
        raise ValueError("unknown quartile method: %r (expected %s)" % (methode, METHODES_QUARTILES))
    if not xs:
        raise ValueError("quartiles of an empty list")
    if len(xs) == 1:
        return xs[0], xs[0], xs[0]
    q1, med, q3 = statistics.quantiles(xs, n=4, method=methode)
    return q1, med, q3


def mediane_par_nuage(valeurs: Iterable[Tuple[Hashable, float]]) -> Dict[Hashable, float]:
    """
    Median of the runs of each cloud.
    Parameters: valeurs  pairs (cloud, value of one run)
    Returns: {cloud: median of its runs}
    No side effects.
    """
    par = {}   # type: Dict[Hashable, List[float]]
    for nuage, v in valeurs:
        par.setdefault(nuage, []).append(v)
    return {n: mediane(vs) for n, vs in par.items()}


def rapports_apparies(num: Dict[Hashable, float], den: Dict[Hashable, float]) -> List[float]:
    """
    Ratios num / den cloud by cloud, on the clouds present on both sides only.
    Parameters: num, den  {cloud: value}
    Returns: list of the ratios (its length = number of common clouds), sorted by cloud
    Raises ValueError if a common denominator is zero. No side effects.
    """
    communs = sorted(set(num) & set(den), key=str)
    for n in communs:
        if den[n] == 0:
            raise ValueError("zero denominator for cloud %r" % (n,))
    return [num[n] / den[n] for n in communs]


def _logs(ns: Sequence[float], ys: Sequence[float]) -> Tuple[List[float], List[float]]:
    """Logarithms of two positive sequences of the same length. Raises ValueError otherwise. No side effects."""
    if len(ns) != len(ys):
        raise ValueError("different lengths: %d sizes, %d values" % (len(ns), len(ys)))
    if any(v <= 0 for v in list(ns) + list(ys)):
        raise ValueError("zero or negative value in a log-log fit")
    return [math.log(v) for v in ns], [math.log(v) for v in ys]


def pente(ns: Sequence[float], ys: Sequence[float]) -> float:
    """
    Exponent k of y ~ N^k: least-squares slope of log y against log N
    (with two sizes, the slope between the two points).
    Parameters: ns sizes (at least two distinct), ys positive values
    Returns: k
    Raises ValueError if fewer than two distinct sizes or a value <= 0. No side effects.
    """
    lx, ly = _logs(ns, ys)
    if len(set(lx)) < 2:
        raise ValueError("at least two distinct sizes are needed")
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    sxx = sum((x - mx) ** 2 for x in lx)
    return sum((x - mx) * (y - my) for x, y in zip(lx, ly)) / sxx


def pentes_consecutives(ns: Sequence[float], ys: Sequence[float]) -> List[Tuple[float, float, float]]:
    """
    Slope between each pair of successive sizes (in increasing order of N).
    Parameters: ns distinct sizes, ys positive values
    Returns: [(N1, N2, k), ...]
    Raises ValueError as pente(). No side effects.
    """
    lx, ly = _logs(ns, ys)
    pts = sorted(zip(ns, lx, ly))
    return [(a[0], b[0], (b[2] - a[2]) / (b[1] - a[1])) for a, b in zip(pts, pts[1:])]


def _quantile_lineaire(xs_tries: Sequence[float], p: float) -> float:
    """Quantile p (0 <= p <= 1) of a sorted list, linear interpolation (inclusive convention). No side effects."""
    pos = p * (len(xs_tries) - 1)
    i = int(math.floor(pos))
    if i >= len(xs_tries) - 1:
        return xs_tries[-1]
    return xs_tries[i] + (pos - i) * (xs_tries[i + 1] - xs_tries[i])


def ic_bootstrap_pente(par_taille: Dict[int, Sequence[float]], tirages: int, graine: int,
                       niveau: float = 0.95) -> Tuple[float, float]:
    """
    Confidence interval of the exponent by bootstrap over the clouds: at each draw, for each size,
    as many clouds drawn with replacement as there are, median, then pente(); bounds = quantiles
    (1 - niveau)/2 and (1 + niveau)/2 of the slopes. The sizes are drawn independently (different clouds).
    Parameters:
        par_taille  {N: values per cloud (medians of the runs), positive}; at least two sizes
        tirages     number of draws (> 0)
        graine      seed of the generator (reproducible result)
        niveau      confidence level (0 < niveau < 1)
    Returns: (lower bound, upper bound)
    Raises ValueError (fewer than two sizes, size without cloud, invalid parameters).
    No side effects (local generator).
    """
    if tirages <= 0 or not 0 < niveau < 1:
        raise ValueError("tirages > 0 and 0 < niveau < 1 expected")
    ns = sorted(par_taille)
    if len(ns) < 2 or any(len(par_taille[n]) == 0 for n in ns):
        raise ValueError("at least two sizes with clouds are needed")
    rng = random.Random(graine)
    ks = []
    for _ in range(tirages):
        ys = [mediane(rng.choices(par_taille[n], k=len(par_taille[n]))) for n in ns]
        ks.append(pente(ns, ys))
    ks.sort()
    a = (1.0 - niveau) / 2.0
    return _quantile_lineaire(ks, a), _quantile_lineaire(ks, 1.0 - a)
