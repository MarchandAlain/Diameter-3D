"""
test_stats.py - hand-computed cases for stats.py.  python3 test_stats.py  (output: OK or the failure)
"""
import math

import stats


def proche(a: float, b: float) -> bool:
    """Equality within 1e-12 (relative). No side effects."""
    return abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b))


def test_quartiles() -> None:
    """8 values 1..8: inclusive Q1 = 2 + 0.75 = 2.75, Q3 = 6.25; exclusive Q1 = 2.25, Q3 = 6.75."""
    xs = [8, 3, 1, 5, 2, 7, 4, 6]
    assert stats.quartiles(xs) == (2.75, 4.5, 6.25), stats.quartiles(xs)
    assert stats.quartiles(xs, "exclusive") == (2.25, 4.5, 6.75), stats.quartiles(xs, "exclusive")
    assert stats.quartiles([5.0]) == (5.0, 5.0, 5.0)
    # 16 values 1..16: inclusive, position 1 + 15/4 = 4.75 -> 4.75; Q3 position 12.25 -> 12.25
    assert stats.quartiles(list(range(1, 17))) == (4.75, 8.5, 12.25)


def test_mediane_par_nuage() -> None:
    """Two clouds, 5 and 3 runs."""
    m = stats.mediane_par_nuage([(0, 5), (0, 1), (0, 3), (0, 2), (0, 4), (1, 10), (1, 30), (1, 20)])
    assert m == {0: 3, 1: 20}, m


def test_rapports() -> None:
    """Only the common clouds count."""
    r = stats.rapports_apparies({0: 10.0, 1: 6.0, 2: 1.0}, {0: 2.0, 1: 3.0})
    assert r == [5.0, 2.0], r


def test_pentes() -> None:
    """y = 3 N^1.5 exactly: slope 1.5; with a bend: 1 then 2."""
    ns = [12800, 204800, 1638400]
    assert proche(stats.pente(ns, [3 * n ** 1.5 for n in ns]), 1.5)
    ys = [12800.0, 204800.0, 204800.0 * 64]          # x16 in N: x16; x8 in N: x64
    p = stats.pentes_consecutives(ns, ys)
    assert proche(p[0][2], 1.0) and proche(p[1][2], 2.0), p
    # least squares over the bend: slope between 1 and 2
    k = stats.pente(ns, ys)
    assert 1.0 < k < 2.0 and math.isfinite(k), k


def test_erreurs() -> None:
    """Empty lists, a single size, a zero value."""
    for f, args in ((stats.mediane, ([],)), (stats.quartiles, ([],)), (stats.pente, ([1, 1], [2, 3])),
                    (stats.pente, ([1, 2], [0, 3])), (stats.quartiles, ([1, 2], "autre"))):
        try:
            f(*args)
        except ValueError:
            continue
        raise AssertionError("%s%r should have raised ValueError" % (f.__name__, args))


def test_ic_bootstrap() -> None:
    """Identical clouds following an exact law: interval reduced to k; noisy data: interval containing k, reproducible."""
    ns = [12800, 204800, 1638400]
    exact = {n: [2.0 * n ** 1.5] * 8 for n in ns}
    lo, hi = stats.ic_bootstrap_pente(exact, 200, 1)
    assert proche(lo, 1.5) and proche(hi, 1.5), (lo, hi)
    bruit = {n: [n ** 1.2 * f for f in (0.8, 0.9, 0.95, 1.0, 1.0, 1.05, 1.1, 1.3)] for n in ns}
    k = stats.pente(ns, [stats.mediane(bruit[n]) for n in ns])
    lo, hi = stats.ic_bootstrap_pente(bruit, 500, 7)
    assert lo <= k <= hi and lo < hi, (lo, k, hi)
    assert stats.ic_bootstrap_pente(bruit, 500, 7) == (lo, hi)
    for args in (({12800: [1.0]}, 10, 1), (exact, 0, 1), ({12800: [1.0], 204800: []}, 10, 1)):
        try:
            stats.ic_bootstrap_pente(*args)
        except ValueError:
            continue
        raise AssertionError("ic_bootstrap_pente%r should have raised ValueError" % (args,))


if __name__ == "__main__":
    for t in (test_quartiles, test_mediane_par_nuage, test_rapports, test_pentes, test_erreurs, test_ic_bootstrap):
        t()
    print("OK: 6 tests")
