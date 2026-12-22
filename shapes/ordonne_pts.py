"""
ordonne_pts.py - reordered copies of a cloud (17/11/2026), to test the effect of the file order.

    python ordonne_pts.py nuage_mel.pts [autre_mel.pts ...] [--tranches 720]

For each input <stem>_mel.pts (cloud in random order, as drawn by shapes.py), writes:
    <stem>_bh.pts     sorted by z increasing (bottom -> top), ties kept in input order
    <stem>_hb.pts     sorted by z decreasing (top -> bottom), ties kept in input order
    <stem>_tour.pts   turntable order: slices of azimuth about the z axis, then z increasing
The copies hold exactly the same doubles (written with %.17g, read back bit for bit): same
diameter, same squared. Existing files are never overwritten (write_points_pts).
"""
import argparse
import math
import sys
from typing import List, Tuple

import numpy as np

from shapes import Point, read_points_pts, write_points_pts

N_TRANCHES = 720           # empirical, tunable: turntable slices (0.5 deg each)
SUFFIXE = "_mel.pts"


def lire(path: str) -> Tuple[List[str], List[Point]]:
    """
    Reads the comment lines and the points of a .pts file.
    Parameters:
        path    file to read
    Returns:
        (header lines without '# ', points)
    Raises ValueError on a bad file (read_points_pts).
    Side effect: reads the file (twice).
    """
    header = []
    n = None
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            s = line.strip()
            if s.startswith("#"):
                header.append(s[1:].strip())
            elif s:
                n = int(s.split()[0])
                break
    if n is None:
        raise ValueError(f"{path}: header 'n dim' not found")
    return header, read_points_pts(path, n)


def ordres(points: List[Point], n_tranches: int) -> List[Tuple[str, np.ndarray]]:
    """
    Permutations of the three orders.
    theoretical invariant: each is a permutation of range(n) (stable sorts on keys).
    Parameters:
        points      the cloud
        n_tranches  number of azimuth slices for the turntable order (>= 1)
    Returns:
        [(suffix, permutation), ...] for 'bh', 'hb', 'tour'
    Raises ValueError if n_tranches < 1. No side effects.
    """
    if n_tranches < 1:
        raise ValueError(f"n_tranches must be >= 1, got {n_tranches}")
    q = np.array(points, dtype=float)
    z = q[:, 2]
    bh = np.argsort(z, kind="stable")
    hb = np.argsort(-z, kind="stable")
    az = np.arctan2(q[:, 1], q[:, 0])                         # in [-pi, pi]
    tranche = np.minimum((((az + math.pi) / (2 * math.pi)) * n_tranches).astype(int), n_tranches - 1)
    tour = np.lexsort((z, tranche))                           # slice first, then z (stable)
    return [("bh", bh), ("hb", hb), ("tour", tour)]


def traiter(path: str, n_tranches: int) -> None:
    """
    Writes the three reordered copies of one <stem>_mel.pts file and checks them.
    Parameters:
        path        input file, name ending with _mel.pts
        n_tranches  azimuth slices of the turntable order
    Returns: nothing.
    Raises ValueError on a bad name or if a copy does not read back as a permutation of
    the input; FileExistsError if a copy exists.
    Side effects: reads path, creates three files, prints one line per copy.
    """
    if not path.endswith(SUFFIXE):
        raise ValueError(f"{path}: name must end with {SUFFIXE}")
    header, points = lire(path)
    stem = path[:-len(SUFFIXE)]
    ref = sorted(points)
    for suffixe, perm in ordres(points, n_tranches):
        out = f"{stem}_{suffixe}.pts"
        copie = [points[i] for i in perm]
        detail = f" ({n_tranches} azimuth slices, then z increasing)" if suffixe == "tour" else ""
        # header line kept as is ("ordonne_pts.py : ordre <o>... depuis <source>"): read by analysis/inventaire.py
        write_points_pts(out, copie, header + [f"ordonne_pts.py : ordre {suffixe}{detail}, depuis {path}"])
        relu = read_points_pts(out, len(points))
        if sorted(relu) != ref:
            raise ValueError(f"{out}: the copy is not a permutation of {path}")
        print(f"{out} : {len(relu)} points")


def main() -> int:
    """
    Parameters: none (command line).
    Returns: 0 if every file was processed, 1 otherwise (errors printed on stderr).
    Side effects: files, console.
    """
    ap = argparse.ArgumentParser(description="reordered copies (bh, hb, tour) of *_mel.pts clouds")
    ap.add_argument("fichiers", nargs="+")
    ap.add_argument("--tranches", type=int, default=N_TRANCHES)
    args = ap.parse_args()
    erreurs = 0
    for path in args.fichiers:
        try:
            traiter(path, args.tranches)
        except (ValueError, OSError) as e:
            print(f"ERROR {path}: {e}", file=sys.stderr)
            erreurs += 1
    return 1 if erreurs else 0


if __name__ == "__main__":
    sys.exit(main())
