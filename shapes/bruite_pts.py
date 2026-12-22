# bruite_pts.py (11/12/2026)
# Adds noise to the spheres of M&B (gener-points -dist s: centre 0, radius 0.5) along the normal, for the
# "noisy sphere" series; same convention as the noise of the bishop: absolute displacement N(0, W) along
# the outward normal, here the radius:  p <- p + W * g * p / |p|,  g ~ N(0, 1).
#
# Input   : <SRC_DIR>/sphere_<N>_s<rep>.pts          (rep = 0 .. REPEAT-1)
# Output  : <DST_DIR>/sphere_w<W>_<N>_s<rep>.pts     (W in NIVEAUX, written with '%g': 1e-08, 0.0001, 0.01)
# For a given cloud, the same draw g (seed GRAINE_BASE + rep) is used for every level: only the
# amplitude W changes, as for the bishop (paired comparison cloud by cloud).
# A source with a point farther than TOL_RAYON from radius RAYON is refused (the direction p / |p|
# would not be the normal; a cloud already noisy or stretched given by mistake is rejected).
# An output file that already exists is never replaced: it is reported and skipped.
#
# Usage   : python bruite_pts.py <SRC_DIR> <DST_DIR> <N> <REPEAT>
#           or call bruite(src_dir, dst_dir, n, repeat, niveaux) from another script

import os
import sys
from datetime import datetime
from typing import List

import numpy as np

from shapes import Point, read_points_pts, write_points_pts

NIVEAUX = [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2]   # W, absolute standard deviation of the normal shift
RAYON = 0.5            # theoretical invariant: radius of the gener-points spheres (-dist s)
TOL_RAYON = 1e-9       # empirical, tunable: tolerated distance of |p| to RAYON in the source
                       # (rounding ~1e-16; must stay below the smallest W to reject a noisy cloud)
GRAINE_BASE = 0        # practical, tunable: seed of cloud rep = GRAINE_BASE + rep


def tag(w: float) -> str:
    """
    Parameters:
        w   noise level
    Returns:
        text of w in the file names ('%g': 1e-08, 0.0001, ...)
    No side effects.
    """
    return f"{w:g}"


def controle_sphere(points: List[Point], src: str) -> np.ndarray:
    """
    Parameters:
        points  source cloud
        src     file name (messages)
    Returns:
        n x 3 array of the points
    Raises ValueError if a point is farther than TOL_RAYON from the sphere of radius RAYON centred at 0.
    No side effects.
    """
    q = np.array(points, dtype=float)
    ecart = np.abs(np.linalg.norm(q, axis=1) - RAYON)
    i = int(np.argmax(ecart))
    if ecart[i] > TOL_RAYON:
        raise ValueError(f"{src}: point {i} at {ecart[i]:.3g} from the sphere of radius {RAYON} "
                         f"(tolerance {TOL_RAYON:g}): not a gener-points sphere")
    return q


def bruite_normal(q: np.ndarray, g: np.ndarray, w: float) -> List[Point]:
    """
    Parameters:
        q   points (n x 3), on the sphere centred at 0
        g   N(0, 1) draws (n)
        w   absolute standard deviation of the normal shift
    Returns:
        new list p + w * g * p / |p|
    No side effects.
    """
    u = q / np.linalg.norm(q, axis=1, keepdims=True)
    return [tuple(p) for p in q + (w * g)[:, None] * u]


def bruite(src_dir: str, dst_dir: str, n: int, repeat: int, niveaux: List[float]) -> None:
    """
    Reads the repeat spheres sphere_<n>_s<rep>.pts of src_dir and writes len(niveaux) * repeat noisy
    clouds in dst_dir.
    Parameters:
        src_dir     folder of the source spheres
        dst_dir     output folder (created if needed)
        n           size of the clouds
        repeat      number of spheres (s0 .. s<repeat-1>)
        niveaux     values of W (> 0)
    Returns: nothing.
    Side effects: reads and creates .pts files; console.
    Raises FileNotFoundError / ValueError if a source is missing, malformed or not a sphere of radius
    RAYON; ValueError if a level is not > 0.
    """
    if not all(w > 0 for w in niveaux):
        raise ValueError(f"noise levels > 0 expected: {niveaux}")
    written, skipped = 0, 0
    for rep in range(repeat):
        src = os.path.join(src_dir, f"sphere_{n}_s{rep}.pts")
        q = controle_sphere(read_points_pts(src, n), src)
        g = np.random.default_rng(GRAINE_BASE + rep).standard_normal(n)
        for w in niveaux:
            dst = os.path.join(dst_dir, f"sphere_w{tag(w)}_{n}_s{rep}.pts")
            if os.path.exists(dst):
                print(f"  already exists, skipped: {dst}")
                skipped += 1
                continue
            # header line kept as is ("source = ...   bruit normal W = ..."): read by analysis/inventaire.py
            header = [f"bruite_pts.py - {datetime.now():%Y-%m-%d %H:%M:%S}",
                      f"source = {os.path.basename(src)}   bruit normal W = {w!r}   "
                      f"graine = {GRAINE_BASE + rep}   (numpy default_rng, standard_normal)"]
            write_points_pts(dst, bruite_normal(q, g, w), header)
            written += 1
        print(f"s{rep}: done")
    print(f"\nFinished: {written} files written, {skipped} skipped (expected: {len(niveaux) * repeat} written).")


def main() -> int:
    """
    Parameters: none (sys.argv: <SRC_DIR> <DST_DIR> <N> <REPEAT>).
    Returns: 0 if everything is done, 1 otherwise (message on stderr).
    Side effects: those of bruite.
    """
    if len(sys.argv) != 5:
        print("usage: python bruite_pts.py <SRC_DIR> <DST_DIR> <N> <REPEAT>", file=sys.stderr)
        return 1
    try:
        bruite(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), NIVEAUX)
    except (OSError, ValueError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
