"""
tourne_pts.py - rotated copies of a cloud (19/11/2026), to test the dependence of a method on the axes
(peled: axis-aligned boxes).

    python tourne_pts.py nuage_s<i>_mel.pts [other_mel.pts ...] [--rotations rz45 rx45 rdiag rand]

For each input <stem>_mel.pts (file order kept), writes <stem>_mel-r<name>.pts for each rotation:
    rz45    45 deg about z (witness: a surface of revolution about z is statistically unchanged)
    rx45    45 deg about x (axis z tilted by 45 deg)
    rdiag   z axis sent to (1, 1, 1) / sqrt 3 (diagonal of the cube), about the axis z x (1, 1, 1)
    rand    rotation uniform on SO(3), seed = cloud number <i> read in the name (_s<i>_)
The rotation is about the origin; the matrix is written in the header (%.17g).
The rotated doubles differ from the input by rounding: the squared diameter changes by a few ulp,
so a rotated copy is compared with the methods run on the same copy only.
Checks: R orthogonal with det +1; norms of the points kept; squared diameter by brute force kept
(N <= CONTROLE_MAX only); the written file reads back bit for bit. Existing files are never
overwritten (write_points_pts).
"""
import argparse
import math
import re
import sys
from typing import Callable, Dict, List, Tuple

import numpy as np

from shapes import Point, read_points_pts, write_points_pts

SUFFIXE = "_mel.pts"
ROTATIONS = ("rz45", "rx45", "rdiag", "rand")
CONTROLE_MAX = 20000       # empirical, tunable: brute force diameter check up to this size (~1 s at 12 800)
BLOC = 2048                # empirical, tunable: rows per block of the brute force (memory BLOC x N doubles)
TOL_R = 1e-14              # empirical, tunable: |R^T R - I| and |det R - 1| (exact R: ~1e-16)
TOL_NORME = 1e-13          # empirical, tunable: relative change of |p| (rounding: a few ulp)
TOL_DIAM = 1e-12           # empirical, tunable: relative change of the squared diameter


def lire(path: str) -> Tuple[List[str], List[Point]]:
    """
    Reads the comment lines and the points of a .pts file (as ordonne_pts.lire).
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


def _rodrigues(axe: np.ndarray, angle: float) -> np.ndarray:
    """
    Rotation matrix of 'angle' radians about 'axe'.
    Parameters:
        axe     3 components, non-zero (normalized here)
        angle   radians
    Returns:
        3 x 3 array
    Raises ValueError if axe is zero. No side effects.
    """
    n = float(np.linalg.norm(axe))
    if n == 0:
        raise ValueError("_rodrigues: zero axis")
    k = axe / n
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + math.sin(angle) * K + (1.0 - math.cos(angle)) * (K @ K)


def _rand_so3(graine: int) -> np.ndarray:
    """
    Rotation uniform on SO(3) (Haar): QR of a Gaussian 3 x 3 matrix, columns signed by diag(R),
    then one column flipped if det < 0.
    Parameters:
        graine  seed of np.random.default_rng (independent of the global state)
    Returns:
        3 x 3 array
    No side effects (local generator).
    """
    rng = np.random.default_rng(graine)
    q, r = np.linalg.qr(rng.normal(0.0, 1.0, (3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def matrice(nom: str, graine: int) -> np.ndarray:
    """
    Parameters:
        nom     one of ROTATIONS
        graine  seed for 'rand' (ignored otherwise)
    Returns:
        3 x 3 rotation matrix
    Raises ValueError on an unknown name. No side effects.
    """
    d = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    fabriques = {
        "rz45": lambda: _rodrigues(np.array([0.0, 0.0, 1.0]), math.pi / 4),
        "rx45": lambda: _rodrigues(np.array([1.0, 0.0, 0.0]), math.pi / 4),
        # theoretical invariant: R e_z = d, angle (e_z, d) = acos(1 / sqrt 3), axis e_z x d
        "rdiag": lambda: _rodrigues(np.cross([0.0, 0.0, 1.0], d), math.acos(1.0 / math.sqrt(3.0))),
        "rand": lambda: _rand_so3(graine),
    }  # type: Dict[str, Callable[[], np.ndarray]]
    if nom not in fabriques:
        raise ValueError(f"unknown rotation {nom!r} (expected {', '.join(ROTATIONS)})")
    return fabriques[nom]()


def verifie_matrice(R: np.ndarray, nom: str) -> None:
    """
    Parameters:
        R       3 x 3 matrix
        nom     rotation name (message)
    Returns: nothing; raises ValueError unless R is orthogonal with det +1 (within TOL_R).
    No side effects.
    """
    e = float(np.max(np.abs(R.T @ R - np.eye(3))))
    dt = float(np.linalg.det(R))
    if e > TOL_R or abs(dt - 1.0) > TOL_R:
        raise ValueError(f"rotation {nom}: not a rotation (|R^T R - I| = {e:.3g}, det = {dt!r})")


def diam2_force_brute(q: np.ndarray) -> float:
    """
    Squared diameter by brute force, by blocks of BLOC rows.
    Parameters:
        q   n x 3 array, n >= 1
    Returns:
        max over pairs of |p_i - p_j|^2
    No side effects.
    """
    best = 0.0
    for i in range(0, q.shape[0], BLOC):
        b = q[i:i + BLOC]
        d2 = np.sum(b * b, axis=1)[:, None] + np.sum(q * q, axis=1)[None, :] - 2.0 * (b @ q.T)
        best = max(best, float(d2.max()))
    return best


def graine_du_nom(path: str) -> int:
    """
    Parameters:
        path    file name containing _s<i>_ (cloud number)
    Returns:
        i
    Raises ValueError if the name holds no _s<i>_. No side effects.
    """
    m = re.search(r"_s(\d+)_", path)
    if m is None:
        raise ValueError(f"{path}: no cloud number _s<i>_ in the name (seed of 'rand')")
    return int(m.group(1))


def traiter(path: str, rotations: List[str]) -> None:
    """
    Writes the rotated copies of one <stem>_mel.pts file and checks them.
    Parameters:
        path        input file, name ending with _mel.pts and containing _s<i>_
        rotations   names among ROTATIONS
    Returns: nothing.
    Raises ValueError on a bad name, a bad matrix or a failed check; FileExistsError if a copy exists.
    Side effects: reads path, creates one file per rotation, prints one line per copy.
    """
    if not path.endswith(SUFFIXE):
        raise ValueError(f"{path}: name must end with {SUFFIXE}")
    graine = graine_du_nom(path)
    header, points = lire(path)
    stem = path[:-len(SUFFIXE)]
    q = np.array(points, dtype=float)
    n = q.shape[0]
    norme = np.linalg.norm(q, axis=1)
    d2 = diam2_force_brute(q) if n <= CONTROLE_MAX else None
    for nom in rotations:
        R = matrice(nom, graine)
        verifie_matrice(R, nom)
        qr = q @ R.T
        norme_r = np.linalg.norm(qr, axis=1)
        ecart_n = float(np.max(np.abs(norme_r - norme) / np.maximum(norme, 1e-300)))
        if ecart_n > TOL_NORME:
            raise ValueError(f"{nom}: norms not kept (relative change {ecart_n:.3g})")
        msg_d = "diameter not checked (N > CONTROLE_MAX)"
        if d2 is not None:
            d2r = diam2_force_brute(qr)
            ecart_d = abs(d2r - d2) / d2
            if ecart_d > TOL_DIAM:
                raise ValueError(f"{nom}: squared diameter changed ({d2!r} -> {d2r!r}, relative {ecart_d:.3g})")
            msg_d = f"diameter {math.sqrt(d2r):.6f} (relative change of the square {ecart_d:.2g})"
        copie = [tuple(row) for row in qr]
        mat = "[" + "; ".join(" ".join(f"{c:.17g}" for c in row) for row in R) + "]"
        detail = f", graine {graine}" if nom == "rand" else ""
        axe = "(" + ", ".join(f"{c:.3f}" for c in R[:, 2]) + ")"   # image of the z axis (axis of the bishop)
        out = f"{stem}_mel-{nom}.pts"
        # header line kept as is ("tourne_pts.py : rotation <name>... depuis <source>"): read by
        # analysis/inventaire.py
        write_points_pts(out, copie, header + [f"tourne_pts.py : rotation {nom}{detail}, R = {mat}, "
                                               f"p' = R p, axe z -> {axe}, depuis {path}"])
        relu = read_points_pts(out, n)
        if relu != copie:
            raise ValueError(f"{out}: the copy does not read back bit for bit")
        print(f"{out}: {n} points, z axis -> {axe}, {msg_d}")


def main() -> int:
    """
    Parameters: none (command line).
    Returns: 0 if every file was processed, 1 otherwise (errors printed on stderr).
    Side effects: files, console.
    """
    ap = argparse.ArgumentParser(description="rotated copies (rz45, rx45, rdiag, rand) of *_mel.pts clouds")
    ap.add_argument("fichiers", nargs="+")
    ap.add_argument("--rotations", nargs="+", choices=ROTATIONS, default=list(ROTATIONS))
    args = ap.parse_args()
    erreurs = 0
    for path in args.fichiers:
        try:
            traiter(path, args.rotations)
        except (ValueError, OSError) as e:
            print(f"ERROR {path}: {e}", file=sys.stderr)
            erreurs += 1
    return 1 if erreurs else 0


if __name__ == "__main__":
    sys.exit(main())
