# etire_spheres.py
# Stretches (d > 0) or flattens (d < 0) the spheres of M&B (gener-points -dist s) along x:
# "nearly perfect sphere" series of the paper.
#
# Input   : <PTS_DIR>/sphere_<N>_s<rep>.pts            (rep = 0 .. REPEAT-1)
# Output  : <PTS_DIR>/sphere_x<d>_<N>_s<rep>.pts       (x multiplied by e = 1 + d, y and z unchanged)
#           d written with '%g' (e.g. 1e-05, 0.0003, -0.001)
# An output file that already exists is never replaced: it is reported and skipped.
#
# Usage   : python etire_spheres.py <PTS_DIR> <N> <REPEAT> [d ...]
#           (default d: DELTAS below, the flattened spheres of the paper; the stretched spheres of the
#            paper were made by etire_x.py, same arithmetic x * (1 + d))
#           or call etire(pts_dir, n, repeat, deltas) from another script

import os
import sys
from datetime import datetime
from typing import List

from shapes import read_points_pts, write_points_pts

DELTAS = [-1e-8, -1e-7, -1e-6, -1e-5, -1e-4, -1e-3, -1e-2, -0.1, -0.2, -0.3, -0.4, -0.5]   # e - 1: flattened spheres


def tag(d: float) -> str:
    """
    Parameters:
        d   e - 1
    Returns:
        text of d in the file names ('%g': 1e-05, 0.0003, ...)
    No side effects.
    """
    return f"{d:g}"


def stretch_x(points: List[tuple], e: float) -> List[tuple]:
    """
    Parameters:
        points  3D cloud
        e       factor applied to the x coordinate
    Returns:
        new list (x * e, y, z)
    No side effects.
    """
    return [(p[0] * e, p[1], p[2]) for p in points]


def etire(pts_dir: str, n: int, repeat: int, deltas: List[float]) -> None:
    """
    Reads the repeat spheres sphere_<n>_s<rep>.pts of pts_dir and writes the len(deltas) * repeat
    stretched clouds.
    Parameters:
        pts_dir     folder of the .pts files
        n           size of the clouds
        repeat      number of spheres (s0 .. s<repeat-1>)
        deltas      values of e - 1
    Returns: nothing.
    Side effects: reads and creates .pts files; console.
    Raises FileNotFoundError / ValueError if a source sphere is missing or malformed.
    """
    written, skipped = 0, 0
    for rep in range(repeat):
        src = os.path.join(pts_dir, f"sphere_{n}_s{rep}.pts")
        points = read_points_pts(src, n)
        for d in deltas:
            e = 1.0 + d
            dst = os.path.join(pts_dir, f"sphere_x{tag(d)}_{n}_s{rep}.pts")
            if os.path.exists(dst):
                print(f"  already exists, skipped: {dst}")
                skipped += 1
                continue
            # header line kept as is ("source = ...   x multiplie par e = ..."): read by analysis/inventaire.py
            header = [f"etire_spheres.py - {datetime.now():%Y-%m-%d %H:%M:%S}",
                      f"source = {os.path.basename(src)}   x multiplie par e = {e!r}   (e - 1 = {tag(d)})"]
            write_points_pts(dst, stretch_x(points, e), header)
            written += 1
        print(f"s{rep}: done")
    print(f"\nFinished: {written} files written, {skipped} skipped (expected: {len(deltas) * repeat} written).")


def main() -> int:
    """
    Parameters: none (sys.argv: <PTS_DIR> <N> <REPEAT> [d ...]).
    Returns: 0 on success, 1 on error (message on stderr), 2 on a usage error.
    Side effects: those of etire.
    """
    if len(sys.argv) < 4:
        print("usage: python etire_spheres.py <PTS_DIR> <N> <REPEAT> [d ...]", file=sys.stderr)
        return 2
    try:
        deltas = [float(x) for x in sys.argv[4:]] or DELTAS
        etire(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), deltas)
    except (OSError, ValueError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
