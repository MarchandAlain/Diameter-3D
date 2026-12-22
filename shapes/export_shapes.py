"""
export_shapes.py - draws synthetic clouds with shapes.py and writes them as .pts files.

Stand-alone replacement of the export-only mode of the former measurement driver
(maxdist_pipeline.py, Export_seul = True): same seeding, same call to shapes.create_set,
hence the same coordinates, bit for bit, for the same parameters.

    python export_shapes.py SHAPE N [options]

Examples (the clouds of the paper):
    # 16 solid cubes of 12,800 points, seeds 1 to 16
    python export_shapes.py square 12800 --repeat 16 --pattern "pts/f12800/vol/{shape}_{N}_s{rep}.pts"
    # 8 triangle prisms of 204,800 points, height = circumscribed diameter of the base
    python export_shapes.py triangle 204800 --repeat 8 --z-height circ \
        --pattern "pts/f204800/prisme/{shape}_{N}_s{rep}.pts"
    # 16 bishops of 12,800 points (the bishop clouds were drawn with axis (0, 0, 1))
    python export_shapes.py fou 12800 --repeat 16 --width 0 --axis 0 0 1 \
        --pattern "pts/fou/{shape}_{N}_s{rep}_mel.pts"

Reproducing a published cloud: take every parameter from the header of the cloud
(Shape, N, rep, graine, Width, Radius, Z_height, Elongation, Elong_axis). The elongation axis
matters even for Elongation = 1: shapes.create_set always applies the elongation, which may
change the last bits of the coordinates.

Seeds: the cloud number rep (0 .. repeat-1) uses seed seeds[rep] (default rep + 1), set by
np.random.seed before drawing, as in the measurement driver.
Existing files are never overwritten (write_points_pts). Python 3.8.
"""
import argparse
import sys
from datetime import datetime
from typing import List, Optional, Sequence, Union

import numpy as np

from shapes import (RADIUS_SHAPES, WIDTH_SHAPES, Z_CIRC, Point, create_set, fichier,
                    write_points_pts)

DEFAULT_AXIS = (1.0, 3.0, 7.0)   # theoretical invariant (reproducibility): default axis of the
                                 # former driver; changing it changes the last bits of the clouds
PATTERN_FIELDS = "shape w r e N rep graine"


def number_text(x: Optional[float]) -> str:
    """
    Parameters:
        x   number or None
    Returns:
        '%g' text of x, "" if None (as Rep.w_txt / Rep.r_txt of the former driver)
    No side effects.
    """
    return "" if x is None else f"{x:g}"


def parse_z_height(text: Optional[str]) -> Optional[Union[float, str]]:
    """
    Parameters:
        text    command line value: None, 'none', 'circ' or a number
    Returns:
        None, Z_CIRC or the number
    Raises ValueError on any other text. No side effects.
    """
    if text is None or text.lower() == "none":
        return None
    if text == Z_CIRC:
        return Z_CIRC
    try:
        return float(text)
    except ValueError as e:
        raise ValueError(f"--z-height must be a number, 'none' or '{Z_CIRC}', got {text!r}") from e


def output_path(pattern: str, shape: str, width: Optional[float], radius: Optional[float],
                elongation: float, size: int, rep: int, seed: int) -> str:
    """
    Parameters:
        pattern     file name with fields {shape} {w} {r} {e} {N} {rep} {graine}
        shape, width, radius, elongation, size, rep, seed   the cloud
    Returns:
        the file name
    Raises ValueError on an unknown field. No side effects.
    """
    try:
        return pattern.format(shape=shape, w=number_text(width), r=number_text(radius),
                              e=f"{elongation:g}", N=size, rep=rep, graine=seed)
    except (KeyError, IndexError) as e:
        raise ValueError(f"--pattern {pattern!r}: unknown field {e} "
                         f"(available: {PATTERN_FIELDS})") from e


def header_lines(shape: str, size: int, rep: int, seed: int, width: Optional[float],
                 radius: Optional[float], z_height: Optional[Union[float, str]],
                 elongation: float, axis: Sequence[float]) -> List[str]:
    """
    Header of an exported cloud; the key lines keep the format of the former driver
    (read by analysis/inventaire.py).
    Parameters:
        shape, size, rep, seed, width, radius, z_height, elongation, axis   the cloud
    Returns:
        comment lines without '#'
    Side effect: reads the clock.
    """
    return [
        f"export_shapes.py - export of {datetime.now():%Y-%m-%d %H:%M:%S}",
        f"Shape = {shape}   Dimension = 3   N = {size}   rep = {rep}   graine = {seed}",
        f"Width = {number_text(width) or '-'}   Radius = {number_text(radius) or '-'}   Z_height = {z_height}",
        f"Elongation = {elongation:g}   Elong_axis = {tuple(axis)}",
    ]


def draw(shape: str, size: int, seed: int, width: Optional[float], radius: Optional[float],
         z_height: Optional[Union[float, str]], elongation: float,
         axis: Sequence[float]) -> List[Point]:
    """
    Draws one cloud.
    Parameters:
        shape, size, seed, width, radius, z_height, elongation, axis   as create_set
    Returns:
        the cloud
    Raises ValueError (create_set) on bad parameters.
    Side effects: np.random.seed(seed), consumes np.random.
    """
    np.random.seed(seed)
    return create_set(shape, size, width=width, radius=radius, z_height=z_height,
                      elongation=elongation, elong_axis=tuple(axis))


def export(shape: str, size: int, seeds: Sequence[int], width: Optional[float],
           radius: Optional[float], z_height: Optional[Union[float, str]], elongation: float,
           axis: Sequence[float], pattern: str) -> int:
    """
    Draws and writes one cloud per seed (rep = 0 .. len(seeds) - 1).
    Parameters:
        shape, size, width, radius, z_height, elongation, axis   as create_set
        seeds       one seed per cloud
        pattern     output file name pattern
    Returns:
        the number of files written
    Raises ValueError on bad parameters, FileExistsError if a file exists.
    Side effects: np.random, directories and files, one line per file on stdout.
    """
    for rep, seed in enumerate(seeds):
        path = output_path(pattern, shape, width, radius, elongation, size, rep, seed)
        points = draw(shape, size, seed, width, radius, z_height, elongation, axis)
        write_points_pts(path, points, header_lines(shape, size, rep, seed, width, radius,
                                                    z_height, elongation, axis))
        print(f"{path} : {len(points)} points, seed {seed}")
    return len(seeds)


def main() -> int:
    """
    Parameters: none (command line, see the module docstring).
    Returns: 0 on success, 1 on error (message on stderr), 2 on a usage error (argparse).
    Side effects: those of export.
    """
    ap = argparse.ArgumentParser(description="draw clouds with shapes.py and write .pts files")
    ap.add_argument("shape", help="shape name of shapes.py (e.g. square, cone_creux, fou)")
    ap.add_argument("n", type=int, help="points per cloud")
    ap.add_argument("--repeat", type=int, default=1, help="number of clouds (default 1)")
    ap.add_argument("--seeds", type=int, nargs="+",
                    help="one seed per cloud (default: 1 .. repeat)")
    ap.add_argument("--width", type=float, help="W of the shapes that take one (e.g. 0)")
    ap.add_argument("--radius", type=float, help="radius (cap half-angle in degrees for the caps)")
    ap.add_argument("--z-height", help="prism height: a number, 'circ' or 'none' (default)")
    ap.add_argument("--elongation", type=float, default=1.0, help="factor along --axis (default 1)")
    ap.add_argument("--axis", type=float, nargs=3, default=list(DEFAULT_AXIS),
                    help="elongation axis (default 1 3 7, as the clouds of the paper)")
    ap.add_argument("--pattern", default="{shape}_{N}_s{rep}.pts",
                    help="output file name, fields {" + "} {".join(PATTERN_FIELDS.split()) + "}")
    args = ap.parse_args()
    try:
        if args.shape == fichier:
            raise ValueError("'fichier' reads a file: nothing to draw")
        if args.repeat < 1:
            raise ValueError(f"--repeat must be >= 1, got {args.repeat}")
        seeds = args.seeds if args.seeds is not None else list(range(1, args.repeat + 1))
        if len(seeds) != args.repeat:
            raise ValueError(f"{len(seeds)} seeds given for --repeat {args.repeat}")
        width = args.width if args.shape in WIDTH_SHAPES else None
        radius = args.radius if args.shape in RADIUS_SHAPES else None
        for name, given, used in (("--width", args.width, width), ("--radius", args.radius, radius)):
            if given is not None and used is None:
                raise ValueError(f"{name} does not apply to shape {args.shape!r}")
        export(args.shape, args.n, seeds, width, radius, parse_z_height(args.z_height),
               args.elongation, args.axis, args.pattern)
    except (ValueError, OSError) as e:
        print(f"export_shapes: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
