"""
etire_x.py - stretched copies of a .pts file: x multiplied by (1 + d), y and z unchanged.

Usage:  python3 etire_x.py <source.pts> <output pattern with {d}> <d1> [<d2> ...]
Example: python3 etire_x.py pts/nuit/sphere_51200_s0.pts pts/nuit/sphere_x{d}_51200_s0.pts 0 1e-06 0.001
Each d is written in the file name as given on the command line. d = 0 gives a copy with the
coordinates rewritten in the same format (x * 1.0 = x exactly).
Header lines ('#' comments and the 'n dim' line) are kept; coordinates written with %.17g.
Side effects: reads the source, writes one file per d, prints one line per file.
"""
import sys
from typing import List, Tuple


def split_pts(lines: List[str]) -> Tuple[List[str], List[str]]:
    """
    Parameters:
        lines   lines of a .pts file (M&B format: '#' comments, 'n dim', then n points)
    Returns:
        (header lines up to and including 'n dim', point lines)
    Raises ValueError if the 'n dim' line is missing, the dimension is not 3 or the point
    count differs from n.
    No side effects.
    """
    for i, line in enumerate(lines):
        if line.strip() and not line.lstrip().startswith('#'):
            fields = line.split()
            n, dim = int(fields[0]), int(fields[1])
            if dim != 3:
                raise ValueError(f"dimension {dim}, 3 expected")
            points = [l for l in lines[i + 1:] if l.strip()]
            if len(points) != n:
                raise ValueError(f"{n} points announced, {len(points)} found")
            return lines[:i + 1], points
    raise ValueError("no 'n dim' line")


def stretch(points: List[str], d: float) -> List[str]:
    """
    Parameters:
        points  point lines 'x y z'
        d       relative stretch of x
    Returns:
        lines 'x(1+d) y z', each coordinate as %.17g
    Raises ValueError on a line that does not hold 3 numbers.
    No side effects.
    """
    factor = 1.0 + d
    out = []
    for line in points:
        c = [float(v) for v in line.split()]
        if len(c) != 3:
            raise ValueError(f"line with {len(c)} values: {line!r}")
        out.append('%.17g %.17g %.17g' % (c[0] * factor, c[1], c[2]))
    return out


def main() -> None:
    """
    Parameters: command line (see module docstring).
    Returns: nothing; exit code 1 on a usage error.
    Side effects: files, stdout.
    """
    if len(sys.argv) < 4 or "{d}" not in sys.argv[2]:
        print(__doc__)
        sys.exit(1)
    source, pattern, d_texts = sys.argv[1], sys.argv[2], sys.argv[3:]
    with open(source, encoding='latin-1') as f:
        header, points = split_pts(f.read().splitlines())
    for d_text in d_texts:
        d = float(d_text)
        if d < 0.0:
            raise ValueError(f"d must be >= 0, got {d_text}")
        out = pattern.format(d=d_text)
        with open(out, 'w', encoding='latin-1', newline='\n') as f:
            f.write("\n".join(header + stretch(points, d)) + "\n")
        print(f"{out} : {len(points)} points, x * (1 + {d_text})")


if __name__ == "__main__":
    main()
