"""
ply2pts.py - converts the vertices of a PLY model (ascii, binary_little_endian or
binary_big_endian) into a .pts cloud readable by M&B (_ReadPTSModel, read.c) and by
shapes.read_points_pts: '# ...' comment lines, "n 3", then one "x y z" line per vertex,
in file order, written with %.17g (exact value of the stored coordinates).

Usage: python3 ply2pts.py model.ply out.pts

Only the vertex element is read: it must be the first element of the file. Faces and other
elements after it are ignored. Python 3.8.
"""
import os
import sys
from typing import List, Tuple

import numpy as np

# PLY scalar types -> numpy type codes (without byte order)
PLY_TYPES = {
    "char": "i1", "int8": "i1", "uchar": "u1", "uint8": "u1",
    "short": "i2", "int16": "i2", "ushort": "u2", "uint16": "u2",
    "int": "i4", "int32": "i4", "uint": "u4", "uint32": "u4",
    "float": "f4", "float32": "f4", "double": "f8", "float64": "f8",
}
FORMATS = {"ascii": None, "binary_little_endian": "<", "binary_big_endian": ">"}
# empirical, tunable: rows formatted per write, bounds the memory of the text buffer
CHUNK_ROWS = 500000


class PlyHeader:
    """Header data needed to read the vertices."""
    def __init__(self, fmt: str, count: int, props: List[Tuple[str, str]], data_offset: int):
        self.fmt = fmt                  # key of FORMATS
        self.count = count              # number of vertices
        self.props = props              # (name, numpy type code) of each vertex property, in order
        self.data_offset = data_offset  # byte position of the first data byte


def read_header(path: str) -> PlyHeader:
    """
    Parses the PLY header.
    Raises ValueError (with the file and the reason) on: missing 'ply' magic, unknown format,
    vertex element absent or not first, list property in the vertex element, unknown type,
    missing x, y or z, missing end_header.
    Parameters:
        path    PLY file
    Returns:
        the PlyHeader
    Side effect: reads the file.
    """
    fmt = None
    elements = []          # (name, count, props) in file order
    with open(path, "rb") as f:
        if f.readline().strip() != b"ply":
            raise ValueError(f"{path}: not a PLY file (first line is not 'ply')")
        while True:
            raw = f.readline()
            if not raw:
                raise ValueError(f"{path}: 'end_header' not found")
            words = raw.decode("ascii", errors="replace").split()
            if not words or words[0] in ("comment", "obj_info"):
                continue
            if words[0] == "end_header":
                offset = f.tell()
                break
            if words[0] == "format":
                if len(words) < 2 or words[1] not in FORMATS:
                    raise ValueError(f"{path}: unsupported format line {raw!r}")
                fmt = words[1]
            elif words[0] == "element":
                if len(words) != 3:
                    raise ValueError(f"{path}: bad element line {raw!r}")
                elements.append((words[1], int(words[2]), []))
            elif words[0] == "property":
                if not elements:
                    raise ValueError(f"{path}: property before any element: {raw!r}")
                elements[-1][2].append(words[1:])
            else:
                raise ValueError(f"{path}: unknown header line {raw!r}")
    if fmt is None:
        raise ValueError(f"{path}: no 'format' line")
    if not elements or elements[0][0] != "vertex":
        raise ValueError(f"{path}: 'vertex' must be the first element "
                         f"(found {[e[0] for e in elements]})")
    _, count, raw_props = elements[0]
    props = []
    for p in raw_props:
        if p[0] == "list":
            raise ValueError(f"{path}: list property in the vertex element ({' '.join(p)}): not supported")
        if len(p) != 2 or p[0] not in PLY_TYPES:
            raise ValueError(f"{path}: unsupported vertex property {' '.join(p)!r}")
        props.append((p[1], PLY_TYPES[p[0]]))
    names = [n for n, _ in props]
    for c in ("x", "y", "z"):
        if c not in names:
            raise ValueError(f"{path}: vertex property '{c}' missing (properties: {names})")
    if count <= 0:
        raise ValueError(f"{path}: {count} vertices")
    return PlyHeader(fmt, count, props, offset)


def read_vertices(path: str, h: PlyHeader) -> np.ndarray:
    """
    Reads the h.count vertices and keeps x, y, z, converted exactly to float64.
    Raises ValueError if fewer vertices than announced are read (truncated file), on a
    malformed ascii line, or on a non-finite coordinate (vertex number given).
    Parameters:
        path    PLY file
        h       its header
    Returns:
        array (count, 3) of float64
    Side effect: reads the file.
    """
    names = [n for n, _ in h.props]
    cols = [names.index(c) for c in ("x", "y", "z")]
    if h.fmt == "ascii":
        with open(path, "rb") as f:
            f.seek(h.data_offset)
            try:
                xyz = np.loadtxt(f, dtype=np.float64, usecols=cols, max_rows=h.count, ndmin=2)
            except ValueError as e:
                raise ValueError(f"{path}: malformed vertex line ({e})") from e
    else:
        order = FORMATS[h.fmt]
        dtype = np.dtype([(n, order + t) for n, t in h.props])
        with open(path, "rb") as f:
            f.seek(h.data_offset)
            rec = np.fromfile(f, dtype=dtype, count=h.count)
        xyz = np.empty((len(rec), 3), dtype=np.float64)
        for j, c in enumerate(("x", "y", "z")):
            xyz[:, j] = rec[c].astype(np.float64)     # float32 -> float64 is exact
    if xyz.shape[0] != h.count:
        raise ValueError(f"{path}: {xyz.shape[0]} vertices read instead of {h.count} (truncated file?)")
    bad = ~np.isfinite(xyz).all(axis=1)
    if bad.any():
        k = int(np.argmax(bad))
        raise ValueError(f"{path}: non-finite coordinate at vertex {k}: {xyz[k].tolist()}")
    return xyz


def write_pts(out: str, xyz: np.ndarray, header: List[str]) -> None:
    """
    Writes the cloud in .pts format, %.17g. Never overwrites: the data go to 'out.part',
    renamed to 'out' only once complete, so no partial .pts can be mistaken for a full one.
    Raises FileExistsError if out or out.part exists, ValueError on a header line that
    M&B could not skip (>= 1024 characters, or multiline).
    Parameters:
        out     file to create
        xyz     array (n, 3) of float64
        header  comment lines (without '#')
    Returns: nothing.
    Side effects: creates the directory of out if needed, creates out (via out.part).
    """
    for line in header:
        # empirical, tunable: _ReadPTSModel reads lines with fgets(1024)
        if len(line) + 3 >= 1024 or "\n" in line:
            raise ValueError(f"header line too long or multiline: {line[:60]!r}")
    if os.path.exists(out):
        raise FileExistsError(f"{out} already exists (no overwrite)")
    part = out + ".part"
    folder = os.path.dirname(out)
    if folder:
        os.makedirs(folder, exist_ok=True)
    with open(part, "x", encoding="ascii", newline="\n") as f:
        for line in header:
            f.write(f"# {line}\n")
        f.write(f"{xyz.shape[0]} 3\n")
        for start in range(0, xyz.shape[0], CHUNK_ROWS):
            np.savetxt(f, xyz[start:start + CHUNK_ROWS], fmt="%.17g", delimiter=" ")
    if os.path.exists(out):
        raise FileExistsError(f"{out} created meanwhile; data left in {part}")
    os.rename(part, out)


def main(argv: List[str]) -> int:
    """
    Parameters:
        argv    [ply_path, pts_path]
    Returns:
        exit code (0 ok, 1 error, 2 usage)
    Side effects: reads the PLY, writes the .pts, prints a summary on stdout, errors on stderr.
    """
    if len(argv) != 2:
        print("usage: python3 ply2pts.py model.ply out.pts", file=sys.stderr)
        return 2
    src, out = argv
    try:
        h = read_header(src)
        xyz = read_vertices(src, h)
        header = [f"ply2pts.py - vertices of {os.path.basename(src)} ({h.fmt}, "
                  f"{h.count} vertices, x y z as {dict(h.props)['x']})",
                  "order of the PLY file, coordinates written with %.17g"]
        write_pts(out, xyz, header)
    except (OSError, ValueError) as e:
        print(f"ply2pts: {e}", file=sys.stderr)
        return 1
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    print(f"{src}: {h.count} vertices ({h.fmt}) -> {out}")
    print(f"bounding box: min {lo.tolist()}  max {hi.tolist()}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
