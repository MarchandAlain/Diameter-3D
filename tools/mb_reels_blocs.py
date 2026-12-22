"""
mb_reels_blocs.py - block-permuted copies of the real models (08/11/2026).

For each model <name>_<N>_s0.pts (or lucy_s0.pts) of the folder, and each block size b and
seed s: the point lines are cut into blocks of b consecutive lines (last block shorter), the
order of the blocks is permuted (Fisher-Yates driven by splitmix64(s), the same code as the
-layout option of test-diameter.c), the order inside each block is kept. b = 1 is a full
shuffle: line i of the copy is line perm[i] of the file, as -layout permute -lseed s.
Lines are copied as they are (no number conversion: coordinates identical to the bit).
Output: <name>_blk<b>_<N>_s<s>.pts (lucy_blk<b>_s<s>.pts), header kept up to the "n dim" line.

Usage: python3 mb_reels_blocs.py [folder]      (default: the home folder)
Python 3.8, standard library only.
"""
import fcntl
import hashlib
import os
import re
import sys
from typing import List, Tuple

MODELS = ["bunny_35947_s0", "dragon_437645_s0", "buddha_543652_s0", "hand_327323_s0",
          "blade_882954_s0", "armadillo_172974_s0", "lucy_s0", "xyzrgb_dragon_3609600_s0",
          "xyzrgb_statuette_4999996_s0"]
# empirical, tunable: block sizes and seeds per size (several draws where dispersion is largest)
BLOCKS = [(1, [1, 2, 3]), (16, [1]), (256, [1, 2, 3]), (4096, [1]), (65536, [1])]
MASK = (1 << 64) - 1


class SplitMix64:
    """splitmix64, bit-identical to _splitmix64 in test-diameter.c."""
    def __init__(self, seed: int):
        self.state = seed & MASK

    def next(self) -> int:
        """
        Returns: the next 64-bit draw. Side effect: advances the state.
        """
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        return z ^ (z >> 31)


def permutation(n: int, seed: int) -> List[int]:
    """
    Fisher-Yates from the end, j = draw mod (i + 1), as _layout_permutation in test-diameter.c.
    Parameters:
        n       size
        seed    seed of splitmix64
    Returns:
        permutation of 0..n-1
    No side effects.
    """
    g = SplitMix64(seed)
    perm = list(range(n))
    for i in range(n - 1, 0, -1):
        j = g.next() % (i + 1)
        perm[i], perm[j] = perm[j], perm[i]
    return perm


def read_model(path: str) -> Tuple[List[str], List[str]]:
    """
    Parameters:
        path    .pts file
    Returns:
        (header lines up to and including "n dim", point lines), lines with their newline
    Raises ValueError if "n dim" is missing or the number of point lines differs from n.
    Side effect: reads the file.
    """
    with open(path, "r", encoding="ascii") as f:
        lines = f.readlines()
    k = next((i for i, l in enumerate(lines) if l.strip() and not l.startswith("#")), None)
    if k is None:
        raise ValueError(f"{path}: line 'n dim' not found")
    n = int(lines[k].split()[0])
    header, points = lines[:k + 1], lines[k + 1:]
    if len(points) != n:
        raise ValueError(f"{path}: {len(points)} point lines instead of {n}")
    return header, points


def digest(lines: List[str]) -> bytes:
    """
    Order-independent checksum of a list of lines (sum of the md5 of each line, mod 2^128).
    Parameters:
        lines   point lines
    Returns: 16 bytes. No side effects.
    """
    s = 0
    for l in lines:
        s = (s + int.from_bytes(hashlib.md5(l.encode("ascii")).digest(), "little")) & ((1 << 128) - 1)
    return s.to_bytes(16, "little")


def check_file(path: str, header: List[str]) -> Tuple[bool, int, bytes]:
    """
    Reads a copy line by line (no list kept in memory).
    Parameters:
        path    copy to check
        header  expected header lines
    Returns:
        (header identical, number of point lines, order-independent digest of the point lines)
    Side effect: reads the file.
    """
    s = 0
    count = 0
    head_ok = True
    with open(path, "r", encoding="ascii") as f:
        for k, l in enumerate(f):
            if k < len(header):
                head_ok = head_ok and l == header[k]
                continue
            s = (s + int.from_bytes(hashlib.md5(l.encode("ascii")).digest(), "little")) & ((1 << 128) - 1)
            count += 1
    return head_ok, count, s.to_bytes(16, "little")


def out_name(model: str, b: int, s: int) -> str:
    """
    Parameters:
        model   name without .pts, ending in _s0
        b, s    block size, seed
    Returns: <name>_blk<b>_<N>_s<s>.pts, or <name>_blk<b>_s<s>.pts without N. No side effects.
    """
    base = model[:-3]
    m = re.match(r"^(.*)_(\d+)$", base)
    return f"{m.group(1)}_blk{b}_{m.group(2)}_s{s}.pts" if m else f"{base}_blk{b}_s{s}.pts"


def write_copy(path: str, header: List[str], points: List[str], b: int, s: int) -> None:
    """
    Writes the block-permuted copy to path.part, then renames it (no partial file).
    Raises FileExistsError if path.part exists.
    Side effects: creates path.part, renames it to path.
    """
    nb = (len(points) + b - 1) // b
    order = permutation(nb, s)
    part = path + ".part"
    with open(part, "x", encoding="ascii", newline="") as f:
        f.writelines(header)
        for k in order:
            f.writelines(points[k * b:(k + 1) * b])
    os.rename(part, path)


def main(argv: List[str]) -> int:
    """
    Parameters:
        argv    [folder] (default: home folder)
    Returns:
        exit code: 0 ok, 1 absent model or failed check
    Side effects: lock files in the current folder, writes the copies, prints a line per copy.
    """
    folder = argv[0] if argv else os.path.expanduser("~")
    lock = open("mb_reels_blocs.lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print("mb_reels_blocs.py is already running (lock mb_reels_blocs.lock): stop.", file=sys.stderr)
        return 1
    measure = open("mb_sphere_dist.lock", "w")      # not during a measurement
    try:
        fcntl.flock(measure, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print("a measurement is running (lock mb_sphere_dist.lock): stop.", file=sys.stderr)
        return 1
    bad = 0
    made = 0
    for model in MODELS:
        src = os.path.join(folder, model + ".pts")
        if not os.path.exists(src):
            print(f"ABSENT : {src}")
            bad += 1
            continue
        header, points = read_model(src)
        ref = digest(points)
        for b, seeds in BLOCKS:
            for s in seeds:
                dst = os.path.join(folder, out_name(model, b, s))
                if os.path.exists(dst):
                    print(f"existe déjà : {dst}")
                else:
                    write_copy(dst, header, points, b, s)
                head_ok, count, dg = check_file(dst, header)   # same header, same set of lines
                if not head_ok or count != len(points) or dg != ref:
                    print(f"ECHEC : {dst} : contenu différent de {src}")
                    bad += 1
                    continue
                made += 1
                print(f"{dst} : {count} points, contrôle ok", flush=True)
    print(f"Copies contrôlées : {made} (attendu {len(MODELS) * sum(len(s) for _, s in BLOCKS)})")
    print(f"Absents ou échecs : {bad} (attendu 0)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
