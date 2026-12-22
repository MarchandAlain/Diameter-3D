# The radial filter: exact diameter of 3D point sets

Code and data for the paper **"The radial filter"** (A. Marchand, CNRS, December 2026), included
here as `the radial filter_dec_21_2026.pdf`.

The radial filter computes the **exact** diameter (the farthest pair of points) of a set of
n points in 3D. It works in four steps:

1. MiniDisk computes the minimum enclosing ball by blocks.
2. A radial filter removes every point that is too close to the centre to belong to a pair
   longer than the current estimate.
3. MaxDist runs an exhaustive search over the survivors, with local elimination and a lazy
   radial test.
4. The arrays are compacted periodically.

The worst case is still quadratic. On the synthetic and real clouds of the paper, the cost grows
nearly linearly with n. The C implementation is compared with the exact algorithm of Malandain &
Boissonnat (M&B, 2002) and with their implementation of Har-Peled's method.

## Contents

| folder | content |
|---|---|
| `c/` | C implementation of the radial filter (built into the M&B test program; see `c/README.md`) |
| `shapes/` | Python generators of the synthetic clouds and of their variants (stretch, noise, order, rotation) |
| `tools/` | conversion of the real models (PLY → .pts) and their shuffled copies |
| `scripts/` | bash scripts of the measurement campaigns (distances per point and CPU times) |
| `analysis/` | inventory of the results and computation of the tables of the paper |
| `examples/` | three small clouds (12,800 points) with their expected diameters |
| `legacy/` | first Python model of the pipeline (`maxdist_minidisk_model.py`) of sept. 18 2026, superseded by the C code |

## Requirements

- Python ≥ 3.8 with numpy (`shapes/`; `tools/ply2pts.py`). `analysis/`, `tools/mb_reels_blocs.py`,
  `shapes/etire_x.py` use only the standard library.
- bash, gcc and the M&B sources for the C code and the scripts (see `c/README.md`).
- Tested on Linux and on WSL (Ubuntu) under Windows.

## Quick start

```bash
cd examples
../c/test-diameter-eval -pts vol_square_12800_s0.pts -meth pipeline -mode eval
# ... squared = 2.7224404063278183
```

See `examples/README.md` for the expected values.

## Reproducing the clouds

The clouds of the paper are **not** distributed: they can be regenerated bit for bit. Each `.pts`
file begins with `#` lines giving every parameter of its generation. Keep the names of the
folders and files used below: the scripts and the inventory find the clouds by their names.

**Synthetic shapes** (`shapes/export_shapes.py`, seeds 1 … n for clouds `s0` … `s(n−1)`,
elongation axis (1, 3, 7)). Use 16 clouds at N = 12,800 and 8 clouds at N = 204,800 and
1,638,400. Folders, under `pts/f<N>/`:

- `vol/`: volumes. `square`, `Gaussian`, `disk`, `octahedron`, `tetrahedron`, `cone`.
- `surf/`: surfaces, `--width 0`. `cube_peau`, `octaedre_peau`, `faces`, `cone_creux`,
  `reuleaux_rev`, `sphere_paires` and `sphere_tetra` (with `--radius`, the cap half-angle).
- `prisme/`: prisms and tubes, `--z-height circ`. `disk`, `hexagon`, `triangle`, `ring`,
  `hexagone_creux` and `triangle_creux` (`--width 0`); `reuleaux` (`--width 0`).
- `etire/`: elongated shapes, `--elongation e`.

```bash
python shapes/export_shapes.py square 12800 --repeat 16 --pattern "pts/f12800/vol/{shape}_{N}_s{rep}.pts"
python shapes/export_shapes.py cone_creux 12800 --repeat 16 --width 0 --pattern "pts/f12800/surf/{shape}_{N}_s{rep}.pts"
python shapes/export_shapes.py triangle 204800 --repeat 8 --z-height circ --pattern "pts/f204800/prisme/{shape}_{N}_s{rep}.pts"
```

**Bishop** (`fou`): axis (0, 0, 1), `--width 0`, file `pts/fou/fou_<N>_s<i>_mel.pts`.

- Ordered copies: `shapes/ordonne_pts.py` (orders `bh`, `hb`, `tour`).
- Rotated copies: `shapes/tourne_pts.py` (`mel-rz45`, `mel-rx45`, `mel-rdiag`, `mel-rand`).
- Noise and elongation: `export_shapes.py --width W` or `--elongation e --axis ...`, one folder
  per variant (`fou_w0.01`, `fou_az_e0.3`, ...).

**Elongated cone skin** (`scripts/mb_cone_e.sh`): `cone_creux --width 0 --elongation e --axis 0 0 1`,
N = 51,200.

**Spheres and gentle ellipsoid**: made by M&B's `gener-points`.

- Sphere: `gener-points -dist s -dim 3 -p N -seed (30000 + N/100 + rep)`.
- Gentle ellipsoid: `-dist r`, seeds 40000 + i.

Then:

- Stretched spheres: `shapes/etire_x.py` (x × (1 + d)).
- Flattened spheres: `shapes/etire_spheres.py` (d < 0).
- Noisy spheres: `shapes/bruite_pts.py` (noise along the normal).

**Real models**: download the PLY files from their archives:

- The Stanford 3D Scanning Repository: bunny, Buddha, armadillo, Lucy, XYZ RGB dragon and
  XYZ RGB statuette.
- The Large Geometric Models Archive (Georgia Tech): hand, blade, dragon.

Then:

```bash
python tools/ply2pts.py bunny.ply ~/bunny_35947_s0.pts     # file order kept ('ref')
python tools/mb_reels_blocs.py ~                           # shuffled copies; 'mel' = <model>_blk1_s1
```

Every generator writes the coordinates with `%.17g`, so two files with the same text hold the same
doubles.

## Measurements

The scripts of `scripts/` run the campaigns of the paper. Each one does two passes:

- `dist`: distances per point, survivors and shares of each phase; the squared diameter is checked
  against M&B exact.
- `temps`: CPU times, 5 interleaved runs per cloud, on an idle machine.

A script can be stopped and run again: it does not redo the measurements already in its output.
See `scripts/README.md`.

## Analysis

```bash
cd code        # folder with runs/ (outputs of the scripts) and entetes_pts.txt (headers of the clouds)
python analysis/inventaire.py runs entetes_pts.txt inventaire
python analysis/analyse.py --table temps --N 12800 --sortie temps_12800.tsv
python analysis/analyse.py --table dist --N 12800 --sortie dist_12800.tsv
python analysis/analyse.py --table exposants --N 12800 --N 204800 --N 1638400 --sortie exposants.tsv
```

Conventions of the paper:

- Each time is the median of the runs of a cloud. The tables give the median and the quartiles
  (inclusive) over the clouds.
- Ratios between methods are paired cloud by cloud.
- The exponent k is fitted in log–log on the median times. Its 95 % interval comes from a
  bootstrap over the clouds (2,000 draws, seed 1).

See `analysis/README.md`.

## Language of the data

Comments, messages and documentation are in English. The identifiers, column names, labels and
header lines of the `.pts` and `.tsv` files are kept **in French** (`nuage`, `serie`, `methode`,
`secondes`, `graine`, ...). They are part of the data format: the analysis reads them. A short
glossary:

| French | English |
|---|---|
| nuage | cloud |
| serie | series |
| methode | method |
| secondes | seconds |
| graine | seed |
| forme | shape |
| fou | bishop (chess piece) |
| peau / creux | skin / hollow |
| etire / aplati / bruite | stretched / flattened / noisy |
| ordre (mel, bh, hb, tour) | order (shuffled, bottom-up, top-down, turntable) |
| survivants | survivors |
| temps | times |

## Licences

- Code (`shapes/`, `tools/`, `scripts/`, `analysis/`, `legacy/`, `c/pipeline-diam.*`): GNU General
  Public License v3, see `LICENSE`.
- Data (`examples/`, `results/`) and the paper: Creative Commons Attribution 4.0 International,
  see `LICENSE-data`.
- The code of Malandain & Boissonnat is not part of this repository and keeps its authors'
  licence.

## Citation

A. Marchand, *Diameter of a point set in 3-D: A radial filter algorithm*, preprint, December 2026.
https://github.com/MarchandAlain/Diameter-3D
