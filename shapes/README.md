# Generators of the clouds

Python 3.8 or later. `shapes.py`, `export_shapes.py`, `ordonne_pts.py`, `tourne_pts.py`,
`etire_spheres.py` and `bruite_pts.py` need numpy. `etire_x.py` uses only the standard library.

All of them write `.pts` files:

- `#` comment lines describing the generation;
- a line `n 3`;
- n lines `x y z`, written with `%.17g` (exact doubles).

An existing file is never overwritten.

Some header lines are kept in French. They are read by `../analysis/inventaire.py`, so do not
change them. Examples: `Shape = ... graine = ...`, `ordonne_pts.py : ordre ... depuis ...`,
`source = ... x multiplie par e = ...`, `source = ... bruit normal W = ...`.

## `shapes.py`: the shapes

`shapes.create_set(shape, size, width, radius, z_height, elongation, elong_axis)` draws one cloud.

The sequence of `np.random` calls is part of the definition of each shape: changing it changes
the clouds drawn from a given seed.

| group | shapes |
|---|---|
| volumes | `square` (cube), `Gaussian`, `disk` (ball), `octahedron`, `tetrahedron`, `cone` |
| surfaces (`width` = relative thickness, 0 = exact surface) | `cube_peau`, `octaedre_peau`, `faces` (tetrahedron skin), `cone_creux` (cone skin with its base), `reuleaux_rev` (Reuleaux spindle), `ring` (sphere), `fou` (bishop) |
| caps (`radius` = half-angle in degrees) | `sphere_paires` (antipodal caps), `sphere_tetra` (tetrahedral caps) |
| prisms (`z_height` = height, `circ` = circumscribed diameter of the base) | bases `square`, `disk`, `hexagon`, `triangle`, `ring`, `hexagone_creux`, `triangle_creux`; `reuleaux` (Reuleaux triangle extruded; tetrahedral Reuleaux if `z_height` is None or 0) |
| not in the paper | `annulus`, `pentagon`, `meissner_*`, `worst*`, `cercle`, `cercle_apex` |

`elongation` multiplies the coordinates along `elong_axis`.

**Seeding.** The elongation is always applied, even for e = 1, so the axis can change the last bits
of the coordinates. To reproduce a cloud, take every parameter from its header.

## `export_shapes.py`: write clouds

```bash
python export_shapes.py SHAPE N [--repeat R] [--seeds S ...] [--width W] [--radius R]
                        [--z-height H|circ|none] [--elongation e] [--axis X Y Z] [--pattern P]
```

Cloud number `rep` (0 … R−1) is drawn after `np.random.seed(seeds[rep])`. The default seed is
rep + 1, the convention of the paper.

The default axis (1, 3, 7) is the one of the synthetic clouds of the paper. The bishop and the
elongated cone skin use `--axis 0 0 1`.

The output pattern can use the fields `{shape} {w} {r} {e} {N} {rep} {graine}`.

`--width` and `--radius` are refused for shapes that do not take them.

This script replaces the export mode of the former Python driver (`maxdist_pipeline.py`). For the
same parameters, it gives the same coordinates, bit for bit.

## Variants of a cloud

| script | usage | output |
|---|---|---|
| `ordonne_pts.py` | `python ordonne_pts.py cloud_mel.pts [...] [--tranches 720]` | `_bh` (z increasing), `_hb` (z decreasing), `_tour` (turntable: azimuth slices, then z): same doubles, another file order |
| `tourne_pts.py` | `python tourne_pts.py cloud_s<i>_mel.pts [...] [--rotations rz45 rx45 rdiag rand]` | `_mel-r<name>`: rotated copies; the matrix is in the header; `rand` uses seed i |
| `etire_x.py` | `python etire_x.py source.pts "out_x{d}.pts" d1 [d2 ...]` | x multiplied by 1 + d (stretched spheres of the paper) |
| `etire_spheres.py` | `python etire_spheres.py PTS_DIR N REPEAT [d ...]` | `sphere_x<d>_<N>_s<rep>.pts` from `sphere_<N>_s<rep>.pts`; default d: the flattened spheres of the paper (d < 0) |
| `bruite_pts.py` | `python bruite_pts.py SRC_DIR DST_DIR N REPEAT` | `sphere_w<W>_<N>_s<rep>.pts`: displacement N(0, W) along the normal; the same draw for every W |

A rotated copy differs from its source by rounding: its squared diameter can change by a few ulp.
Compare the methods on the same copy only.

## Real models: `../tools/`

| script | usage |
|---|---|
| `ply2pts.py` | `python ply2pts.py model.ply out.pts`: vertices of a PLY file (ascii or binary), in file order |
| `mb_reels_blocs.py` | `python mb_reels_blocs.py [folder]`: block-permuted copies `<name>_blk<b>_<N>_s<s>.pts`. b = 1 is a full shuffle, the `mel` variant of the paper, identical to `-layout permute -lseed s` of `test-diameter` |
