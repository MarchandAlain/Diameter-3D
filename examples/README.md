# Example clouds

Three clouds of 12,800 points, in the `.pts` format read by `test-diameter` and by `shapes.py`:
`#` comment lines (the parameters of the generation), a line `12800 3`, then one line `x y z`
per point, written with `%.17g`.

| file | shape | made by | squared diameter |
|---|---|---|---|
| `vol_square_12800_s0.pts` | solid cube, elongated along (1, 3, 7) with e = 1 (unchanged) | `export_shapes.py square 12800` (seed 1) | 2.7224404063278183 |
| `fou_12800_s0_mel.pts` | bishop (chess piece), surface, random order | `export_shapes.py fou 12800 --width 0 --axis 0 0 1` (seed 1) | 4.2543703430224156 |
| `sphere_12800_s0.pts` | sphere of radius 0.5 (surface) | `gener-points -dist s -dim 3 -p 12800 -seed 30128` (M&B) | 0.99999999564536801 |

The squared diameters were computed by the radial filter (`-meth pipeline`), by M&B exact
(`-meth exact`) and by brute force (`-meth quadr`). All three give the same value, to the last bit.

```bash
../c/test-diameter-eval -pts fou_12800_s0_mel.pts -meth pipeline -mode eval
```

The cube and the bishop can be regenerated identically (Python 3.8+, numpy):

```bash
python ../shapes/export_shapes.py square 12800 --pattern "vol_square_12800_s0_bis.pts"
python ../shapes/export_shapes.py fou 12800 --width 0 --axis 0 0 1 --pattern "fou_12800_s0_mel_bis.pts"
```

Only the first header line (date of the export) differs.

On the cube, the first radial filter removes nearly every point. On the sphere, every point is nearly at the same distance from
the centre, so the radial filter removes almost nothing: it is one of the hard cases of the paper.

Licence: CC BY 4.0 (see `../LICENSE-data`).
