# Legacy

`maxdist_minidisk_model.py` is the first Python model of the pipeline (MiniDisk, then MaxDist with
the radial filter, local invariant and periodic radial recall), in 2D or 3D. Its comments are in
French.

It was used to explore the method before the C implementation. The paper's measurements were all
made with the C code (`../c`), whose algorithm has changed since (blocks, φ order, lazy radial
test, compactions). This file is kept for the record only.

Licence: GPL v3 (see `../LICENSE`).
