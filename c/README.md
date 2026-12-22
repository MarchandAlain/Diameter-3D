# C code: the radial filter inside the test program of Malandain & Boissonnat

This folder holds the C implementation of the radial filter (`pipeline-diam.c`, `pipeline-diam.h`).
The filter was built into the test program `test-diameter` of G. Malandain and J.-D. Boissonnat
(INRIA, 2002), so the methods can be compared on the same input, with the same timer and the
same distance counter.

> **Status of the M&B code.** The M&B sources (`alloc.c`, `pick.c`, `print.c`, `rand.c`,
> `read.c`, `util.c`, `exact-diam.c`, `apprx-diam.c`, `peled-like.c`, their headers,
> `test-diameter.c` and `gener-points`) are not published here yet. They will be added only
> if their authors agree. `test-diameter.c` was modified for this work: method
> `-meth pipeline` and options `-layout` and `-lseed`.

Reference: G. Malandain, J.-D. Boissonnat, *Computing the diameter of a point set*,
DGCI 2002, LNCS 2301, pp. 197–208 (research report INRIA RR-4233).

## Building

Put `pipeline-diam.c` and `pipeline-diam.h` beside the M&B sources, then build three binaries.
They differ only in the instrumentation compiled in:

```bash
SRC="alloc.c pick.c print.c rand.c read.c util.c exact-diam.c apprx-diam.c peled-like.c test-diameter.c pipeline-diam.c"
gcc -O2 -w -I. $SRC                     -o test-diameter-eval   -lm   # times (no counters)
gcc -O2 -w -I. $SRC -D_STATS_           -o test-diameter-stats  -lm   # M&B distance counter
gcc -O2 -w -I. $SRC -D_PIPELINE_STATS_  -o test-diameter-pstats -lm   # counters of the radial filter
```

| flag | effect |
|---|---|
| `-D_STATS_` | M&B counter: "average complexity" = distance computations per point (every method, radial filter included) |
| `-D_PIPELINE_STATS_` | radial filter: lines `pipeline_blocks` and `pipeline_stats` on stderr (blocks, phases, eliminations, survivors, compactions) |
| `-D_PIPELINE_TIMES_` | radial filter: line `pipeline_times` on stderr (time of each phase); not used for the tables of the paper |

Time measurements use `test-diameter-eval`: the counters slow the code down.
The scripts in `../scripts` expect the three binaries in their own folder, or in `$BIN`.

## Running

```bash
./test-diameter-eval -pts cloud.pts -meth pipeline -mode time -trials 1
./test-diameter-stats -pts cloud.pts -meth exact -mode eval
./test-diameter-eval -pts cloud.pts -meth peled -upd max-exact -mode time
```

Options used in the paper (see `-help` for the others):

| option | meaning |
|---|---|
| `-pts FILE` | point file (`.pts`: `#` comment lines, a line `n 3`, then n lines `x y z`) |
| `-meth exact` | M&B exact algorithm (double normals) |
| `-meth peled -upd max-exact` | Har-Peled's method in M&B's implementation, with the exact M&B update between boxes: the "hybrid" of the paper (*Pel*) |
| `-meth quadr` | brute force (check only) |
| `-meth pipeline` | radial filter (this work, *Rad*) |
| `-mode eval` | one computation; prints the diameter (`squared = ...`) and, with the counter, the distances per point |
| `-mode time -trials T` | CPU time, T repetitions |
| `-layout file\|permute\|scatter`, `-lseed S` | memory layout of the points, applied once after reading. `file`: as read. `permute`: the list of pointers permuted by seed S (Fisher–Yates driven by splitmix64). `scatter`: coordinates moved to permuted slots, list order kept. Default `file`, `-lseed 1` |

## Settings of the radial filter (environment variables)

Every setting has a default. The defaults are the settings of the paper, and every script of
`../scripts` unsets these variables (except `mb_var.sh`, which sets some of them on purpose). A
malformed value is a fatal error (message on stderr, no silent fallback).

| variable | default | meaning |
|---|---|---|
| `PIPELINE_ORDER` | `phi` | visit order: `phi` (or `phi256`) = chunks of the file visited with a step of about n_chunks/φ; `file` = order of the file |
| `PIPELINE_ORDER_B` | 1024 | points per chunk of the φ order (fewer than 3 full chunks: order of the file) |
| `PIPELINE_PHI` | φ = 1.618… | divisor of the step of the φ order (a number > 1) |
| `PIPELINE_K` | `R256` | block size k of MiniDisk: `R256` = min(16384, (N + 4096)/256), i.e. about 256 blocks; `R512` = half of it; or a fixed integer |
| `PIPELINE_K_MX` | value of `PIPELINE_K` | block size of MaxDist, recomputed on the live size (same syntax) |
| `PIPELINE_COMPACT_F` | 8 | compaction window W = max(k, L / F) for L live points |
| `PIPELINE_COMPACT_HOLES` | 0.25 | compaction of a window when this fraction of it is holes (in (0, 1]) |
| `PIPELINE_COPY` | 0.2 | the coordinates of the survivors are copied into contiguous memory when they number at most this fraction of the slots (in [0, 0.2]; 0 = never) |

With `-D_PIPELINE_STATS_`, the line `pipeline_blocks` prints the settings actually applied, e.g.
`order_b=1024 k_mx=R256 compact_f=8 compact_holes=0.25 copy=0.2`. The scripts check it.

## Files

| file | md5 | content |
|---|---|---|
| `pipeline-diam.c` | e6f3bbf1c89e5600608c8e10b2f411c6 | radial filter: MiniDisk by blocks, first radial filter, MaxDist with local elimination, lazy radial test, compactions, survivor copy |
| `pipeline-diam.h` | cebcb96162ec2595939cd56bfcc7ed37 | interface called by `test-diameter.c` |

This is the reference version of 11/11/2026, used for every measurement of the paper.

Licence: GPL v3 (see `../LICENSE`) for `pipeline-diam.c` and `pipeline-diam.h`. The M&B code
keeps the licence of its authors.
