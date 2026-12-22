# Measurement scripts

Bash scripts of the measurement campaigns of the paper. They call the three binaries
described in `../c/README.md`:

- `test-diameter-eval`: times.
- `test-diameter-stats`: M&B distance counter.
- `test-diameter-pstats`: counters of the radial filter.

The binaries are looked for in the folder of the script, or in `$BIN`.

## Common rules

- **Two passes.** `bash <script> dist` measures distances per point, survivors, shares and
  eliminations, and checks that every method gives the same squared diameter.
  `bash <script> temps` measures CPU times: 5 runs per cloud, the methods interleaved. Run it on
  an idle machine.
- **Resume.** A measurement already in the output file is not redone. If a script is interrupted,
  running it again finishes the work.
- **Lock.** Only one campaign at a time (common lock `mb_sphere_dist.lock`): timings must not
  compete.
- **Settings.** Every `PIPELINE_*` variable is unset, so the radial filter runs with its defaults.
  The `dist` pass checks the `pipeline_blocks` line of each cloud. Only `mb_var.sh` sets other
  values, and only on purpose.
- **Outputs** go to the current folder: `<campaign>_dist.tsv`, `<campaign>_temps.tsv`,
  `<campaign>_log.txt`.
  - The column names and labels are in French. They are read by `../analysis/`.
  - At the end, each script prints `Failures in <log>, all runs together (expected 0): <n>`.
- **Variables.** Every setting below is an environment variable with a default: `PTS` (folder of
  the clouds), `N`, `NUAGES` (number of clouds), `SERIES`, `METHODES` (among
  `pipeline peled exact`). The number of runs per cloud (`KTEMPS=5`) is set in each script. Example:
  `N=204800 METHODES="pipeline peled" bash mb_fN.sh temps`.

Methods, as named in the output files:

| label | method |
|---|---|
| `pipeline` | radial filter (*Rad*) |
| `peled` | `-meth peled -upd max-exact`, hybrid of Har-Peled and M&B exact (*Pel*) |
| `exact` | M&B exact (*MB*); a single run on large clouds |

## Campaigns

| script | clouds | sizes | tables of the paper |
|---|---|---|---|
| `mb_fN.sh` | synthetic shapes `pts/f<N>/{vol,surf,prisme,etire}/<shape>_<N>_s<i>.pts` | 12,800 (16 clouds), 204,800 and 1,638,400 (8 clouds) | times, distances, exponents |
| `mb_formes.sh` | hard shapes: cone skin, Reuleaux spindle, sphere (`~/pts_formes`) | 12,800 to 1,638,400 | times, exponents |
| `mb_sphere_ref.sh` | sphere of M&B stretched along x by 1 + d (`~/pts_sphere`); with `DLIST`, `MOTIF`, `SERIE`: flattened or noisy sphere | 12,800 to 204,800 | nearly perfect sphere |
| `mb_cone_e.sh` | cone skin elongated along its axis (`~/pts_cone_e`) | 51,200 | elongation |
| `mb_var.sh` | bishop: file order (`ORDRES`), rotations, noise, elongation; settings `REGLAGES` = `def`, `file`, `fileN` | 12,800 to 1,638,400 | variations of the bishop |
| `mb_reels_ref.sh` | real models: `ref` (file order) and `mel` (shuffled copy) | 35,947 to 14,027,872 | real models |

The header of each script gives its own options and examples. To generate the clouds, see
the main `README.md`.

## Settings of `mb_var.sh`

| setting | environment |
|---|---|
| `def` | defaults (φ order by chunks of 1024, blocks R256) |
| `file` | `PIPELINE_ORDER=file` (order of the file) |
| `fileN` | `PIPELINE_ORDER=file PIPELINE_K=N PIPELINE_K_MX=N` (order of the file, a single block) |

## Output files

The output columns are described in the header of each script. The `dist` files give, per cloud:

- distances per point of each method and of each phase of the radial filter (`md` MiniDisk,
  `filtre` radial filter, `C`, `D`);
- survivors of the first filter;
- eliminated points by mechanism;
- the squared diameter `squared`, written with 17 digits.

The `temps` files give one line per run: `methode`, run number `k`, CPU `secondes`, `squared`.
