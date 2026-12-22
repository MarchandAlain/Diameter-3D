# Analysis

The analysis turns the raw outputs of the scripts into the tables of the paper. It needs Python 3.8
or later and only the standard library.

It runs in two steps: an inventory of the files, then the tables.

## 1. Inventory: `inventaire.py`

```bash
python inventaire.py RUNS ENTETES SORTIE [--ecraser]
```

| argument | meaning |
|---|---|
| `RUNS` | folder of the outputs of the scripts. It is only read, never written. |
| `ENTETES` | headers of every `.pts` cloud, made by the command below |
| `SORTIE` | output folder for `fichiers.tsv` and `nuages.tsv`. It must not be inside `RUNS`. |

The headers are collected without reading the whole clouds. Adapt the list of folders to the
place of your clouds:

```bash
for r in code/pts ~/pts_formes ~/pts_sphere ~/pts_cone_e /mnt/d/diam3d "HOME1:$HOME"; do
  case $r in HOME1:*) d=${r#HOME1:}; opt="-maxdepth 1";; *) d=$r; opt="";; esac
  [ -d "$d" ] || { echo "=== RACINE ABSENTE : $d"; continue; }
  find "$d" $opt -name '*.pts' -type f | sort | while read -r f; do
    echo "=== $f	$(stat -c '%s	%y' "$f" | cut -c1-30)"
    awk '/^#/{print; next} NF{print "DATA1: " $0; exit}' "$f"
  done
done > entetes_pts.txt
```

`fichiers.tsv` has one row per file of `RUNS`. Each row gives the format, a summary of the content
(clouds, methods, runs), whether several squared diameters were found for one cloud, how many of
its clouds are in `nuages.tsv`, and a status. The statuses are kept in French:

| status | meaning |
|---|---|
| `brut-ref` | raw result of the reference version: **the only status read by the tables** |
| `copie` | same content as another file (named in `copie_de`) |
| `ancien` | under `old/` |
| `reglage` | tuning test made before the reference version |
| `derive` | summary computed from other files |
| `a-verifier` | in a gathering folder, without an original elsewhere |
| `inconnu` | TSV of unknown format |
| `script`, `journal`, `verrou`, `autre` | not a TSV (script, log, lock, other) |

`nuages.tsv` has one row per cloud. Each row gives the generation parameters read in its header
(generator, shape, seed, W, e, axis, derivation and source) and the key that links it to the
result lines.

The summary on screen must show 0 groups with several squared diameters and 0 missing clouds.

## 2. Tables: `analyse.py`

Run it from the folder that holds `runs/` and `inventaire/`:

```bash
python analysis/analyse.py --table temps --N 12800 --sortie temps_12800.tsv
python analysis/analyse.py --table dist  --N 12800 --sortie dist_12800.tsv
python analysis/analyse.py --table exposants --N 12800 --N 204800 --N 1638400 --sortie exposants.tsv
python analysis/analyse.py --table temps --familles fou --reglage file --sortie fou_file.tsv
```

| option | meaning |
|---|---|
| `--table temps\|dist\|exposants` | times in ms, distances per point, or exponents k |
| `--N` | size kept (repeatable; default: all) |
| `--familles` | families kept: `fN`, `formes`, `sphere`, `cone_e`, `fou`, `reels` |
| `--reglage` | setting of the radial filter: `def` (default), `file`, `fileN` |
| `--mesure temps\|dist` | quantity of the exponents |
| `--quartiles inclusive\|exclusive` | method of the quartiles (default `inclusive`) |
| `--ic-tirages`, `--ic-graine` | bootstrap of the exponents: draws (default 2000, 0 = none) and seed (default 1) |
| `--fichiers` | read only the raw files whose path contains this pattern |
| `--inventaire`, `--runs` | folders (defaults `inventaire`, `runs`) |
| `--chiffres` | significant digits (default 4) |
| `--virgule` | decimal comma (for a spreadsheet in French) |
| `--ecraser` | replace an existing output |

How the tables are computed:

- **Times.** A cloud's time is the median of its runs. Each table cell gives the median, Q1 and Q3
  of these values over the clouds.
- **Ratios** (`MB/Rad`, `Pel/Rad`) are computed cloud by cloud, then summarized the same way.
- **Exponent k**: slope of log(median time) against log N, over the sizes kept. Its 95 % interval
  comes from a bootstrap that redraws the clouds.
- **Checks.** Every method and every run must give the same squared diameter for one cloud.
  A duplicate measurement is resolved by `priorites.tsv`, or else reported.

## Files

| file | content |
|---|---|
| `inventaire.py` | inventory of the results and of the clouds |
| `analyse.py` | command line of the tables |
| `lecture.py` | reading of the raw files into uniform records; duplicates; check of the diameters |
| `tables.py` | building of the tables |
| `stats.py` | median, quartiles, paired ratios, exponents, bootstrap (pure functions) |
| `noms.py` | names of the series in the paper; parameters read in the keys |
| `noms_formes.tsv` | name and group (volume, surface, modèle, hors article = not in the paper) of each series |
| `priorites.tsv` | files that win when the same measurement is found twice |
| `test_stats.py` | tests of `stats.py`: `python test_stats.py` |
