#!/usr/bin/env python3
"""
analyse.py - tables of the paper from the inventory (26/11/2026).

    python3 analyse.py --table temps --N 12800 --sortie temps_12800.tsv
    python3 analyse.py --table exposants --N 12800 --N 204800 --N 1638400 --sortie k.tsv

Reads inventaire/fichiers.tsv (brut-ref files), inventaire/nuages.tsv, noms_formes.tsv and priorites.tsv;
writes one TSV table (one row per series and per size, or per series for the exponents) and a summary.
Tables:
    temps      times in ms: Rad, MB, Pel (median, Q1, Q3 over the clouds), MB/Rad and Pel/Rad paired
    dist       distances per point: Rad, MB, MB/Rad
    exposants  exponent k per method, of the median time (or of the distances with --mesure dist), with a
               95 % interval by bootstrap over the clouds (--ic-tirages, --ic-graine)
"""
import argparse
import csv
import os
import sys
from typing import List

import lecture
import noms as nm
import tables

ICI = os.path.dirname(os.path.abspath(__file__))


def options(argv: List[str]) -> argparse.Namespace:
    """Command line options. Side effect: argparse exits on error."""
    ap = argparse.ArgumentParser(description="Tables of the paper from the inventory.")
    ap.add_argument("--table", required=True, choices=("temps", "dist", "exposants"))
    ap.add_argument("--N", type=int, action="append", help="size kept (repeatable; default: all)")
    ap.add_argument("--familles", help="families kept, separated by commas (fN,fou,formes,...)")
    ap.add_argument("--reglage", default="def", help="setting of the radial filter: def (default), file, fileN")
    ap.add_argument("--mesure", default="temps", choices=("temps", "dist"), help="quantity of the exponents")
    ap.add_argument("--fichiers", help="read only the raw files whose path contains this pattern")
    ap.add_argument("--quartiles", default="inclusive", choices=("inclusive", "exclusive"))
    ap.add_argument("--ic-tirages", type=int, default=2000,
                    help="exponents: bootstrap draws over the clouds for the 95 %% interval (0: none; default 2000)")
    ap.add_argument("--ic-graine", type=int, default=1, help="seed of the bootstrap (default 1, reproducible)")
    ap.add_argument("--inventaire", default="inventaire", help="folder of fichiers.tsv and nuages.tsv")
    ap.add_argument("--runs", default="runs", help="folder of the results")
    ap.add_argument("--noms", default=os.path.join(ICI, "noms_formes.tsv"))
    ap.add_argument("--priorites", default=os.path.join(ICI, "priorites.tsv"))
    ap.add_argument("--chiffres", type=int, default=4, help="significant digits (default 4)")
    ap.add_argument("--virgule", action="store_true", help="decimal comma (Excel in French)")
    ap.add_argument("--sortie", required=True)
    ap.add_argument("--ecraser", action="store_true")
    return ap.parse_args(argv)


def construire(a: argparse.Namespace, mesures: List[lecture.Mesure], table_noms) -> tuple:
    """Rows and columns of the requested table. Raises ValueError. No side effects."""
    if a.familles:
        garde = set(a.familles.split(","))
        mesures = [m for m in mesures if m.famille in garde]
    if a.table == "exposants":
        if a.ic_tirages < 0:
            raise ValueError("--ic-tirages must be >= 0")
        return (tables.table_exposants(mesures, a.mesure, a.reglage, a.N, table_noms, a.ic_tirages, a.ic_graine),
                tables.colonnes_exposants(a.mesure))
    return (tables.table_mesures(mesures, a.table, a.reglage, a.N, table_noms, a.quartiles),
            tables.colonnes_mesures(a.table))


def ecrire(path: str, colonnes: List[str], lignes: List[dict], chiffres: int, virgule: bool) -> None:
    """Writes the TSV table. Side effect: writes the file."""
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(colonnes)
        for l in lignes:
            w.writerow([tables.formater(l.get(c), chiffres, virgule) for c in colonnes])


def bilan(ch: lecture.Chargement, lignes: List[dict], sortie: str) -> None:
    """Summary on screen. Side effect: writes on stdout."""
    print("Files read: %d (%s)" % (sum(ch.lus.values()), ", ".join("%s %d" % kv for kv in sorted(ch.lus.items()))))
    if ch.non_lus:
        print("brut-ref files not read (format without adapter): " +
              ", ".join("%s %d" % kv for kv in sorted(ch.non_lus.items())))
    print("Records: %d" % len(ch.mesures))
    for (fichiers, choix), n in sorted(ch.doublons.items()):
        print("Duplicates: %d keys in %s -> kept %s" % (n, " / ".join(fichiers), choix))
    print("Diameters: a single squared diameter per cloud, all files together")
    print("Table: %d rows -> %s" % (len(lignes), sortie))


def main(argv: List[str]) -> int:
    """Entry point. Returns: 0, or 1 after an error message. Side effects: reads, writes the output."""
    a = options(argv)
    if os.path.exists(a.sortie) and not a.ecraser:
        print("%s already exists: stop (--ecraser to replace it)." % a.sortie, file=sys.stderr)
        return 1
    try:
        table_noms = nm.charger_noms(a.noms)
        ch = lecture.charger(a.inventaire, a.runs, a.priorites if os.path.exists(a.priorites) else None,
                             a.fichiers)
        lignes, colonnes = construire(a, ch.mesures, table_noms)
    except (OSError, ValueError) as e:
        print("Error: %s" % e, file=sys.stderr)
        return 1
    ecrire(a.sortie, colonnes, lignes, a.chiffres, a.virgule)
    bilan(ch, lignes, a.sortie)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
