#!/usr/bin/env python3
"""coloc.abf for HCM-only (GCST90435254) x LV/muscle sQTL — RECONSTRUCTED.

Reconstructed 2026-12-20 from documented parameters (manuscript Methods and
docs/MISSING_COMPONENTS.md item A1). The original driver script was not found
in the project tree and this file is NOT presented as original code. It uses
the project's validated coloc.abf engine
(scripts/01_extraction_screening/coloc_abf.py) and the harmonised pair files
written by prep_hcmonly.py in this folder.

Parameters (as documented): Wakefield ABF, W = 0.2^2 for HCM log-odds,
W = 0.15^2 for sQTL; priors p1 = p2 = 1e-4, p12 in {1e-5 (primary),
5e-6, 1e-6}; windows +/-250/100/50 kb around chr16:4,206,754 (GRCh37).

Validation 2026-12-20: reproduces results/tables/coloc_abf_hcmonly.tsv
exactly (all 18 rows; e.g. HCMonlyxLV +/-250 kb, p12=1e-5:
nsnps=1579, PP.H4=0.9462595820299924; HCMonlyxmuscle: nsnps=1577,
PP.H4=0.007310924417135565).

Usage:
    python3 coloc_abf_hcmonly.py [--data-dir DIR] [--out FILE]
--data-dir must contain pair_HCMonly_{LV,muscle}_{HCMonly,LV,muscle}.tsv
(default: data/editorial_fixes relative to the project root, or the
SRL_DATA_DIR environment variable).
"""
import argparse
import csv
import os
import sys
from pathlib import Path

CENTER = 4206754
WINDOWS_KB = (250, 100, 50)
P12_GRID = (1e-5, 5e-6, 1e-6)
PAIRS = (("HCMonlyxLV", "LV"), ("HCMonlyxmuscle", "muscle"))


def load_engine():
    here = Path(__file__).resolve()
    for cand in (here.parent.parent / "01_extraction_screening",
                 here.parent, Path.cwd()):
        if (cand / "coloc_abf.py").exists():
            sys.path.insert(0, str(cand))
            from coloc_abf import coloc_abf
            return coloc_abf
    raise SystemExit("coloc_abf.py engine not found next to this script tree")


def read_pair(data_dir, qtl):
    def read(name):
        with open(data_dir / name, newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    a = read(f"pair_HCMonly_{qtl}_HCMonly.tsv")
    b = read(f"pair_HCMonly_{qtl}_{qtl}.tsv")
    assert len(a) == len(b) and all(x["snp"] == y["snp"] for x, y in zip(a, b)), \
        f"pair files for {qtl} are not row-aligned"
    return a, b


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", default=os.environ.get(
        "SRL_DATA_DIR", "data/editorial_fixes"))
    ap.add_argument("--out", default="coloc_abf_hcmonly.tsv")
    args = ap.parse_args()
    coloc_abf = load_engine()
    data_dir = Path(args.data_dir)
    rows = []
    for pair, qtl in PAIRS:
        a, b = read_pair(data_dir, qtl)
        for w in WINDOWS_KB:
            sel = [(x, y) for x, y in zip(a, b)
                   if CENTER - w * 1000 <= int(x["pos"]) <= CENTER + w * 1000]
            for p12 in P12_GRID:
                r = coloc_abf(
                    [float(x["beta"]) for x, _ in sel],
                    [float(x["se"]) for x, _ in sel],
                    [float(y["beta"]) for _, y in sel],
                    [float(y["se"]) for _, y in sel],
                    p1=1e-4, p2=1e-4, p12=p12, W1=0.2 ** 2, W2=0.15 ** 2)
                rows.append({"pair": pair, "window_kb": w, "p12": p12, **r})
    fields = ["pair", "window_kb", "p12", "nsnps", "PP.H0", "PP.H1",
              "PP.H2", "PP.H3", "PP.H4", "logS1", "logS2", "logS12"]
    with open(args.out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        wr.writeheader()
        wr.writerows(rows)
    print(f"wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main()
