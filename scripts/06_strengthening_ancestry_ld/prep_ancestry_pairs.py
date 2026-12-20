#!/usr/bin/env python3
"""Build ancestry-LD pair datasets from the existing EUR pair files.

Design (LD-swap sensitivity): start from each existing EUR pair variant set
(already MAF>=0.01 in EUR LD panel and in each dataset, alleles oriented to
the 1000G ALT, beta per ALT). For each of AFR/EAS/SAS, drop variants with
ancestry-panel MAF < 0.01 (monomorphic included), replace ld_af with the
ancestry AF, and build the LD correlation matrix from that ancestry's
dosages (mean-imputation for missing genotypes, exactly as
data/susie_coloc/prep_datasets.py). Summary statistics are untouched, so the
only changes vs the EUR analysis are the LD matrix, the MAF supplied to
SuSiE, and the ancestry-MAF pruning. No variants are added (variants rare in
EUR but common in AFR/EAS/SAS remain excluded, as in the EUR analysis).

Outputs per pair x ancestry in this directory:
  pair_<pair>_<ANC>_<dataset>.tsv   subset pair file (ld_af = ancestry AF)
  pair_<pair>_<ANC>_LD.npz/.csv.gz  LD correlation matrix, pair-file SNP order
  dropped_<pair>_<ANC>.tsv          dropped variants with ancestry AF/MAF/reason
  pair_summary_ancestry.tsv         counts, monomorphic counts, min eigenvalue
"""
from pathlib import Path
import numpy as np, pandas as pd

BASE = Path.home() / "workspace/research/srl-conjecture-protocol"
OUT = BASE / "data/strengthening/ancestry_ld"
ANCESTRIES = ["AFR", "EAS", "SAS"]
PAIRS = {  # pair -> (dataset_a file, dataset_b file, name_a, name_b)
    "HCMonlyxLV": (BASE / "data/editorial_fixes/pair_HCMonly_LV_HCMonly.tsv",
                   BASE / "data/editorial_fixes/pair_HCMonly_LV_LV.tsv", "HCMonly", "LV"),
    "pulsexLV": (BASE / "data/susie_coloc/pair_pulse_LV_pulse.tsv",
                 BASE / "data/susie_coloc/pair_pulse_LV_LV.tsv", "pulse", "LV"),
    "pulsexmuscle": (BASE / "data/susie_coloc/pair_pulse_muscle_pulse.tsv",
                     BASE / "data/susie_coloc/pair_pulse_muscle_muscle.tsv", "pulse", "muscle"),
}
TARGETS = ["4206754_TC_T", "4207285_T_C", "4208172_T_C"]

union = pd.read_csv(OUT / "union_variants.tsv", sep="\t", dtype={"snp": str})
af = pd.read_csv(OUT / "variant_af_by_ancestry.tsv", sep="\t", dtype={"snp": str}).set_index("snp")
union_idx = {s: i for i, s in enumerate(union.snp)}
dosages = {anc: np.load(OUT / f"dosages_{anc}.npz")["dosages"].astype(np.float64)
           for anc in ANCESTRIES}
n_samples = {anc: dosages[anc].shape[1] for anc in ANCESTRIES}

summary = []
for pair, (fa, fb, na, nb) in PAIRS.items():
    da = pd.read_csv(fa, sep="\t", dtype={"snp": str})
    db = pd.read_csv(fb, sep="\t", dtype={"snp": str})
    assert list(da.snp) == list(db.snp), pair
    for anc in ANCESTRIES:
        anc_af = af.loc[da.snp, f"{anc}_af"].values
        anc_maf = np.minimum(anc_af, 1 - anc_af)
        keep_mask = anc_maf >= 0.01
        keep_snps = da.snp[keep_mask].tolist()
        dropped = da.loc[~keep_mask, ["snp", "pos", "ref", "alt", "rsid"]].copy()
        dropped["ancestry"] = anc
        dropped["ancestry_af"] = anc_af[~keep_mask]
        dropped["ancestry_maf"] = anc_maf[~keep_mask]
        dropped["eur_ld_af"] = da.loc[~keep_mask, "ld_af"].values
        dropped["reason"] = np.where(dropped.ancestry_maf == 0,
                                     "monomorphic_in_ancestry_panel",
                                     "ancestry_maf_lt_0.01")
        dropped.to_csv(OUT / f"dropped_{pair}_{anc}.tsv", sep="\t", index=False)

        # LD correlation matrix from ancestry dosages, pair-file SNP order
        rows = [union_idx[s] for s in keep_snps]
        X = dosages[anc][rows, :].copy()
        colmean = np.nanmean(X, axis=1, keepdims=True)
        inds = np.where(np.isnan(X)); X[inds] = np.take(colmean, inds[0])
        Xc = X - X.mean(axis=1, keepdims=True)
        sd = Xc.std(axis=1, ddof=0)
        assert (sd > 0).all(), f"{pair} {anc}: monomorphic after MAF filter"
        R = (Xc @ Xc.T) / (X.shape[1] * np.outer(sd, sd))
        np.fill_diagonal(R, 1.0); R = np.clip(R, -1, 1)
        np.savez_compressed(OUT / f"pair_{pair}_{anc}_LD.npz",
                            R=R.astype(np.float64), snp=np.array(keep_snps))
        pd.DataFrame(R, index=keep_snps, columns=keep_snps).to_csv(
            OUT / f"pair_{pair}_{anc}_LD.csv.gz", float_format="%.6f")

        for d, name in [(da, na), (db, nb)]:
            sub = d[keep_mask].copy()
            sub["ld_af"] = anc_af[keep_mask]  # ancestry AF, cf. EUR ld_af in originals
            sub.to_csv(OUT / f"pair_{pair}_{anc}_{name}.tsv", sep="\t", index=False)

        row = dict(pair=pair, ancestry=anc, n_samples=n_samples[anc],
                   n_variants_eur_pair=len(da), n_variants=len(keep_snps),
                   n_dropped=int((~keep_mask).sum()),
                   n_dropped_monomorphic=int((anc_maf[~keep_mask] == 0).sum()),
                   n_dropped_maf_lt_001_polymorphic=int(
                       ((anc_maf[~keep_mask] > 0)).sum()),
                   ld_min_eig=float(np.linalg.eigvalsh(R).min()),
                   targets_retained=";".join(t for t in TARGETS if t in keep_snps))
        summary.append(row)
        print(row)

pd.DataFrame(summary).to_csv(OUT / "pair_summary_ancestry.tsv", sep="\t", index=False)
print("DONE")
