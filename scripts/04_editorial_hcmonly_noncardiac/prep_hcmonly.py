#!/usr/bin/env python3
"""Build pair-specific harmonised datasets + EUR LD matrices for SuSiE-coloc.
Canonical allele orientation = 1000G VCF REF/ALT; beta = per ALT allele.
Variant matching: exact (pos,ref,alt) or swapped, then normalised (trim common
prefix/suffix) key, then rsID within 10 bp.
Filters (primary): EUR LD MAF >= 0.01 and dataset MAF/EAF >= 0.01 where available.
"""
import json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
BASE = Path.home()/"workspace/research/srl-conjecture-protocol"
REG = BASE/"data/stronger_angle/regions"; OUT = BASE/"data/editorial_fixes"; LDOUT = BASE/"data/susie_coloc"
CENTER = 4206754; HALF = 250000

def norm_key(pos, a, b):
    a, b = a.upper(), b.upper()
    while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while len(a) > 1 and len(b) > 1 and a[0] == b[0]:
        a, b = a[1:], b[1:]; pos += 1
    return (pos, tuple(sorted([a, b])))

def load_gwas(acc):
    path = (BASE/"data/editorial_fixes"/f"{acc}_chr16_3956754_4456754_harmonised.tsv") if acc=="GCST90435254" else REG/f"{acc}_chr16_3956754_4456754_harmonised.tsv"
    g = pd.read_csv(path, sep="\t", dtype=str)
    for c in ["base_pair_location","beta","standard_error","p_value","effect_allele_frequency"]:
        g[c] = pd.to_numeric(g[c], errors="coerce")
    g = g.dropna(subset=["beta","standard_error"])
    g = g[(g.base_pair_location >= CENTER-HALF) & (g.base_pair_location <= CENTER+HALF)]
    return pd.DataFrame(dict(pos=g.base_pair_location.astype(int),
        allele1=g.effect_allele.str.upper(), allele2=g.other_allele.str.upper(),
        beta=g.beta, se=g.standard_error, p=g.p_value,
        maf=np.minimum(g.effect_allele_frequency, 1-g.effect_allele_frequency),
        rsid=g.rsid.astype(str))).drop_duplicates(["pos","allele1","allele2"])

def load_qtl(file, trait):
    q = pd.read_csv(REG/f"{file}_chr16_region.tsv", sep="\t")
    q = q[q.molecular_trait_id == trait]
    q = q[(q.position >= CENTER-HALF) & (q.position <= CENTER+HALF)]
    # beta is per ALT allele
    return pd.DataFrame(dict(pos=q.position.astype(int),
        allele1=q.alt.str.upper(), allele2=q.ref.str.upper(),
        beta=q.beta, se=q.se, p=q.pvalue, maf=q.maf,
        rsid=q.rsid.astype(str))).drop_duplicates(["pos","allele1","allele2"])

datasets = {
 "HCMonly": load_gwas("GCST90435254"),
  "LV": load_qtl("QTD000260_cc", "16:4204634:4206727:clu_1869_-"),
 "muscle": load_qtl("QTD000285_cc", "16:4204634:4206727:clu_1713_-"),
}
for k, v in datasets.items(): print(k, len(v))

# LD
meta = pd.read_csv(LDOUT/"ld_region_variants.tsv", sep="\t", dtype={"id": str})
D = np.load(LDOUT/"ld_eur_dosages.npz")["dosages"].astype(np.float64)
print("LD variants", len(meta), "dosages", D.shape)
meta["key"] = [norm_key(p, r, a) for p, r, a in zip(meta.pos, meta.ref, meta.alt)]
# rsid index (VCF ID may be ';'-joined)
rsid_to_idx = {}
for i, vid in enumerate(meta.id.fillna("")):
    for r in str(vid).split(";"):
        if r.startswith("rs"): rsid_to_idx.setdefault(r, []).append(i)
key_to_idx = {}
for i, k in enumerate(meta.key): key_to_idx.setdefault(k, []).append(i)

def match_ld(df):
    """Return df with ld_idx, beta oriented to LD ALT, match_type."""
    rows = []
    for r in df.itertuples(index=False):
        cand = key_to_idx.get(norm_key(r.pos, r.allele1, r.allele2), [])
        mtype = "norm_key"
        if not cand and r.rsid in rsid_to_idx:
            cand = [i for i in rsid_to_idx[r.rsid] if abs(meta.pos.iloc[i]-r.pos) <= 10]
            mtype = "rsid"
        if not cand:
            rows.append(dict(pos=r.pos, allele1=r.allele1, allele2=r.allele2, beta=r.beta,
                             se=r.se, p=r.p, maf=r.maf, rsid=r.rsid, ld_idx=-1, match_type="none"))
            continue
        # prefer exact pos+alleles
        best = None
        for i in cand:
            m = meta.iloc[i]
            exact = (m.pos == r.pos and {m.ref.upper(), m.alt.upper()} == {r.allele1, r.allele2})
            if best is None or exact: best = i
            if exact: break
        m = meta.iloc[best]
        # orient: dataset beta per allele1; want per LD alt
        # compare normalised allele forms
        def nform(pos, a, b):
            # return (pos, a_norm, b_norm) trimming like norm_key but keeping order
            while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]: a, b = a[:-1], b[:-1]
            while len(a) > 1 and len(b) > 1 and a[0] == b[0]: a, b = a[1:], b[1:]; pos += 1
            return pos, a, b
        _, a1n, a2n = nform(r.pos, r.allele1, r.allele2)
        _, refn, altn = nform(int(m.pos), m.ref.upper(), m.alt.upper())
        if a1n == altn and a2n == refn: beta = r.beta
        elif a1n == refn and a2n == altn: beta = -r.beta
        else:
            rows.append(dict(pos=r.pos, allele1=r.allele1, allele2=r.allele2, beta=r.beta,
                             se=r.se, p=r.p, maf=r.maf, rsid=r.rsid, ld_idx=-1, match_type="allele_mismatch"))
            continue
        rows.append(dict(pos=int(m.pos), allele1=m.alt.upper(), allele2=m.ref.upper(), beta=beta,
                         se=r.se, p=r.p, maf=r.maf, rsid=r.rsid, ld_idx=int(best),
                         match_type=mtype, ld_ref=m.ref.upper(), ld_alt=m.alt.upper(),
                         ld_af=float(m.eur_af)))
    return pd.DataFrame(rows)

matched = {}
for name, df in datasets.items():
    m = match_ld(df)
    matched[name] = m
    print(name, m.match_type.value_counts().to_dict(), "matched", (m.ld_idx >= 0).sum(), "/", len(m))
    m.to_csv(OUT/f"matched_{name}.tsv", sep="\t", index=False)

pairs = [("HCMonly","LV"), ("HCMonly","muscle")]
summary = []
for a, b in pairs:
    ma = matched[a][matched[a].ld_idx >= 0].drop_duplicates("ld_idx").set_index("ld_idx")
    mb = matched[b][matched[b].ld_idx >= 0].drop_duplicates("ld_idx").set_index("ld_idx")
    common = sorted(set(ma.index) & set(mb.index))
    # MAF filters
    keep = []
    for i in common:
        ld_maf = min(meta.eur_af.iloc[i], 1-meta.eur_af.iloc[i])
        if ld_maf < 0.01: continue
        if pd.notna(ma.loc[i,"maf"]) and ma.loc[i,"maf"] < 0.01: continue
        if pd.notna(mb.loc[i,"maf"]) and mb.loc[i,"maf"] < 0.01: continue
        keep.append(i)
    print(a, b, "common LD-matched", len(common), "after MAF>=0.01", len(keep))
    # LD correlation matrix for keep (dosage = ALT count; impute mean for missing)
    X = D[keep, :].copy()
    colmean = np.nanmean(X, axis=1, keepdims=True)
    inds = np.where(np.isnan(X)); X[inds] = np.take(colmean, inds[0])
    # correlation
    Xc = X - X.mean(axis=1, keepdims=True)
    sd = Xc.std(axis=1, ddof=0)
    assert (sd > 0).all(), "monomorphic after filter"
    R = (Xc @ Xc.T) / (X.shape[1] * np.outer(sd, sd))
    np.fill_diagonal(R, 1.0); R = np.clip(R, -1, 1)
    snp_ids = [f"{int(meta.pos.iloc[i])}_{meta.ref.iloc[i]}_{meta.alt.iloc[i]}" for i in keep]
    for name, m in [(a, ma), (b, mb)]:
        out = pd.DataFrame(dict(
            snp=snp_ids, pos=[int(meta.pos.iloc[i]) for i in keep],
            ref=[meta.ref.iloc[i] for i in keep], alt=[meta.alt.iloc[i] for i in keep],
            rsid=[m.loc[i,"rsid"] for i in keep],
            beta=[float(m.loc[i,"beta"]) for i in keep],
            se=[float(m.loc[i,"se"]) for i in keep],
            p=[float(m.loc[i,"p"]) if pd.notna(m.loc[i,"p"]) else np.nan for i in keep],
            maf=[float(m.loc[i,"maf"]) if pd.notna(m.loc[i,"maf"]) else np.nan for i in keep],
            ld_af=[float(meta.eur_af.iloc[i]) for i in keep]))
        out.to_csv(OUT/f"pair_{a}_{b}_{name}.tsv", sep="\t", index=False)
    np.savez_compressed(OUT/f"pair_{a}_{b}_LD.npz", R=R.astype(np.float64), snp=np.array(snp_ids))
    # also write LD as TSV for R (float32 text would be huge for 2000^2; use binary via npz + R reads via reticulate? Instead write .rds-like csv.gz)
    pd.DataFrame(R, index=snp_ids, columns=snp_ids).to_csv(OUT/f"pair_{a}_{b}_LD.csv.gz", float_format="%.6f")
    summary.append(dict(pair=f"{a}x{b}", n_common=len(common), n_maf_filtered=len(keep),
                        ld_min_eig=float(np.linalg.eigvalsh(R).min())))
    print("  LD min eigenvalue", summary[-1]["ld_min_eig"])
pd.DataFrame(summary).to_csv(OUT/"pair_summary_hcmonly.tsv", sep="\t", index=False)
print(pd.DataFrame(summary).to_string())
