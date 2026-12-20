#!/usr/bin/env python3
"""Negative controls with gene symbols (2026-12-19).

Selection rule (identical to data/primary_traits/analyze_primary.py section 5,
extended to tibial artery): in each tissue's eQTL Catalogue r7 (GTEx v8)
leafcutter .cc region file (chr16:3,956,754-4,456,754), drop SRL
(ENSG00000185739), keep variants within +/-250 kb of SRL centre 4,206,754,
rank molecular traits by minimum p-value in that window, take top 3 per tissue.
Coloc: coloc.abf vs HCM-only GCST90435254 (W1=0.2^2) and pulse GCST90691730
(W1=0.15^2), W2=0.15^2, p1=p2=1e-4, p12 in {1e-5,5e-6,1e-6}, same +/-250 kb
window and allele-harmonised variant intersection as analyze_primary.merged().
Gene symbols: Ensembl REST lookup/id + overlap/region junction check.
"""
import sys, json, hashlib, time
from pathlib import Path
import pandas as pd
import requests

BASE = Path.home() / "workspace/research/srl-conjecture-protocol"
sys.path.insert(0, str(BASE / "data/stronger_angle"))
from coloc_abf import coloc_abf
from tabix_remote import query

OUT = BASE / "data/strengthening/negcontrols_gtexv10"
OUT.mkdir(parents=True, exist_ok=True)
CENTER, HALF = 4206754, 250000
SRL = "ENSG00000185739"
manifest = []

def record(path, source, note=""):
    p = Path(path)
    h = hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else ""
    manifest.append(dict(file=str(p.relative_to(BASE)) if str(p).startswith(str(BASE)) else str(p),
                         source=source, bytes=p.stat().st_size if p.exists() else 0,
                         sha256=h, note=note))

# --- artery full cc region (existing QTD000145 file holds only SRL junction) ---
art_path = OUT / "QTD000145_cc_chr16_region.tsv"
if not art_path.exists():
    url = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000145/QTD000145.cc.tsv.gz"
    lines, idx = query(url, "16", 3956754, 4456754)
    header = open(BASE / "data/stronger_angle/regions/QTD000260_cc_chr16_region.tsv").readline().strip().split("\t")
    recs = [l.split("\t") for l in lines if len(l.split("\t")) == len(header)]
    pd.DataFrame(recs, columns=header).to_csv(art_path, sep="\t", index=False)
    print("artery region lines", len(lines), "kept", len(recs))
record(art_path, "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000145/QTD000145.cc.tsv.gz (tabix region chr16:3956754-4456754)")

TISSUES = [("Heart_Left_Ventricle", "QTD000260", BASE / "data/stronger_angle/regions/QTD000260_cc_chr16_region.tsv"),
           ("Muscle_Skeletal", "QTD000285", BASE / "data/stronger_angle/regions/QTD000285_cc_chr16_region.tsv"),
           ("Artery_Tibial", "QTD000145", art_path)]
GWAS = [("HCMonly_GCST90435254", BASE / "data/editorial_fixes/GCST90435254_chr16_3956754_4456754_harmonised.tsv", 0.2**2),
        ("pulse_GCST90691730", BASE / "data/stronger_angle/regions/GCST90691730_chr16_3956754_4456754_harmonised.tsv", 0.15**2)]

def load_gwas(path):
    g = pd.read_csv(path, sep="\t", dtype=str)
    for c in ["base_pair_location", "beta", "standard_error", "p_value"]:
        g[c] = pd.to_numeric(g[c], errors="coerce")
    return g.dropna(subset=["beta", "standard_error"])

def merged(g, q):
    """Exact intersection of analyze_primary.merged(), with accounting."""
    gw = g[(g.base_pair_location >= CENTER-HALF) & (g.base_pair_location <= CENTER+HALF)]
    qw = q[(q.position >= CENTER-HALF) & (q.position <= CENTER+HALF)]
    m = gw.merge(qw, left_on="base_pair_location", right_on="position", suffixes=("_g", "_q"))
    rows, n_mismatch, n_bad = [], 0, 0
    for r in m.itertuples(index=False):
        d = r._asdict()
        ea, oa = str(d["effect_allele"]).upper(), str(d["other_allele"]).upper()
        ref, alt = str(d["ref"]).upper(), str(d["alt"]).upper()
        if ea == alt and oa == ref: beta = d["beta_g"]
        elif ea == ref and oa == alt: beta = -d["beta_g"]
        else: n_mismatch += 1; continue
        if any(pd.isna(x) for x in [beta, d["standard_error"], d["beta_q"], d["se"]]) or d["standard_error"] <= 0 or d["se"] <= 0:
            n_bad += 1; continue
        rows.append(dict(pos=int(d["base_pair_location"]), ref=ref, alt=alt,
                         beta_gwas_alt=beta, se_gwas=d["standard_error"],
                         beta_qtl_alt=d["beta_q"], se_qtl=d["se"]))
    df = pd.DataFrame(rows).drop_duplicates(["pos", "ref", "alt"]) if rows else pd.DataFrame(rows)
    acct = dict(n_gwas_window=len(gw), n_qtl_window=len(qw), n_position_matches=len(m),
                n_allele_mismatch=n_mismatch, n_bad_se=n_bad, n_intersection=len(df))
    return df, acct

# --- Ensembl annotation ---
S = requests.Session(); S.headers.update({"User-Agent": "srl-protocol/1.0", "Content-Type": "application/json"})
def ensembl_lookup(gene_id):
    url = f"https://rest.ensembl.org/lookup/id/{gene_id}?content-type=application/json"
    r = S.get(url, timeout=60); r.raise_for_status()
    return url, r.json()

def ensembl_overlap(start, end):
    url = f"https://rest.ensembl.org/overlap/region/human/16:{start}-{end}?feature=gene;content-type=application/json"
    r = S.get(url, timeout=60); r.raise_for_status()
    return url, r.json()

rows, annot = [], {}
for tissue, qtd, path in TISSUES:
    df = pd.read_csv(path, sep="\t")
    for c in ["position", "beta", "se", "pvalue"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    cand = df[(df.gene_id != SRL) & (df.position >= CENTER-HALF) & (df.position <= CENTER+HALF)]
    ranked = cand.groupby(["molecular_trait_id", "gene_id"]).pvalue.min().sort_values()
    print(tissue, qtd, "candidate traits", len(ranked))
    print(ranked.head(5).to_string())
    for rank, ((trait, gene), minp) in enumerate(list(ranked.head(3).items()), 1):
        if gene not in annot:
            url, j = ensembl_lookup(gene)
            annot[gene] = dict(url=url, display_name=j.get("display_name"), biotype=j.get("biotype"),
                               start=j.get("start"), end=j.get("end"), strand=j.get("strand"),
                               assembly=j.get("assembly_name"), description=j.get("description"))
            time.sleep(0.2)
        parts = trait.split(":")  # 16:start:end:clu_N_strand
        jstart, jend = int(parts[1]), int(parts[2])
        ourl, ov = ensembl_overlap(jstart, jend)
        ov_genes = sorted({o.get("external_name") or o.get("id") for o in ov})
        q = df[df.molecular_trait_id == trait].copy()
        q = q.drop_duplicates(["position", "ref", "alt"])
        lead = q.loc[q.pvalue.idxmin()]
        for gname, gpath, W1 in GWAS:
            m, acct = merged(load_gwas(gpath), q)
            for p12 in [1e-5, 5e-6, 1e-6]:
                r = coloc_abf(m.beta_gwas_alt.tolist(), m.se_gwas.tolist(),
                              m.beta_qtl_alt.tolist(), m.se_qtl.tolist(),
                              p1=1e-4, p2=1e-4, p12=p12, W1=W1, W2=0.15**2)
                rows.append(dict(
                    tissue=tissue, qtd=qtd, rank_in_tissue=rank, junction=trait,
                    junction_start=jstart, junction_end=jend,
                    gene_id=gene, gene_symbol=annot[gene]["display_name"],
                    gene_biotype=annot[gene]["biotype"],
                    ensembl_overlap_genes=";".join(ov_genes),
                    min_p=float(minp), lead_pos=int(lead.position), lead_rsid=lead.rsid,
                    gwas=gname, p12=p12, n_variants=len(m),
                    PP_H0=r["PP.H0"], PP_H1=r["PP.H1"], PP_H2=r["PP.H2"],
                    PP_H3=r["PP.H3"], PP_H4=r["PP.H4"],
                    verdict="shared" if r["PP.H4"] >= 0.8 else ("distinct" if r["PP.H3"] >= 0.8 else "inconclusive"),
                    **acct))
        print(tissue, rank, trait, gene, annot[gene]["display_name"], "minp", minp, "overlap", ov_genes)

res = pd.DataFrame(rows)
out_tsv = BASE / "results/tables/negative_controls_gene_symbols.tsv"
res.to_csv(out_tsv, sep="\t", index=False)
(OUT / "ensembl_gene_annotation.json").write_text(json.dumps(annot, indent=1))
record(out_tsv, "this script", "top-3 non-SRL leafcutter cc traits/tissue x HCMonly/pulse x p12 grid")
record(OUT / "ensembl_gene_annotation.json", "Ensembl REST lookup/id", "")
pd.DataFrame(manifest).to_csv(OUT / "manifest_negcontrols.tsv", sep="\t", index=False)
print(res[["tissue","rank_in_tissue","junction","gene_symbol","gene_id","min_p","gwas","p12","n_variants","PP_H3","PP_H4","verdict"]].to_string(index=False))
print("max PP.H4", res.PP_H4.max())
