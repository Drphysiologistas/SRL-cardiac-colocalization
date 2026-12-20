#!/usr/bin/env python3
"""GTEx v10 sQTL replication via eQTL Catalogue r8 (GTEx_v10, leafcutter).

Official GTEx v10 nominal all-associations are not in the adult-gtex GCS bucket
(sQTL-Tissue-Specific-All-SNP-Gene-Associations/ is an empty placeholder;
GTEx_Analysis_v10_sQTL.tar holds significant pairs) and Portal API v2
singleTissueSqtl returns significant pairs only (NES+p, no SE). The uniformly
reprocessed nominal stats are eQTL Catalogue r8: QTS000015=GTEx_v10, same
QTD ids, leafcutter, .cc.parquet (nominal stats for credible-set traits, the
r8 analogue of the r7 .cc.tsv.gz used for the v8 primary). Region extracted by
HTTP range requests + parquet row-group pruning; full files not downloaded.
Coloc identical to primary: +/-250 kb of 4,206,754, p1=p2=1e-4,
p12 in {1e-5,5e-6,1e-6}, W1 HCMonly 0.2^2 / pulse 0.15^2, W2 0.15^2.
Run with a python that has pyarrow+pandas+requests.
"""
import sys, json, hashlib, time
from pathlib import Path
import pandas as pd
import requests
import pyarrow.parquet as pq

BASE = Path.home() / "workspace/research/srl-conjecture-protocol"
HERE = Path(__file__).parent
sys.path.insert(0, str(BASE / "data/stronger_angle")); sys.path.insert(0, str(HERE))
from coloc_abf import coloc_abf
from range_file import RangeFile

CENTER, HALF = 4206754, 250000
REG_LO, REG_HI = 3956754, 4456754
manifest = []
def record(path, source, note=""):
    p = Path(path)
    manifest.append(dict(file=str(p.relative_to(BASE)), source=source,
                         bytes=p.stat().st_size,
                         sha256=hashlib.sha256(p.read_bytes()).hexdigest(), note=note))

S = requests.Session(); S.headers["User-Agent"] = "srl-protocol/1.0"

# --- source probes (documented in note) ---
probes = []
gcs = S.get("https://storage.googleapis.com/storage/v1/b/adult-gtex/o",
            params=dict(prefix="bulk-qtl/v10/single-tissue-cis-qtl/", maxResults=1000,
                        fields="items(name,size)"), timeout=60)
probes.append(dict(url=gcs.url, status=gcs.status_code,
                   items=[(i["name"], int(i["size"])) for i in gcs.json().get("items", [])]))
meta_url = ("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/"
            "master/data_tables/dataset_metadata_r8.tsv")
r = S.get(meta_url, timeout=60); r.raise_for_status()
(HERE / "dataset_metadata_r8.tsv").write_text(r.text)
record(HERE / "dataset_metadata_r8.tsv", meta_url, "r8 metadata; QTS000015=GTEx_v10 leafcutter")
meta = pd.read_csv(HERE / "dataset_metadata_r8.tsv", sep="\t", dtype=str)
print(meta[meta.dataset_id.isin(["QTD000260", "QTD000285", "QTD000145"])].to_string(index=False))
(HERE / "gtex_v10_source_probes.json").write_text(json.dumps(probes, indent=1))
record(HERE / "gtex_v10_source_probes.json", "GCS JSON API listing adult-gtex bulk-qtl/v10", "")

def extract_region(qtd):
    url = f"https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000015/{qtd}/{qtd}.cc.parquet"
    rf = RangeFile(url); pf = pq.ParquetFile(rf); md = pf.metadata
    # binary search row groups by chromosome (sorted lexicographically, then position)
    _cc={}
    def chroms(i):
        if i in _cc: return _cc[i]
        tab = pf.read_row_group(i, columns=["chromosome"])
        vals = tab.column(0).to_pylist()
        _cc[i]=(min(vals), max(vals)); print(qtd,"rg",i,_cc[i],"fetched",rf.bytes_fetched,flush=True)
        return _cc[i]
    lo, hi = 0, md.num_row_groups - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if chroms(mid)[1] < "16": lo = mid + 1
        else: hi = mid
    frames, used = [], []
    i = lo
    while i < md.num_row_groups:
        rg = md.row_group(i)
        pos_stats = None
        for j in range(rg.num_columns):
            c = rg.column(j)
            if c.path_in_schema == "position" and c.statistics:
                pos_stats = (c.statistics.min, c.statistics.max)
        if pos_stats and pos_stats[0] > REG_HI and used:
            break  # sorted by chromosome,position; region row group(s) already read,
            # next row group starts beyond region (chr17 start would reset position)
        if pos_stats and pos_stats[1] >= REG_LO and pos_stats[0] <= REG_HI and chroms(i)[1] >= "16" and chroms(i)[0] <= "16":
            tab = pf.read_row_group(i).to_pandas()
            tab = tab[(tab.chromosome.astype(str) == "16") &
                      (tab.position >= REG_LO) & (tab.position <= REG_HI)]
            if len(tab): frames.append(tab); used.append(i)
        i += 1
    df = pd.concat(frames, ignore_index=True).sort_values(["position", "molecular_trait_id"])
    info = dict(url=url, file_bytes=rf.size, rows_total=md.num_rows,
                row_groups_total=md.num_row_groups, row_groups_used=used,
                bytes_fetched=rf.bytes_fetched, http_requests=rf.requests,
                region_rows=len(df))
    print(qtd, info)
    return df, info

GWAS = [("HCMonly_GCST90435254", BASE / "data/editorial_fixes/GCST90435254_chr16_3956754_4456754_harmonised.tsv", 0.2**2),
        ("pulse_GCST90691730", BASE / "data/stronger_angle/regions/GCST90691730_chr16_3956754_4456754_harmonised.tsv", 0.15**2)]
def load_gwas(path):
    g = pd.read_csv(path, sep="\t", dtype=str)
    for c in ["base_pair_location", "beta", "standard_error", "p_value"]:
        g[c] = pd.to_numeric(g[c], errors="coerce")
    return g.dropna(subset=["beta", "standard_error"])

def merged(g, q):
    gw = g[(g.base_pair_location >= CENTER-HALF) & (g.base_pair_location <= CENTER+HALF)]
    qw = q[(q.position >= CENTER-HALF) & (q.position <= CENTER+HALF)]
    m = gw.merge(qw, left_on="base_pair_location", right_on="position", suffixes=("_g", "_q"))
    rows, n_mis = [], 0
    for r in m.itertuples(index=False):
        d = r._asdict()
        ea, oa = str(d["effect_allele"]).upper(), str(d["other_allele"]).upper()
        ref, alt = str(d["ref"]).upper(), str(d["alt"]).upper()
        if ea == alt and oa == ref: beta = d["beta_g"]
        elif ea == ref and oa == alt: beta = -d["beta_g"]
        else: n_mis += 1; continue
        if any(pd.isna(x) for x in [beta, d["standard_error"], d["beta_q"], d["se"]]) or d["standard_error"] <= 0 or d["se"] <= 0:
            continue
        rows.append(dict(pos=int(d["base_pair_location"]), ref=ref, alt=alt,
                         beta_gwas_alt=beta, se_gwas=d["standard_error"],
                         beta_qtl_alt=d["beta_q"], se_qtl=d["se"]))
    df = pd.DataFrame(rows).drop_duplicates(["pos", "ref", "alt"])
    return df, dict(n_gwas_window=len(gw), n_qtl_window=len(qw),
                    n_position_matches=len(m), n_allele_mismatch=n_mis, n_intersection=len(df))

rows, effects, extract_info = [], [], {}
TISSUES = [("Heart_Left_Ventricle", "QTD000260", 449, 382), ("Muscle_Skeletal", "QTD000285", 816, 702)]
for tissue, qtd, n_v10, n_v8 in TISSUES:
    out = HERE / f"{qtd}_r8_GTExv10_cc_chr16_region.tsv"
    if out.exists():
        df = pd.read_csv(out, sep="\t")
        prev = json.loads((HERE / "extract_info.json").read_text()) if (HERE / "extract_info.json").exists() else {}
        info = prev.get(qtd, dict(url=f"https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000015/{qtd}/{qtd}.cc.parquet",
                    file_bytes=None, bytes_fetched=None, region_rows=len(df), cached=True))
        print(tissue, "using cached extract", len(df), flush=True)
    else:
        df, info = extract_region(qtd)
        df.to_csv(out, sep="\t", index=False)
    extract_info[qtd] = info
    record(out, info["url"], f"range-extracted chr16:{REG_LO}-{REG_HI}; fetched {info['bytes_fetched']} of {info['file_bytes']} bytes")
    junc = df[df.molecular_trait_id.str.startswith("16:4204634:4206727:")].copy()
    print(tissue, "junction traits", junc.molecular_trait_id.unique(), "rows", len(junc),
          "genes", junc.gene_id.unique(), "minp", junc.pvalue.min())
    for rsid, pos in [("rs58255304", 4206754), ("rs9924822", 4207285), ("rs889807", 4208172)]:
        hit = junc[junc.position == pos]
        if len(hit):
            r = hit.iloc[0]
            effects.append(dict(source=f"GTEx_v10_r8_{tissue}", variant=rsid, pos=pos,
                                ref=r.ref, alt=r.alt, beta_alt=float(r.beta), se=float(r.se),
                                p=float(r.pvalue), maf=float(r.maf), rsid_in_file=r.rsid, status="present"))
        else:
            effects.append(dict(source=f"GTEx_v10_r8_{tissue}", variant=rsid, pos=pos, status="absent"))
    # v8 comparator, same pipeline
    v8 = pd.read_csv(BASE / f"data/stronger_angle/regions/{qtd}_cc_chr16_region.tsv", sep="\t")
    v8j = v8[v8.molecular_trait_id.str.startswith("16:4204634:4206727:")].copy()
    for rsid, pos in [("rs58255304", 4206754), ("rs9924822", 4207285), ("rs889807", 4208172)]:
        hit = v8j[v8j.position == pos]
        if len(hit):
            r = hit.iloc[0]
            effects.append(dict(source=f"GTEx_v8_r7_{tissue}", variant=rsid, pos=pos,
                                ref=r.ref, alt=r.alt, beta_alt=float(r.beta), se=float(r.se),
                                p=float(r.pvalue), maf=float(r.maf), rsid_in_file=r.rsid, status="present"))
    for release, q, n in [("v10_r8", junc, n_v10), ("v8_r7", v8j, n_v8)]:
        q = q.drop_duplicates(["position", "ref", "alt"])
        for gname, gpath, W1 in GWAS:
            m, acct = merged(load_gwas(gpath), q)
            for p12 in [1e-5, 5e-6, 1e-6]:
                r = coloc_abf(m.beta_gwas_alt.tolist(), m.se_gwas.tolist(),
                              m.beta_qtl_alt.tolist(), m.se_qtl.tolist(),
                              p1=1e-4, p2=1e-4, p12=p12, W1=W1, W2=0.15**2)
                rows.append(dict(release=release, tissue=tissue, qtd=qtd, sample_size=n,
                                 junction=";".join(sorted(q.molecular_trait_id.unique())),
                                 gwas=gname, p12=p12, n_variants=len(m),
                                 PP_H0=r["PP.H0"], PP_H1=r["PP.H1"], PP_H2=r["PP.H2"],
                                 PP_H3=r["PP.H3"], PP_H4=r["PP.H4"],
                                 verdict="shared" if r["PP.H4"] >= 0.8 else ("distinct" if r["PP.H3"] >= 0.8 else "inconclusive"),
                                 **acct))

# official GTEx v10 significant pairs (existing probe) for the junction
for tissue, _q, _n, _n8 in TISSUES:
    probe = json.loads((BASE / f"data/stronger_angle/gtex_gtex_v10_singleTissueSqtl_{tissue}.json").read_text())
    for rsid, pos in [("rs58255304", 4206754), ("rs9924822", 4207285), ("rs889807", 4208172)]:
        hit = [x for x in probe if x.get("pos") == pos and str(x.get("phenotypeId", "")).startswith("chr16:4204634:4206727:")]
        if hit:
            x = hit[0]
            effects.append(dict(source=f"GTEx_v10_portal_signif_{tissue}", variant=rsid, pos=pos,
                                ref=x["variantId"].split("_")[2], alt=x["variantId"].split("_")[3],
                                beta_alt=x["nes"], se=None, p=x["pValue"], status="present_signif_only_NES"))
        else:
            effects.append(dict(source=f"GTEx_v10_portal_signif_{tissue}", variant=rsid, pos=pos,
                                status="absent_from_significant_pairs"))

res = pd.DataFrame(rows); eff = pd.DataFrame(effects)
res.to_csv(BASE / "results/tables/gtex_v10_coloc.tsv", sep="\t", index=False)
eff.to_csv(BASE / "results/tables/gtex_v10_junction_effects.tsv", sep="\t", index=False)
(HERE / "extract_info.json").write_text(json.dumps(extract_info, indent=1))
record(BASE / "results/tables/gtex_v10_coloc.tsv", "this script", "v10 r8 vs v8 r7, HCMonly/pulse, p12 grid")
record(BASE / "results/tables/gtex_v10_junction_effects.tsv", "r8 extract + r7 region + portal signif probe", "")
record(HERE / "extract_info.json", "this script", "")
pd.DataFrame(manifest).to_csv(HERE / "manifest_gtexv10.tsv", sep="\t", index=False)
print(res.to_string(index=False)); print(eff.to_string(index=False))
