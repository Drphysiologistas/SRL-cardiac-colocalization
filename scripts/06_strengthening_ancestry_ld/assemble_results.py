#!/usr/bin/env python3
"""Assemble results/tables/ancestry_ld_susie_coloc.tsv (AFR/EAS/SAS runs plus
EUR reference rows from the existing EUR tables) and the manifest with
URLs/checksums for data/strengthening/ancestry_ld/."""
import hashlib, json
from pathlib import Path
import numpy as np, pandas as pd

BASE = Path.home() / "workspace/research/srl-conjecture-protocol"
OUT = BASE / "data/strengthening/ancestry_ld"
TAB = BASE / "results/tables"; TAB.mkdir(parents=True, exist_ok=True)

summary = pd.read_csv(OUT / "pair_summary_ancestry.tsv", sep="\t")
raw = pd.read_csv(OUT / "susie_coloc_ancestry_raw.tsv", sep="\t")
raw = raw.merge(summary[["pair", "ancestry", "n_samples", "n_variants",
                         "n_variants_eur_pair", "n_dropped",
                         "n_dropped_monomorphic"]],
                on=["pair", "ancestry"], how="left")
raw["source"] = "this_run"

# EUR reference rows (existing analysis, same settings)
eur = []
hc = pd.read_csv(TAB / "susie_coloc_hcmonly.tsv", sep="\t")
eur.append(hc[hc.pair == "HCMonlyxLV"].assign(ancestry="EUR"))
hp = pd.read_csv(TAB / "susie_coloc_hcm_pulse.tsv", sep="\t")
eur.append(hp[hp.pair.isin(["pulsexLV", "pulsexmuscle"])].assign(ancestry="EUR"))
eur = pd.concat(eur, ignore_index=True)
eur["n_samples"] = 503
eur["n_variants"] = eur["nsnps"]
eur["n_variants_eur_pair"] = eur["nsnps"]
eur["n_dropped"] = 0
eur["n_dropped_monomorphic"] = 0
eur["source"] = "existing_eur_analysis"
raw = pd.concat([eur, raw], ignore_index=True)

def verdict(r):
    if pd.isna(r.get("PP.H4.abf")):
        return "not_estimable_susie_fit_failed"
    if r["PP.H4.abf"] >= 0.80:
        return "shared_PP.H4>=0.80"
    if pd.notna(r.get("PP.H3.abf")) and r["PP.H3.abf"] >= 0.80:
        return "distinct_PP.H3>=0.80"
    return "inconclusive"

raw["verdict"] = raw.apply(verdict, axis=1)
raw["is_primary_cs_pair"] = (raw.idx1 == 1) & (raw.idx2 == 1)
raw["is_max_pp_h4"] = False
for _, grp in raw.groupby(["pair", "ancestry", "p12"]):
    if grp["PP.H4.abf"].notna().any():
        raw.loc[grp["PP.H4.abf"].idxmax(), "is_max_pp_h4"] = True

cols = ["pair", "ancestry", "n_samples", "n_variants", "n_variants_eur_pair",
        "n_dropped", "n_dropped_monomorphic", "p12", "idx1", "idx2",
        "hit1", "hit2", "is_primary_cs_pair", "is_max_pp_h4",
        "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf",
        "verdict", "source"]
raw = raw[cols].rename(columns={"PP.H0.abf": "PP.H0", "PP.H1.abf": "PP.H1",
                                "PP.H2.abf": "PP.H2", "PP.H3.abf": "PP.H3",
                                "PP.H4.abf": "PP.H4"})
order = {"EUR": 0, "AFR": 1, "EAS": 2, "SAS": 3}
raw["_a"] = raw.ancestry.map(order)
raw = raw.sort_values(["pair", "_a", "p12", "idx1", "idx2"],
                      ascending=[True, True, False, True, True]).drop(columns="_a")
raw.to_csv(TAB / "ancestry_ld_susie_coloc.tsv", sep="\t", index=False)
print(raw[raw.is_primary_cs_pair][
    ["pair", "ancestry", "n_samples", "n_variants", "p12", "PP.H3", "PP.H4", "verdict"]
].to_string(index=False))
print("\nmax PP.H4 rows where primary != max:")
m = raw[raw.is_max_pp_h4 & ~raw.is_primary_cs_pair]
print(m[["pair", "ancestry", "p12", "idx1", "idx2", "hit1", "hit2", "PP.H3", "PP.H4"]]
      .to_string(index=False) if len(m) else "none")

# ---- manifest: every file in OUT with sha256, plus source URLs ----
def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

info = json.loads((OUT / "extraction_info.json").read_text())
rows = [dict(file="SOURCE_VCF_URL", bytes="", sha256="", note=info["url"]),
        dict(file="SOURCE_TBI_URL", bytes="", sha256="", note=info["tbi_url"]),
        dict(file=info["panel"], bytes="", sha256=info["panel_sha256"],
             note="phase-3 panel; super_pop AFR/EAS/SAS/EUR unrelated samples")]
for k, v in info["pair_files"].items():
    rows.append(dict(file=v, bytes="", sha256=info["pair_file_sha256"][k],
                     note=f"existing EUR pair file ({k}); variant set + summary stats source"))
rows.append(dict(file="results/tables/ancestry_ld_susie_coloc.tsv",
                 bytes=(TAB / "ancestry_ld_susie_coloc.tsv").stat().st_size,
                 sha256=sha256(TAB / "ancestry_ld_susie_coloc.tsv"),
                 note="assembled results table (AFR/EAS/SAS this run + EUR reference rows)"))
note = BASE / "results/ancestry_ld_sensitivity_2026-12-19.md"
if note.exists():
    rows.append(dict(file="results/ancestry_ld_sensitivity_2026-12-19.md",
                     bytes=note.stat().st_size, sha256=sha256(note),
                     note="interpretation note"))
for p in sorted(OUT.iterdir()):
    if p.name == "manifest.tsv" or not p.is_file():
        continue
    rows.append(dict(file=f"data/strengthening/ancestry_ld/{p.name}",
                     bytes=p.stat().st_size, sha256=sha256(p), note=""))
pd.DataFrame(rows).to_csv(OUT / "manifest.tsv", sep="\t", index=False)
print("\nmanifest rows:", len(rows))
