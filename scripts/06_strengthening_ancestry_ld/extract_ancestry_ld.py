#!/usr/bin/env python3
"""Extract AFR/EAS/SAS (and EUR, for validation) dosages for the exact variant
sets of the existing EUR SuSiE-coloc pair files, from the same 1000G
high-coverage GRCh38 chr16 VCF used by data/susie_coloc/extract_ld.py.

Region chr16:3,956,754-4,456,754. Samples: phase-3 panel
integrated_call_samples_v3.20130502.ALL.panel, super_pop in {AFR,EAS,SAS,EUR}
(unrelated 2,504 subset of the 3,202-sample VCF), as for EUR (n=503).

Unlike the EUR extraction, variant-alleles monomorphic in an ancestry are
RETAINED here (dosage all-0 / all-2) so that per-ancestry MAF>=0.01 pruning
is documented downstream rather than silently applied at extraction.

Outputs (this directory):
  union_variants.tsv          union of pair-file variants (snp,pos,ref,alt,rsid, in_<pair>)
  dosages_<ANC>.npz           dosages (n_union x n_samples, ALT-allele count), samples
  variant_af_by_ancestry.tsv  per-variant AF/AC/missing/MAF per ancestry
  index_proxy_r2.tsv          r2 (and r) index vs rs9924822 / rs889807 per ancestry
  extraction_info.json        URLs, region, sample counts, checksums of inputs
"""
import sys, zlib, hashlib, json
from pathlib import Path
import numpy as np, pandas as pd, requests

BASE = Path.home() / "workspace/research/srl-conjecture-protocol"
OUT = BASE / "data/strengthening/ancestry_ld"; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(BASE / "data/stronger_angle"))
from tabix_remote import fetch_range, parse_tbi, reg2bins

URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
       "1000G_2504_high_coverage/working/20201028_3202_phased/"
       "CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz")
BEG, END = 3956753, 4456754  # query keeps BEG < POS <= END, i.e. 3,956,754-4,456,754
ANCESTRIES = ["AFR", "EAS", "SAS", "EUR"]  # EUR re-extracted only as a validation control

PAIR_FILES = {
    "HCMonlyxLV": BASE / "data/editorial_fixes/pair_HCMonly_LV_HCMonly.tsv",
    "pulsexLV": BASE / "data/susie_coloc/pair_pulse_LV_pulse.tsv",
    "pulsexmuscle": BASE / "data/susie_coloc/pair_pulse_muscle_pulse.tsv",
}
INDEX = {"rs58255304": "4206754_TC_T", "rs9924822": "4207285_T_C", "rs889807": "4208172_T_C"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def query(url, chrom, beg, end):
    """Tabix query respecting linear-index min offset (copied from
    data/susie_coloc/extract_ld.py, which fixed the helper's whole-file span)."""
    S = requests.Session(); S.headers.update({"User-Agent": "srl-protocol/1.0"})
    tbi = S.get(url + ".tbi", timeout=120); tbi.raise_for_status()
    idx = parse_tbi(tbi.content)
    key = next(c for c in [chrom, f"chr{chrom}", str(chrom)] if c in idx["refs"])
    bins, ioff = idx["refs"][key]
    chunks = []
    for b in reg2bins(beg, end):
        chunks += bins.get(b, [])
    min_off = ioff[beg >> 14] if (beg >> 14) < len(ioff) else 0
    spans = []
    for cb, ce in chunks:
        if ce <= min_off:
            continue
        spans.append((max(cb >> 16, min_off >> 16), ce >> 16))
    spans.sort(); merged = []
    for s, e in spans:
        if merged and s <= merged[-1][1] + 65536:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    print("tabix spans (MB):", [(round(s / 1e6, 2), round(e / 1e6, 2)) for s, e in merged], flush=True)
    lines = []
    for s, e in merged:
        data = fetch_range(url, s, e + 65536)
        parts = []; pos = 0
        while pos < len(data):
            d = zlib.decompressobj(31)
            try:
                parts.append(d.decompress(data[pos:pos + 65536]))
            except Exception:
                break
            consumed = len(data[pos:pos + 65536]) - len(d.unused_data)
            if consumed <= 0:
                break
            pos += consumed
        out = b"".join(parts)
        print("span decompressed MB:", round(len(out) / 1e6, 1), flush=True)
        for line in out.decode(errors="replace").splitlines():
            if line.startswith("#"):
                continue
            f = line.split("\t", 2)
            if len(f) < 2:
                continue
            try:
                p = int(f[1])
            except ValueError:
                continue
            if beg < p <= end:
                lines.append(line)
    seen = set(); uniq = []
    for l in lines:
        h = hash(l)
        if h not in seen:
            seen.add(h); uniq.append(l)
    return uniq


def main():
    # ---- union of existing pair-file variant sets (EUR MAF>=0.01 sets) ----
    union = {}
    for pair, path in PAIR_FILES.items():
        d = pd.read_csv(path, sep="\t", dtype={"snp": str, "ref": str, "alt": str, "rsid": str})
        print(pair, "pair variants:", len(d))
        for r in d.itertuples(index=False):
            u = union.setdefault(r.snp, dict(snp=r.snp, pos=int(r.pos), ref=r.ref, alt=r.alt,
                                             rsid=r.rsid, eur_ld_af=float(r.ld_af)))
            u[f"in_{pair}"] = True
    union_df = pd.DataFrame(union.values()).sort_values(["pos", "snp"]).reset_index(drop=True)
    for pair in PAIR_FILES:
        union_df[f"in_{pair}"] = union_df[f"in_{pair}"].fillna(False).astype(bool)
    print("union variants:", len(union_df))
    union_df.to_csv(OUT / "union_variants.tsv", sep="\t", index=False)
    want = {(int(r.pos), r.ref, r.alt): r.snp for r in union_df.itertuples(index=False)}
    assert len(want) == len(union_df), "duplicate (pos,ref,alt) in union"
    want_pos = set(union_df.pos)

    # ---- VCF header / samples ----
    data = fetch_range(URL, 0, 3_000_000)
    out = b""; pos = 0
    while pos < len(data):
        d = zlib.decompressobj(31)
        try:
            out += d.decompress(data[pos:pos + 65536]); out += d.flush()
        except Exception:
            break
        consumed = len(data[pos:pos + 65536]) - len(d.unused_data)
        if consumed <= 0:
            break
        pos += consumed
        if b"#CHROM" in out and out.count(b"\n") > 100:
            if out.rstrip().split(b"\n")[-1].startswith(b"#CHROM") or b"\nchr16\t" in out:
                break
    header_lines = [l for l in out.decode(errors="replace").splitlines() if l.startswith("#")]
    chrom_line = [l for l in header_lines if l.startswith("#CHROM")][0]
    samples = chrom_line.split("\t")[9:]
    print("VCF samples:", len(samples))
    (OUT / "vcf_header.txt").write_text("\n".join(header_lines) + "\n")

    panel_path = BASE / "data/susie_coloc/integrated_call_samples_v3.20130502.ALL.panel"
    panel = pd.read_csv(panel_path, sep="\t")
    sample_idx, sample_names = {}, {}
    for anc in ANCESTRIES:
        names = panel[panel.super_pop == anc]["sample"].tolist()
        idx = [samples.index(s) for s in names if s in samples]
        assert len(idx) == len(names), f"{anc}: {len(idx)}/{len(names)} panel samples in VCF"
        sample_idx[anc] = idx
        sample_names[anc] = [samples[i] for i in idx]
        print(anc, "unrelated samples:", len(idx))

    # ---- region lines, exact (pos,ref,alt) match to union variants ----
    lines = query(URL, "chr16", BEG, END)
    print("region VCF lines:", len(lines), flush=True)
    dos = {anc: {} for anc in ANCESTRIES}   # snp -> dosage vector
    vcf_id = {}
    for line in lines:
        head = line.split("\t", 9)
        if len(head) < 10:
            continue
        pos_ = int(head[1])
        if pos_ not in want_pos:
            continue
        vid, ref, alt_field = head[2], head[3], head[4]
        alts = alt_field.split(",")
        gts = None
        for ai, alt in enumerate(alts, start=1):
            snp = want.get((pos_, ref, alt))
            if snp is None:
                continue
            if snp in dos["EUR"]:
                raise RuntimeError(f"duplicate VCF record for {snp}")
            if gts is None:
                gts = head[9].split("\t")
            c = str(ai)
            for anc in ANCESTRIES:
                dos[anc][snp] = np.array(
                    [(gts[i][0] == c) + (gts[i][2] == c)
                     if len(gts[i]) >= 3 and gts[i][0] != "." else np.nan
                     for i in sample_idx[anc]], dtype=np.float32)
            vcf_id[snp] = vid
    missing = [s for s in union_df.snp if s not in dos["EUR"]]
    print("union variants matched in VCF:", len(union_df) - len(missing), "/", len(union_df),
          "missing:", missing[:10])
    assert not missing, f"pair-file variants absent from VCF: {missing[:10]}"

    # ---- save dosages + AF table, in union_variants order ----
    af = union_df[["snp", "pos", "ref", "alt", "rsid"]].copy()
    af["vcf_id"] = [vcf_id[s] for s in af.snp]
    matrices = {}
    for anc in ANCESTRIES:
        D = np.vstack([dos[anc][s] for s in union_df.snp])
        matrices[anc] = D
        np.savez_compressed(OUT / f"dosages_{anc}.npz", dosages=D,
                            samples=np.array(sample_names[anc]), snp=np.array(union_df.snp))
        af[f"{anc}_af"] = np.nanmean(D, axis=1) / 2
        af[f"{anc}_ac"] = np.nansum(D, axis=1)
        af[f"{anc}_n_missing"] = np.isnan(D).sum(axis=1)
        af[f"{anc}_maf"] = np.minimum(af[f"{anc}_af"], 1 - af[f"{anc}_af"])
        print(anc, "dosages", D.shape, "monomorphic:", int((af[f"{anc}_maf"] == 0).sum()),
              "MAF<0.01:", int((af[f"{anc}_maf"] < 0.01).sum()))
    af.to_csv(OUT / "variant_af_by_ancestry.tsv", sep="\t", index=False)

    # EUR validation vs pair-file ld_af
    eur_check = np.abs(af["EUR_af"].values - union_df["eur_ld_af"].values)
    print("EUR AF vs pair-file ld_af: max abs diff", eur_check.max())

    # ---- index-proxy r2 per ancestry (pairwise-complete dosages) ----
    pos_of = {s: i for i, s in enumerate(union_df.snp)}
    rows = []
    for anc in ANCESTRIES:
        D = matrices[anc].astype(np.float64)
        for proxy in ["rs9924822", "rs889807"]:
            x = D[pos_of[INDEX["rs58255304"]]]; y = D[pos_of[INDEX[proxy]]]
            ok = ~np.isnan(x) & ~np.isnan(y)
            r = float(np.corrcoef(x[ok], y[ok])[0, 1]) if x[ok].std() > 0 and y[ok].std() > 0 else np.nan
            rows.append(dict(ancestry=anc, n_samples=int(ok.sum()),
                             variant1="rs58255304", variant2=proxy,
                             af1=float(np.nanmean(x) / 2), af2=float(np.nanmean(y) / 2),
                             r=r, r2=r * r))
    r2 = pd.DataFrame(rows)
    r2.to_csv(OUT / "index_proxy_r2.tsv", sep="\t", index=False)
    print(r2.to_string(index=False))
    print(af[af.snp.isin(INDEX.values())][["snp", "rsid"] +
          [f"{a}_af" for a in ANCESTRIES]].to_string(index=False))

    info = dict(
        url=URL, tbi_url=URL + ".tbi", region=f"chr16:{BEG + 1}-{END}",
        vcf_samples=len(samples), region_lines=len(lines),
        panel=str(panel_path.relative_to(BASE)), panel_sha256=sha256(panel_path),
        n_samples={anc: len(sample_idx[anc]) for anc in ANCESTRIES},
        pair_files={k: str(v.relative_to(BASE)) for k, v in PAIR_FILES.items()},
        pair_file_sha256={k: sha256(v) for k, v in PAIR_FILES.items()},
        union_variants=len(union_df),
        eur_af_max_abs_diff_vs_pair_ld_af=float(eur_check.max()),
    )
    (OUT / "extraction_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
