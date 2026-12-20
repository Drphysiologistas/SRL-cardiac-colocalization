#!/usr/bin/env python3
"""Extract EUR dosages for chr16 SRL region from 1000G high-coverage GRCh38 VCF via remote tabix."""
import sys, zlib, hashlib, json
from pathlib import Path
import numpy as np, pandas as pd, requests
BASE = Path.home()/"workspace/research/srl-conjecture-protocol"
OUT = BASE/"data/susie_coloc"; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(BASE/"data/stronger_angle"))
from tabix_remote import fetch_range, parse_tbi, reg2bins
import requests
def query(url, chrom, beg, end):
    """Proper tabix query: respect linear-index min offset (helper merged bin0 span = whole file)."""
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
        if ce <= min_off: continue
        spans.append((max(cb >> 16, min_off >> 16), ce >> 16))
    spans.sort(); merged = []
    for s, e in spans:
        if merged and s <= merged[-1][1] + 65536: merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else: merged.append((s, e))
    print("tabix spans (MB):", [(round(s/1e6,2), round(e/1e6,2)) for s, e in merged], flush=True)
    lines = []
    for s, e in merged:
        data = fetch_range(url, s, e + 65536)
        parts = []; pos = 0
        while pos < len(data):
            d = zlib.decompressobj(31)
            try:
                parts.append(d.decompress(data[pos:pos+65536]))
            except Exception:
                break
            consumed = len(data[pos:pos+65536]) - len(d.unused_data)
            if consumed <= 0: break
            pos += consumed
        out = b"".join(parts)
        print("span decompressed MB:", round(len(out)/1e6,1), flush=True)
        for line in out.decode(errors="replace").splitlines():
            if line.startswith("#"): continue
            f = line.split("\t", 2)
            if len(f) < 2: continue
            try: p = int(f[1])
            except: continue
            if beg < p <= end: lines.append(line)
    # dedupe preserving order (chunks may overlap)
    seen = set(); uniq = []
    for l in lines:
        h = hash(l)
        if h not in seen: seen.add(h); uniq.append(l)
    return uniq, idx

URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz"
BEG, END = 3956753, 4456754  # helper keeps beg < POS <= END

# header: first bgzip blocks
data = fetch_range(URL, 0, 3_000_000)
out = b""; pos = 0
while pos < len(data):
    d = zlib.decompressobj(31)
    try:
        out += d.decompress(data[pos:pos+65536]); out += d.flush()
    except Exception:
        break
    consumed = len(data[pos:pos+65536]) - len(d.unused_data)
    if consumed <= 0: break
    pos += consumed
    if b"#CHROM" in out and out.count(b"\n") > 100:
        # ensure full header line present
        if out.rstrip().split(b"\n")[-1].startswith(b"#CHROM") or b"\nchr16\t" in out:
            break
header_lines = [l for l in out.decode(errors="replace").splitlines() if l.startswith("#")]
chrom_line = [l for l in header_lines if l.startswith("#CHROM")][0]
samples = chrom_line.split("\t")[9:]
print("VCF samples:", len(samples))
(OUT/"vcf_header.txt").write_text("\n".join(header_lines)+"\n")

panel = pd.read_csv(OUT/"integrated_call_samples_v3.20130502.ALL.panel", sep="\t")
eur = panel[panel.super_pop == "EUR"]["sample"].tolist()
eur_idx = [samples.index(s) for s in eur if s in samples]
print("EUR unrelated in VCF:", len(eur_idx), "of", len(eur))

lines, idx = query(URL, "chr16", BEG, END)
print("region VCF lines:", len(lines), flush=True)

# only variants at positions present in any of the 4 datasets (plus +-2bp for indel normalisation)
REG = BASE/"data/stronger_angle/regions"
need_pos = set()
for f in ["GCST90435257_chr16_3956754_4456754_harmonised.tsv", "GCST90691730_chr16_3956754_4456754_harmonised.tsv"]:
    g = pd.read_csv(REG/f, sep="\t", usecols=["base_pair_location"])
    need_pos |= set(g.base_pair_location.astype(int))
for f, t in [("QTD000260_cc_chr16_region.tsv", "16:4204634:4206727:clu_1869_-"),
             ("QTD000285_cc_chr16_region.tsv", "16:4204634:4206727:clu_1713_-")]:
    q = pd.read_csv(REG/f, sep="\t", usecols=["molecular_trait_id", "position"])
    need_pos |= set(q[q.molecular_trait_id == t].position.astype(int))
need_pos = {p + d for p in need_pos for d in (-2, -1, 0, 1, 2)}
print("needed positions (+-2bp):", len(need_pos), flush=True)

meta = []; dosages = []
for line in lines:
    head = line.split("\t", 9)
    if len(head) < 10: continue
    pos_ = int(head[1])
    if pos_ not in need_pos: continue
    chrom, vid, ref, alt_field = head[0], head[2], head[3], head[4]
    gts = head[9].split("\t")
    alts = alt_field.split(",")
    for ai, alt in enumerate(alts, start=1):
        c = str(ai)
        d = np.array([(gts[i][0] == c) + (gts[i][2] == c) if len(gts[i]) >= 3 and gts[i][0] != "." else np.nan
                      for i in eur_idx], dtype=np.float32)
        if np.nanmean(d) == 0:  # monomorphic in EUR
            continue
        meta.append(dict(pos=pos_, id=vid, ref=ref, alt=alt, alt_index=ai,
                         eur_af=float(np.nanmean(d)/2), eur_ac=float(np.nansum(d)),
                         n_missing=int(np.isnan(d).sum())))
        dosages.append(d)

meta_df = pd.DataFrame(meta)
D = np.vstack(dosages) if dosages else np.zeros((0, len(eur_idx)), dtype=np.float32)
print("EUR polymorphic variant-alleles:", len(meta_df), "dosage matrix", D.shape)
meta_df.to_csv(OUT/"ld_region_variants.tsv", sep="\t", index=False)
np.savez_compressed(OUT/"ld_eur_dosages.npz", dosages=D,
                    eur_samples=np.array([samples[i] for i in eur_idx]))
info = dict(url=URL, region=f"chr16:{BEG+1}-{END}", vcf_samples=len(samples),
            eur_unrelated=len(eur_idx), region_lines=len(lines),
            eur_polymorphic=len(meta_df))
(OUT/"ld_extraction_info.json").write_text(json.dumps(info, indent=2))
print(json.dumps(info, indent=2))
# index variant check
print(meta_df[meta_df.pos.between(4206700, 4206900)].to_string())
print(meta_df[meta_df.id.str.contains("rs58255304|rs9924822|rs889807", na=False)].to_string())
