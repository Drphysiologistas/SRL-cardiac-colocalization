#!/usr/bin/env python3
# WARNING (2026-12-19 final audit): this script rebuilds the package from the
# pre-audit sources and would OVERWRITE the final-audit fixes. Do not rerun it.
# Figures: make_figures.py (redrawn). Text/tables/refs fixes are in the package
# files themselves; see manuscript/final_audit_fixes_2026-12-19.md.
"""Build EJHG submission package: figures 300dpi, title page, highlights, tables xlsx, ZIP."""
import csv, hashlib, math, os, re, shutil, zipfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from PIL import Image

BASE = os.path.expanduser("~/workspace/research/srl-conjecture-protocol")
MAN = os.path.join(BASE, "manuscript")
REG = os.path.join(BASE, "data/stronger_angle/regions")
TAB = os.path.join(BASE, "results/tables")
PKG = os.path.join(MAN, "package_2026-12-19")
FIGOUT = os.path.join(PKG, "figures")
INDEX_POS = 4206754
if os.path.isdir(PKG): shutil.rmtree(PKG)
os.makedirs(FIGOUT); os.makedirs(os.path.join(PKG, "supplementary_data"))

def read_tsv(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))
def nlp(p):
    try: p = float(p)
    except (TypeError, ValueError): return None
    return 320.0 if p <= 0 else -math.log10(p)

# LD r2 vs index
meta = pd.read_csv(os.path.join(BASE, "data/susie_coloc/ld_region_variants.tsv"), sep="\t")
D = np.load(os.path.join(BASE, "data/susie_coloc/ld_eur_dosages.npz"))["dosages"].astype(float)
i0 = meta[meta.pos == INDEX_POS].index[0]
x0 = D[i0]; x0 = np.where(np.isnan(x0), np.nanmean(x0), x0)
r2_by_pos = {}
for i, pos in enumerate(meta.pos.values):
    if abs(pos - INDEX_POS) > 100000: continue
    x = D[i]; x = np.where(np.isnan(x), np.nanmean(x), x)
    if x.std() == 0: continue
    r = np.corrcoef(x, x0)[0, 1]
    r2_by_pos[int(pos)] = max(r2_by_pos.get(int(pos), 0), r * r)

def panel_data_gwas(path):
    xs, ys, cs = [], [], []
    for r in read_tsv(path):
        try: x = int(r["base_pair_location"])
        except (TypeError, ValueError): continue
        if abs(x - INDEX_POS) > 100000: continue
        y = nlp(r["p_value"])
        if y is None: continue
        xs.append(x/1e6); ys.append(y); cs.append(r2_by_pos.get(x, np.nan))
    return xs, ys, cs

def panel_data_qtl(fn):
    rows = read_tsv(os.path.join(REG, fn))
    cols = list(rows[0].keys())
    pos_col = next(c for c in cols if c in ("position", "pos", "base_pair_location"))
    p_col = next(c for c in cols if c in ("pvalue", "p_value", "pval"))
    xs, ys, cs = [], [], []
    for r in rows:
        if not r["molecular_trait_id"].startswith("16:4204634:4206727:"): continue
        try: x = int(float(r[pos_col]))
        except (TypeError, ValueError): continue
        if abs(x - INDEX_POS) > 100000: continue
        y = nlp(r[p_col])
        if y is None: continue
        xs.append(x/1e6); ys.append(y); cs.append(r2_by_pos.get(x, np.nan))
    return xs, ys, cs

def draw_panel(ax, data, title):
    xs, ys, cs = data
    sc = ax.scatter(xs, ys, s=8, c=cs, cmap="viridis", vmin=0, vmax=1)
    ax.axvline(INDEX_POS/1e6, color="crimson", lw=1, ls="--")
    ax.axhline(-math.log10(5e-8), color="grey", lw=0.8, ls=":")
    ax.set_title(title, fontsize=10); ax.set_ylabel(r"$-\log_{10} P$")
    ax.set_xlim(4.10, 4.31); ax.set_xticks([4.10, 4.15, 4.20, 4.25, 4.30])
    return sc

def gene_track(ax):
    ax.set_ylim(0, 1); ax.set_yticks([]); ax.set_xlim(4.10, 4.31)
    ax.set_xticks([4.10, 4.15, 4.20, 4.25, 4.30])
    ax.set_xlabel("chr16 position (Mb, GRCh38)")
    ax.plot([4189369/1e6, 4242283/1e6], [0.5, 0.5], color="black", lw=1)
    for s, e in [(4206727, 4208104), (4204533, 4204634)]:
        ax.add_patch(plt.Rectangle((s/1e6, 0.3), (e-s)/1e6, 0.4, color="#3a6ea5"))
    ax.axvline(INDEX_POS/1e6, color="crimson", lw=1, ls="--")
    ax.text(INDEX_POS/1e6, 0.85, "SRL (minus strand)", fontsize=8, ha="center")

hcm = panel_data_gwas(os.path.join(BASE, "data/editorial_fixes/GCST90435254_chr16_3956754_4456754_harmonised.tsv"))
pulse = panel_data_gwas(f"{REG}/GCST90691730_chr16_3956754_4456754_harmonised.tsv")
lv = panel_data_qtl("QTD000260_cc_chr16_region.tsv")
muscle = panel_data_qtl("QTD000285_cc_chr16_region.tsv")

# Fig1: 3 panels (HCM, pulse, LV) + gene track
fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=False,
                         gridspec_kw={"height_ratios": [3, 3], "right": 0.88})
sc = draw_panel(axes[0,0], hcm, "HCM only (GCST90435254)")
draw_panel(axes[0,1], pulse, "Pulse rate (GCST90691730)")
draw_panel(axes[1,0], lv, "LV leafcutter sQTL (QTD000260)")
gene_track(axes[1,1])
cax = fig.add_axes([0.905, 0.3, 0.02, 0.45])
fig.colorbar(sc, cax=cax, label=r"EUR $r^2$ vs rs58255304")
fig.suptitle("Regional association at SRL with LD colouring (red dashed: rs58255304)", fontsize=11)
fig.tight_layout(rect=[0, 0, 0.89, 0.96])
fig.savefig(os.path.join(FIGOUT, "fig1_regional_association.png"), dpi=300)
plt.close(fig)

# Supplementary Fig S1: muscle panel
fig, axes = plt.subplots(2, 1, figsize=(7, 5.5), gridspec_kw={"height_ratios": [3, 0.6], "right": 0.86})
sc = draw_panel(axes[0], muscle, "Muscle leafcutter sQTL (QTD000285)")
gene_track(axes[1])
cax = fig.add_axes([0.885, 0.35, 0.025, 0.45])
fig.colorbar(sc, cax=cax, label=r"EUR $r^2$ vs rs58255304")
fig.suptitle("Regional association at SRL: skeletal muscle splicing (red dashed: rs58255304)", fontsize=11)
fig.tight_layout(rect=[0, 0, 0.87, 0.95])
fig.savefig(os.path.join(PKG, "supplementary_data", "figS1_muscle_regional_association.png"), dpi=300)
plt.close(fig)

# Fig2, Fig3, Fig4: re-run source code with dpi=300 by exec of make_figures with patch
src = open(os.path.join(MAN, "make_figures.py")).read()
# only fig2/fig3/fig4 sections: exec whole but redirect OUT and dpi; fig1 will be overwritten, restore after
fig1_bytes = open(os.path.join(FIGOUT, "fig1_regional_association.png"), "rb").read()
src300 = src.replace("dpi=200", "dpi=300").replace(
    'OUT = os.path.join(BASE, "manuscript/figures")', f'OUT = "{FIGOUT}"')
exec(compile(src300, "make_figures_300", "exec"), {"__name__": "__main__"})
open(os.path.join(FIGOUT, "fig1_regional_association.png"), "wb").write(fig1_bytes)

# Greyscale versions
for f in sorted(os.listdir(FIGOUT)):
    if f.endswith(".png") and "_greyscale" not in f:
        im = Image.open(os.path.join(FIGOUT, f)).convert("L")
        im.save(os.path.join(FIGOUT, f.replace(".png", "_greyscale.png")), dpi=(300, 300))
for f in ["figS1_muscle_regional_association.png"]:
    p = os.path.join(PKG, "supplementary_data", f)
    Image.open(p).convert("L").save(p.replace(".png", "_greyscale.png"), dpi=(300, 300))

# Tables Excel from manuscript md tables
md = open(os.path.join(MAN, "manuscript_ejhg_2026-12-19.md")).read()
tables = re.findall(r"\*\*Table (\d)\.\*\*.*?\n\n((?:\|.*\n)+)", md)
print("tables found:", [t[0] for t in tables])
with pd.ExcelWriter(os.path.join(PKG, "tables.xlsx"), engine="openpyxl") as xl:
    for num, block in tables:
        lines = [l.strip().strip("|") for l in block.strip().split("\n")]
        rows = [[c.strip().replace("**", "") for c in l.split("|")] for l in lines]
        header, body = rows[0], [r for r in rows[2:] if any(r)]
        pd.DataFrame(body, columns=header).to_excel(xl, sheet_name=f"Table {num}", index=False)

# Supplementary data: copy TSVs + combined Excel (sheet names <=31 chars)
supp_files = sorted(f for f in os.listdir(TAB) if f.endswith(".tsv"))
for f in supp_files:
    shutil.copy(os.path.join(TAB, f), os.path.join(PKG, "supplementary_data", f))
with pd.ExcelWriter(os.path.join(PKG, "supplementary_data", "supplementary_tables.xlsx"), engine="openpyxl") as xl:
    for f in supp_files:
        try:
            df = pd.read_csv(os.path.join(TAB, f), sep="\t", dtype=str)
            df.to_excel(xl, sheet_name=f[:-4][:31], index=False)
        except Exception as e:
            print("xlsx skip", f, e)

print("figures:", sorted(os.listdir(FIGOUT)))
for f in sorted(os.listdir(FIGOUT)):
    im = Image.open(os.path.join(FIGOUT, f)); print(f, im.size, im.info.get("dpi"))
print("supp tsv count:", len(supp_files))
