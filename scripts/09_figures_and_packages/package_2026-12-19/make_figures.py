#!/usr/bin/env python3
"""Figures for SRL EJHG manuscript (final-audit redraw, 2026-12-19).

Draws Figures 1-4 and Supplementary Figure S1 in colour and in a true
greyscale variant (not a desaturation: greyscale-safe colormap, dark-edged
high-r2 points, hatching by method/track), 300 dpi.
Data: region extracts + results/tables TSVs only; HCM-only is primary,
HCM MTAG is labelled sensitivity wherever shown.
"""
import csv, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle, FancyArrowPatch

BASE = os.path.expanduser("~/workspace/research/srl-conjecture-protocol")
REG = os.path.join(BASE, "data/stronger_angle/regions")
TAB = os.path.join(BASE, "results/tables")
PKG = os.path.join(BASE, "manuscript/package_2026-12-19")
FIGOUT = os.path.join(PKG, "figures")
SUPPOUT = os.path.join(PKG, "supplementary_data")
MANFIG = os.path.join(BASE, "manuscript/figures")
for d in (FIGOUT, SUPPOUT, MANFIG):
    os.makedirs(d, exist_ok=True)
INDEX_POS = 4206754

def read_tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))

def nlp(p):
    try:
        p = float(p)
    except (TypeError, ValueError):
        return None
    return 320.0 if p <= 0 else -math.log10(p)

# ---- EUR LD r2 vs index -------------------------------------------------
meta = pd.read_csv(os.path.join(BASE, "data/susie_coloc/ld_region_variants.tsv"), sep="\t")
D = np.load(os.path.join(BASE, "data/susie_coloc/ld_eur_dosages.npz"))["dosages"].astype(float)
i0 = meta[meta.pos == INDEX_POS].index[0]
x0 = D[i0]; x0 = np.where(np.isnan(x0), np.nanmean(x0), x0)
r2_by_pos = {}
for i, pos in enumerate(meta.pos.values):
    if abs(pos - INDEX_POS) > 100000:
        continue
    x = D[i]; x = np.where(np.isnan(x), np.nanmean(x), x)
    if x.std() == 0:
        continue
    r = np.corrcoef(x, x0)[0, 1]
    r2_by_pos[int(pos)] = max(r2_by_pos.get(int(pos), 0), r * r)

def panel_gwas(path):
    xs, ys, cs = [], [], []
    for r in read_tsv(path):
        try:
            x = int(r["base_pair_location"])
        except (TypeError, ValueError):
            continue
        if abs(x - INDEX_POS) > 100000:
            continue
        y = nlp(r["p_value"])
        if y is None:
            continue
        xs.append(x / 1e6); ys.append(y); cs.append(r2_by_pos.get(x, np.nan))
    return np.array(xs), np.array(ys), np.array(cs)

def panel_qtl(fn):
    rows = read_tsv(os.path.join(REG, fn))
    xs, ys, cs = [], [], []
    for r in rows:
        if not r["molecular_trait_id"].startswith("16:4204634:4206727:"):
            continue
        try:
            x = int(float(r["position"]))
        except (TypeError, ValueError, KeyError):
            continue
        if abs(x - INDEX_POS) > 100000:
            continue
        y = nlp(r["pvalue"])
        if y is None:
            continue
        xs.append(x / 1e6); ys.append(y); cs.append(r2_by_pos.get(x, np.nan))
    return np.array(xs), np.array(ys), np.array(cs)

HCM = panel_gwas(os.path.join(BASE, "data/editorial_fixes/GCST90435254_chr16_3956754_4456754_harmonised.tsv"))
PULSE = panel_gwas(f"{REG}/GCST90691730_chr16_3956754_4456754_harmonised.tsv")
LV = panel_qtl("QTD000260_cc_chr16_region.tsv")
MUSCLE = panel_qtl("QTD000285_cc_chr16_region.tsv")

# Ensembl SRL exons in/near window (ensembl_SRL_gene.json, fetched 2026-12-19)
# minus strand; transcripts shown: NMD ENST00000572111, bypass ENST00000967600,
# canonical SRL-201 ENST00000399609. Exons outside +-100 kb window omitted.
GENE_TRACKS = [
    ("NMD (full long-form exon)", [(4206727, 4208104), (4204533, 4204634)]),
    ("Bypass (truncated exon)", [(4206953, 4208104), (4204533, 4204634)]),
    ("Canonical SRL-201 (exon skipped)", [(4204533, 4204634)]),
]

def panel_letter(ax, letter):
    ax.text(0.01, 0.96, letter, transform=ax.transAxes, fontsize=13,
            fontweight="bold", va="top", ha="left")

def draw_panel(ax, data, title, grey, letter):
    xs, ys, cs = data
    cmap = "Greys" if grey else "viridis"   # Greys: high r2 = dark = visible
    hi = cs >= 0.8
    sc = ax.scatter(xs[~hi], ys[~hi], s=9, c=cs[~hi], cmap=cmap, vmin=0, vmax=1,
                    linewidths=0)
    ax.scatter(xs[hi], ys[hi], s=26, c=cs[hi], cmap=cmap, vmin=0, vmax=1,
               edgecolors="black", linewidths=0.6, zorder=5)
    ax.axvline(INDEX_POS / 1e6, color="black" if grey else "crimson", lw=1.1, ls="--")
    ax.axhline(-math.log10(5e-8), color="0.35", lw=0.8, ls=":")
    ax.set_title(title, fontsize=10, loc="left")
    ax.set_ylabel(r"$-\log_{10} P$")
    ax.set_xlim(4.10, 4.31); ax.set_xticks([4.10, 4.15, 4.20, 4.25, 4.30])
    panel_letter(ax, letter)
    return sc

def gene_track(ax, grey, letter):
    ax.set_ylim(-0.4, 3.4); ax.set_yticks([])
    ax.set_xlim(4.10, 4.31); ax.set_xticks([4.10, 4.15, 4.20, 4.25, 4.30])
    ax.set_xlabel("chr16 position (Mb, GRCh38)")
    shades = ["0.25", "0.55", "0.8"] if grey else ["#b03a3a", "#2e7d5b", "#3a6ea5"]
    hatches = ["///", "...", ""]
    for i, (label, exons) in enumerate(GENE_TRACKS):
        y = 2.4 - i * 0.95
        ax.plot([4.189369, 4.242283], [y, y], color="0.3", lw=1)
        for s, e in exons:  # exons are <2 kb: draw min-width visible box centred on exon
            c = (s + e) / 2 / 1e6; w = max((e - s) / 1e6, 0.0016)
            ax.add_patch(Rectangle((c - w / 2, y - 0.26), w, 0.52,
                                   facecolor=shades[i], edgecolor="black", lw=0.6,
                                   hatch=hatches[i] if grey else None))
        for cx in np.arange(4.195, 4.24, 0.012):  # minus-strand chevrons
            ax.plot([cx, cx - 0.003, cx], [y + 0.09, y, y - 0.09], color="0.3", lw=0.7)
        ax.text(4.243, y, label, fontsize=7.5, va="center")
    ax.axvline(INDEX_POS / 1e6, color="black" if grey else "crimson", lw=1.1, ls="--")
    ax.set_title("SRL gene track (minus strand; exons widened for visibility)",
                 fontsize=10, loc="left")
    panel_letter(ax, letter)

def save(fig, name, grey, supp=False):
    fn = name.replace(".png", "_greyscale.png") if grey else name
    out = SUPPOUT if supp else FIGOUT
    fig.savefig(os.path.join(out, fn), dpi=300, bbox_inches="tight")
    if not supp and not grey:
        fig.savefig(os.path.join(MANFIG, fn), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("wrote", fn)

# ---- Figure 1 -----------------------------------------------------------
for grey in (False, True):
    fig, axes = plt.subplots(4, 1, figsize=(10, 9), sharex=True,
                             gridspec_kw={"height_ratios": [3, 3, 3, 1.6], "right": 0.86})
    sc = draw_panel(axes[0], HCM, "HCM only (GCST90435254)", grey, "a")
    draw_panel(axes[1], PULSE, "Pulse rate (GCST90691730)", grey, "b")
    # annotate secondary pulse peak
    m = (PULSE[0] > 4.27) & (PULSE[0] < 4.31)
    if m.any():
        j = np.argmax(PULSE[1][m]); px = PULSE[0][m][j]; py = PULSE[1][m][j]
        axes[1].annotate("secondary signal\n(4.27–4.31 Mb, low $r^2$)",
                         xy=(px, py), xytext=(px - 0.055, py + 1.2), fontsize=8,
                         arrowprops=dict(arrowstyle="->", lw=0.8))
    draw_panel(axes[2], LV, "LV leafcutter sQTL (QTD000260)", grey, "c")
    gene_track(axes[3], grey, "d")
    cax = fig.add_axes([0.885, 0.35, 0.02, 0.4])
    fig.colorbar(sc, cax=cax, label=r"EUR $r^2$ vs rs58255304")
    fig.suptitle("Regional association at SRL (dashed line: rs58255304; dotted: P = 5×10$^{-8}$)",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 0.87, 0.97])
    save(fig, "fig1_regional_association.png", grey)

# ---- Supplementary Figure S1 -------------------------------------------
for grey in (False, True):
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1.4], "right": 0.86})
    sc = draw_panel(axes[0], MUSCLE, "Muscle leafcutter sQTL (QTD000285)", grey, "a")
    gene_track(axes[1], grey, "b")
    cax = fig.add_axes([0.885, 0.35, 0.025, 0.4])
    fig.colorbar(sc, cax=cax, label=r"EUR $r^2$ vs rs58255304")
    fig.suptitle("Regional association at SRL: skeletal-muscle splicing "
                 "(dashed line: rs58255304; dotted: P = 5×10$^{-8}$)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 0.87, 0.95])
    save(fig, "figS1_muscle_regional_association.png", grey, supp=True)

# ---- Figure 2 -----------------------------------------------------------
ABF = {"HCM only × LV": [0.946, 0.898, 0.638], "HCM only × muscle": [0.007, 0.004, 0.001],
       "Pulse × LV": [0.925, 0.861, 0.554], "Pulse × muscle": [0.864, 0.760, 0.388]}
SUSIE = {"HCM only × LV": [0.944, 0.894, 0.628], "HCM only × muscle": [0.757, 0.609, 0.238],
         "Pulse × LV": [0.957, 0.918, 0.692], "Pulse × muscle": [0.933, 0.874, 0.582]}
for grey in (False, True):
    labels = list(ABF); x = np.arange(len(labels)); w = 0.13
    fig, ax = plt.subplots(figsize=(10, 5.2))
    abf_cols = ["0.15", "0.45", "0.75"] if grey else ["#3a6ea5", "#7aa7cc", "#c3d6e8"]
    sus_cols = ["0.15", "0.45", "0.75"] if grey else ["#2e7d5b", "#6fae90", "#bcd8ca"]
    for i, p12 in enumerate(["1×10$^{-5}$", "5×10$^{-6}$", "1×10$^{-6}$"]):
        ax.bar(x - 2.5 * w + i * w, [ABF[l][i] for l in labels], w,
               label=f"coloc.abf, p12 = {p12}", color=abf_cols[i], edgecolor="black", lw=0.4)
    for i, p12 in enumerate(["1×10$^{-5}$", "5×10$^{-6}$", "1×10$^{-6}$"]):
        ax.bar(x + 0.5 * w + i * w, [SUSIE[l][i] for l in labels], w,
               label=f"SuSiE-coloc, p12 = {p12}", color=sus_cols[i],
               hatch="///", edgecolor="black", lw=0.4)
    ax.axhline(0.80, color="black" if grey else "crimson", lw=1.1, ls="--")
    ax.text(3.62, 0.815, "shared-signal threshold PP.H4 = 0.80", fontsize=8, ha="right")
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("PP.H4 (shared signal)"); ax.set_ylim(0, 1.08)
    ax.set_title("Colocalization PP.H4 by method and prior p12 (primary pairs)",
                 fontsize=11, loc="left", pad=78)
    handles, leg_labels = ax.get_legend_handles_labels()
    order = [0, 3, 1, 4, 2, 5]  # column-major fill -> reading order = bar order
    ax.legend([handles[i] for i in order], [leg_labels[i] for i in order],
              fontsize=8.5, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.02),
              frameon=False)
    panel_letter(ax, "a")
    fig.tight_layout()
    save(fig, "fig2_coloc_pph4.png", grey)

# ---- Figure 3 -----------------------------------------------------------
# HCM-only primary (Table 2) + HCM MTAG sensitivity; pulse/junction from
# signed_effects_hcm_pulse.tsv (junction rs889807 included from that TSV).
signed = {(r["source"], r["variant"]): r for r in read_tsv(
    os.path.join(TAB, "signed_effects_hcm_pulse.tsv")) if r["status"] == "present"}
def se_row(source, variant, label):
    r = signed[(source, variant)]
    return (label, float(r["beta"]), float(r["se"]))
FACETS = [
    ("HCM only (primary) and HCM MTAG (sensitivity)", "β (log-odds per allele)", [
        ("HCM only — rs58255304 deletion T (index, subset n = 11,935)", -0.020, 0.047),
        ("HCM only — rs9924822 C (proxy)", -0.094, 0.022),
        ("HCM only — rs889807 C (proxy)", -0.091, 0.022),
        ("HCM MTAG (sensitivity) — rs9924822 C; index absent", -0.112, 0.020),
        ("HCM MTAG (sensitivity) — rs889807 C; index absent", -0.117, 0.020)]),
    ("Pulse rate", "β (SD units per allele)", [
        se_row("pulse", "rs58255304", "rs58255304 deletion T (index)"),
        se_row("pulse", "rs9924822", "rs9924822 C (proxy)"),
        se_row("pulse", "rs889807", "rs889807 C (proxy)")]),
    ("LV junction usage (sQTL)", "β (SD units of transformed usage)", [
        se_row("LV_leafcutter", "rs58255304", "rs58255304 deletion T (index)"),
        se_row("LV_leafcutter", "rs9924822", "rs9924822 C (proxy)"),
        se_row("LV_leafcutter", "rs889807", "rs889807 C (proxy)")]),
    ("Muscle junction usage (sQTL)", "β (SD units of transformed usage)", [
        se_row("Muscle_leafcutter", "rs58255304", "rs58255304 deletion T (index)"),
        se_row("Muscle_leafcutter", "rs9924822", "rs9924822 C (proxy)"),
        se_row("Muscle_leafcutter", "rs889807", "rs889807 C (proxy)")]),
]
for grey in (False, True):
    fig, axes = plt.subplots(4, 1, figsize=(10, 8.5),
                             gridspec_kw={"height_ratios": [5, 3, 3, 3]})
    col = "black" if grey else "#3a6ea5"
    for ax, (title, xlabel, rows), letter in zip(axes, FACETS, "abcd"):
        for i, (label, beta, se) in enumerate(rows):
            y = len(rows) - 1 - i
            marker = "s" if "MTAG" in label else "o"
            ax.errorbar(beta, y, xerr=1.96 * se, fmt=marker, color=col,
                        ecolor=col, capsize=3, ms=6)
            ax.text(beta + 1.96 * se, y + 0.22, f"{beta:+.3f}", fontsize=8, ha="left")
        ax.axvline(0, color="0.4", lw=0.8)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=9)
        ax.set_xlabel(xlabel, fontsize=9)
        ax.set_title(title, fontsize=10, loc="left")
        ax.margins(x=0.18)
        if title == "Pulse rate":
            ax.set_xlim(-0.0245, 0.004)
        panel_letter(ax, letter)
    fig.suptitle("Signed effects (β, 95% CI): HCM-only primary, HCM MTAG sensitivity; "
                 "magnitudes not comparable across panels", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save(fig, "fig3_signed_effects.png", grey)

# ---- Figure 4 -----------------------------------------------------------
for grey in (False, True):
    fig, ax = plt.subplots(figsize=(10, 4.6))
    tracks = [
        ("NMD transcript ENST00000572111 — full long-form exon\n"
         "(frameshifted on reference allele; 932-residue long form if restored)",
         [(4206727, 4208104), (4204533, 4204634)],
         "0.25" if grey else "#b03a3a", "///"),
        ("Protein-coding bypass ENST00000967600 — truncated exon\n"
         "(acceptor shift bypasses frameshift; 857-residue form)",
         [(4206953, 4208104), (4204533, 4204634)],
         "0.55" if grey else "#2e7d5b", "..."),
        ("Canonical SRL-201 ENST00000399609 — long-form exon skipped",
         [(4204533, 4204634)],
         "0.8" if grey else "#3a6ea5", ""),
    ]
    for i, (label, exons, color, hatch) in enumerate(tracks):
        y = 2.2 - i * 1.05
        ax.plot([4203600, 4208400], [y, y], color="0.35", lw=1)
        for cx in range(4204000, 4208300, 420):  # minus-strand chevrons (point left)
            ax.plot([cx, cx - 90, cx], [y + 0.07, y, y - 0.07], color="0.35", lw=0.8)
        for s, e in exons:
            ax.add_patch(Rectangle((s, y - 0.17), e - s, 0.34, facecolor=color,
                                   edgecolor="black", lw=0.7,
                                   hatch=hatch if grey else None))
        ax.text(4203600, y + 0.30, label, fontsize=8.5, va="bottom")
    # junction arc reconnected: downstream exon end 4204634 -> long-form exon start 4206727, on NMD track
    arc = FancyArrowPatch((4204634, 2.37), (4206727, 2.37),
                          connectionstyle="arc3,rad=-0.35", arrowstyle="-",
                          color="black" if grey else "purple", lw=1.6)
    ax.add_patch(arc)
    ax.plot([4204634, 4206727], [2.37, 2.37], marker="o", ms=4,
            color="black" if grey else "purple", ls="none")
    ax.text(4205680, 3.28, "leafcutter junction chr16:4204634:4206727\n"
            "(joins downstream exon to full long-form exon start)",
            fontsize=8.5, ha="center", color="black" if grey else "purple")
    # acceptor-shift bracket on bypass track
    ax.annotate("", xy=(4206727, 0.86), xytext=(4206953, 0.86),
                arrowprops=dict(arrowstyle="<->", lw=1))
    ax.text(4206840, 0.62, "acceptor\nshift", fontsize=7.5, ha="center")
    ax.axvline(INDEX_POS, color="black" if grey else "crimson", lw=1.4, ls="--")
    ax.text(INDEX_POS - 60, -0.62, "rs58255304\nframeshift indel", fontsize=8.5,
            ha="right", color="black" if grey else "crimson")
    for pos, lab in [(4207285, "rs9924822"), (4208172, "rs889807")]:
        ax.axvline(pos, color="0.45", lw=0.8, ls=":")
        ax.text(pos, -0.62, lab, fontsize=8.5, ha="center")
    ax.set_xlim(4203500, 4208500); ax.set_ylim(-1.0, 3.85); ax.set_yticks([])
    ticks = [4204000, 4205000, 4206000, 4207000, 4208000]
    ax.set_xticks(ticks); ax.set_xticklabels([f"{t/1e6:.3f}" for t in ticks])
    ax.set_xlabel("chr16 position (Mb, GRCh38); SRL on minus strand, transcription "
                  "right to left (chevrons); view truncated, further exons outside window")
    ax.set_title("SRL locus schematic: long-form exon, splice bypass, and sQTL junction",
                 fontsize=11, loc="left")
    panel_letter(ax, "a")
    fig.tight_layout()
    save(fig, "fig4_locus_schematic.png", grey)
print("done")
