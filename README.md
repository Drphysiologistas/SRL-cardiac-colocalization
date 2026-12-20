# SRL_Analysis — colocalization of *SRL* splicing signals with hypertrophic cardiomyopathy and pulse rate

Analysis code, derived tables, manifests and figures for the manuscript
*"Colocalization of SRL splicing signals with hypertrophic cardiomyopathy and
pulse rate at a locus containing a common predicted frameshift"*
(prepared for repository deposition 2026-12-19; **nothing has been deposited
yet** — see "Publishing this package" below).

> **Honesty note on completeness.** This package contains every original
> script found in the project tree (38 files, copied byte-identical; see
> `docs/SCRIPT_INVENTORY.md`). A small number of manuscript analyses have
> **no generator script in the project** — most importantly
> `coloc_abf_hcmonly.tsv`, the gnomAD frequency re-derivation, the screening
> grid table, and the 49-tissue junction-presence scan. These are disclosed,
> not papered over, in `docs/MISSING_COMPONENTS.md`. No replacement code was
> written for them at packaging (2026-12-19) and nothing in this package is
> presented as original code unless it is a byte-identical copy of a project
> script. Update 2026-12-20: one labelled reconstruction was added for item
> A1 only (see docs/MISSING_COMPONENTS.md); it is not original code.

## Project description

Using only public summary statistics, the study tests whether GWAS signals at
the *SRL* (sarcalumenin) locus on chr16 (index variant rs58255304, a common
one-base deletion predicted to restore the long-form reading frame;
GRCh38 chr16:4,206,754) share a causal signal with *SRL* leafcutter splicing
QTLs (junction chr16:4204634:4206727) in GTEx left ventricle and skeletal
muscle. Primary traits, specified after exploratory screening, are
hypertrophic cardiomyopathy (HCM-only, GCST90435254; HCM MTAG GCST90435257 as
sensitivity) and pulse rate (GCST90691730). Methods: coloc.abf (Wakefield
approximate Bayes factors; validated Python reimplementation in
`scripts/01_extraction_screening/coloc_abf.py`) and SuSiE-coloc
(R `susieR`/`coloc`), prior grid p1 = p2 = 1×10⁻⁴, p12 ∈ {1×10⁻⁵, 5×10⁻⁶,
1×10⁻⁶}, ±250 kb window, EUR 1000 Genomes LD (with AFR/EAS/SAS LD stress
tests), negative controls, GTEx v10 replication, independent replication
look-ups, and formal multiplicity accounting. Inference is associational;
a shared signal does not prove the frameshift is causal.

## Repository layout

```
SRL_Analysis/
├── README.md                  this file
├── LICENSE                    MIT placeholder — AUTHOR TO CONFIRM
├── CITATION.cff               citation metadata template [AUTHOR TO COMPLETE]
├── .zenodo.json               Zenodo metadata template [AUTHOR TO COMPLETE]
├── config/
│   └── analysis_parameters.yaml   key parameters transcribed from scripts/manuscript
├── data/
│   ├── README_data_access.md  where every input comes from and how to obtain it
│   ├── manifests/             11 original download/provenance manifests (URLs, sizes, SHA-256)
│   └── derived_tables/        32 derived result TSVs (no large/restricted source data)
├── scripts/                   38 original scripts, byte-identical, by stage (see inventory)
├── results/
│   └── RESULTS_INDEX.md       table-by-table generator map (incl. missing generators)
├── figures/                   Figures 1–4 + Supplementary Fig. S1 (PNG, colour + greyscale)
├── environment/               versions: verified vs unverified
└── docs/
    ├── SCRIPT_INVENTORY.md/.tsv   every script: path, purpose, inputs, outputs, SHA-256
    └── MISSING_COMPONENTS.md      explicit missing-code disclosure
```

Large or licence-restricted source data (full GWAS summary statistics, QTL
files, 1000 Genomes VCF, LD dosage matrices, SuSiE fit objects, raw API JSON)
are **not** redistributed here. `data/README_data_access.md` gives the
accessions, dataset IDs and access routes; the manifests record the exact
URLs, byte sizes and SHA-256 checksums of what was used.

## Requirements and versions

Verified at packaging time (2026-12-19) — see `environment/README.md` for
what is verified vs unverified:

- **R 4.5.3** with **susieR 0.14.2**, **coloc 5.2.3**, **data.table 1.18.6.1**
  (micromamba/conda-forge environment; versions printed in the original run
  logs and re-verified by invoking that environment's `Rscript`).
- **Python 3.12.3** (system Python on the analysis host). Package versions
  observed in that Python: pandas 2.1.4, numpy 1.26.4, scipy 1.11.4,
  matplotlib 3.6.3, requests 2.31.0, Pillow 10.2.0, openpyxl 3.1.2,
  python-docx 1.1.0. **Unverified:** the exact Python package set at the time
  each script ran (no lockfile was kept), and the `pyarrow` version used by
  `gtex_v10_sqtl.py` (pyarrow is not installed in the system Python checked;
  that script's header says "run with a python that has pyarrow+pandas+
  requests").
- No other system tools are required by the scripts themselves (remote tabix
  and HTTP-range extraction are implemented in pure Python in
  `tabix_remote.py` / `range_file.py`).

Install sketch:

```bash
# Python
python3 -m venv .venv && . .venv/bin/activate
pip install -r environment/requirements.txt   # observed versions; see environment/README.md

# R (example with micromamba/conda-forge, as used originally)
micromamba create -n susie -c conda-forge r-base=4.5.3 r-susier=0.14.2 r-coloc=5.2.3 r-data.table
```

## Important: how the scripts expect to be run

The original scripts were **not** written as a portable pipeline and are
preserved byte-identical, so they still contain the original project's
absolute/relative paths (most assume the working tree is
`~/workspace/research/srl-conjecture-protocol/` with `data/…`, `results/tables/…`,
`manuscript/…` subfolders, and several assume they are run from the project
root). To re-run them you must either

1. recreate that directory layout (clone/extract this package into a tree
   with those folder names and place each script back at its *original path*
   as listed in `docs/SCRIPT_INVENTORY.tsv`), then run from the project root; or
2. copy a script and adapt its paths — in which case the adapted copy is your
   modification, not the original.

Region-extract and intermediate files (GWAS/QTL region TSVs, LD matrices,
pair datasets) are regenerated by the extraction/preparation stages; they are
not shipped here. Several extraction scripts contact public APIs/FTP servers
(GWAS Catalog, eQTL Catalogue, Ensembl, Open Targets, GTEx, 1000 Genomes) and
will fetch current versions of those resources, which may differ from the
2026-12-19 snapshots recorded in the manifests.

## Execution order (workflow)

Run from the project root, in stage order. Within a stage, order matters
where noted.

1. **Extraction & screening** (`scripts/01_extraction_screening/`)
   `extract_part1.py` (Ensembl LD, Open Targets, GTEx significant pairs) →
   `extract_part2.py` (Open Targets GWAS–QTL coloc, GWAS Catalog inventory/
   downloads) → `extract_part3.py` and `stream_regions.py` /
   `extract_regions.py` (region extracts) → `analyze_regions.py`
   (index/proxy look-up) → `run_coloc.py` (screening coloc.abf).
   Libraries: `coloc_abf.py`, `tabix_remote.py`.
2. **Primary traits** (`scripts/02_primary_traits/analyze_primary.py`) —
   HCM-MTAG + pulse sensitivity, ABF credible sets, signed effects, Open
   Targets tissue contrast, negative controls. Needs stage-1 region extracts
   and `opentargets_gwas_qtl_colocalisation.tsv`.
3. **SuSiE-coloc, EUR LD** (`scripts/03_susie_coloc/`)
   `extract_ld.py` → `prep_datasets.py` → `run_susie_coloc.R` →
   `run_susie_sensitivity.R`.
4. **HCM-only + non-cardiac** (`scripts/04_editorial_hcmonly_noncardiac/`)
   `prep_hcmonly.py` → `run_susie_hcmonly.R`; `noncardiac_coloc.py`
   independently. ⚠️ The HCM-only region extract input has no generator
   script (see `docs/MISSING_COMPONENTS.md`, item A5); obtain
   GCST90435254 harmonised statistics and extract
   chr16:3,956,754–4,456,754 as for the other accessions.
   ✅ `coloc_abf_hcmonly.tsv` generator added 2026-12-20 as a clearly labelled reconstruction (`scripts/04_editorial_hcmonly_noncardiac/coloc_abf_hcmonly.py`, item A1); it reproduces the table exactly (max abs. numeric difference 0.0 over all 18 rows). The original driver remains not found.
5. **Exercise heart rate** (`scripts/05_verweij2018_exercise_hr/analyze_verweij.py`)
   — needs the six Verweij 2018 files (access in `data/README_data_access.md`).
6. **Ancestry-LD stress tests** (`scripts/06_strengthening_ancestry_ld/`)
   `extract_ancestry_ld.py` → `prep_ancestry_pairs.py` →
   `run_susie_ancestry.R` → `assemble_results.py`.
7. **Negative controls + GTEx v10** (`scripts/07_strengthening_negcontrols_gtexv10/`)
   `neg_controls_gene_symbols.py`; `gtex_v10_sqtl.py` (needs pyarrow;
   library `range_file.py`).
8. **Replication + multiplicity** (`scripts/08_strengthening_replication_multiplicity/`)
   `search_gwascatalog.py` → `annotate_candidates.py` →
   `run_replication.py` → `denhoed_chunked.py` (appends den Hoed rows) →
   `replication_meta.py`; `multiplicity.py` last (reads screening look-up
   and screening-grid tables; the grid table itself has no generator,
   item A3).
9. **Figures** (`scripts/09_figures_and_packages/…/make_figures_600dpi.py`,
   or 300 dpi `make_figures.py`) — needs region extracts, derived TSVs and
   EUR LD dosages. `build_package.py` is retained for provenance only and
   carries a do-not-rerun warning (pre-audit sources).
10. **Manuscript build** (`scripts/10_manuscript_build_forensic/`) —
    provenance only; builds audit deliverables from manuscript sources that
    are not part of this package.

## Input data and access

Full details, including per-accession notes, are in
`data/README_data_access.md`. Summary:

- **GWAS Catalog** summary statistics (harmonised files via FTP / REST API):
  primary GCST90435254 (HCM-only), GCST90435257 (HCM MTAG), GCST90691730
  (pulse); screening GCST90476338, GCST90476334, GCST90476403, GCST006624,
  GCST006629, GCST006630, GCST009541, GCST90179162, GCST90624624,
  GCST90435260, GCST90244711, GCST90797571, GCST90797574; exercise
  GCST005845–GCST005850 (Verweij 2018 files); replication GCST90477899,
  GCST90477900, GCST90018641, GCST90278636, GCST90296096, GCST001969.
  Region: chr16:3,956,754–4,456,754 (GRCh38, ±250 kb around rs58255304).
- **eQTL Catalogue** (GTEx leafcutter sQTL / gene-expression QTL):
  release 7 (GTEx v8) QTD000260 (LV sQTL), QTD000285 (muscle sQTL),
  QTD000256 (LV eQTL), QTD000281 (muscle eQTL), QTD000145 (tibial artery),
  plus QTD000120, QTD000215, QTD000220, QTD000275, QTD000320, QTD000345,
  QTD000360 (non-cardiac tissues); release 8 (GTEx v10, study QTS000015)
  QTD000260 / QTD000285 parquet. GTEx Portal API was used for significant
  pairs / probes only.
- **Open Targets Platform** GraphQL API (v4 endpoint in code): variant
  16_4206754_TC_T credible sets and eCAVIAR colocalisation. Release version
  not pinned in code — see missing-components note B.
- **Ensembl** REST (GRCh37 + GRCh38): variation and LD for rs58255304,
  rs9924822, rs889807; gene annotation for negative-control symbols and
  Figure 4 (fetch script for the latter missing, item A6).
- **gnomAD r4**: allele/genotype frequencies quoted in the manuscript.
  ⚠️ Re-derivation script and source extract are missing (item A2); obtain
  frequencies from gnomAD directly for rs58255304 if reproducing.
- **1000 Genomes** high-coverage GRCh38 chr16 VCF
  (`CCDG_14151_B01_GRM_WGS_2020-08-05_chr16…vcf.gz`, remote tabix):
  EUR (n = 503) primary LD; AFR (661), EAS (504), SAS (489) stress tests;
  phase-3 sample panel for superpopulation assignment.

## Outputs

- `data/derived_tables/` — the 32 derived TSVs underlying the manuscript and
  supplementary tables (generator map: `results/RESULTS_INDEX.md`).
- `figures/` — Figures 1–4 and Supplementary Figure S1, colour and greyscale
  PNG (600 dpi package versions; TIFFs are in the submission package, their
  conversion script is missing — item A7).
- Intermediate outputs of a re-run (region extracts, LD matrices, pair
  datasets, SuSiE `.rds` fits, raw API JSON) are written by the scripts to
  the original project layout and are not part of this package.

## Licence

Code is offered under the MIT licence — **placeholder, author to confirm**
(see `LICENSE`). Derived tables and figures: [AUTHOR TO COMPLETE — e.g.
CC BY 4.0]. Source data remain under their original providers' terms
(GWAS Catalog, GTEx/eQTL Catalogue, Open Targets, Ensembl, gnomAD,
1000 Genomes); check each provider's data-use terms before redistribution.

## Citation

[AUTHOR TO COMPLETE — manuscript citation / DOI once available. No DOI has
been minted for this package yet.] Machine-readable template: `CITATION.cff`.

## Publishing this package (author instructions — nothing deposited yet)

No repository URL or DOI exists for this package at preparation time; do not
cite one until you have created it. Precise steps for each route:

### Option 1 — Zenodo (recommended for a citable DOI snapshot)

1. Create/log in to a Zenodo account (ORCID login recommended) at zenodo.org.
2. Either (a) use the GitHub integration: in Zenodo, link your GitHub account,
   enable the repository (Option 2) in Zenodo's GitHub settings, then create
   a GitHub Release — Zenodo archives it and mints a DOI automatically; or
   (b) upload directly: Zenodo → "New upload", drag in a ZIP of this
   `SRL_Analysis/` folder.
3. Fill the metadata (title, creators with ORCID, description, keywords,
   licence). `.zenodo.json` in this folder is a template for the GitHub
   route — complete every `[AUTHOR TO COMPLETE]` field and delete this
   instruction before tagging a release; for direct upload, copy the same
   values into the web form.
4. Choose access (open recommended), reserve/publish, and record the DOI
   Zenodo assigns. Add the DOI to `CITATION.cff`, this README, and the
   manuscript Data/Code Availability statements. Use the *concept DOI* for
   "all versions" citations if you expect updates.

### Option 2 — GitHub (version-controlled code, DOI via Zenodo)

1. Create a new public repository (e.g. `SRL_Analysis`) under your account.
2. Push this folder's contents as the repository root:
   `git init && git add . && git commit -m "SRL analysis v1.0.0" && git branch -M main && git remote add origin <your-repo-URL> && git push -u origin main`.
   Check `.gitignore` first so no large source data or credentials are added.
3. Complete `CITATION.cff` (GitHub renders a "Cite this repository" button
   from it) and `.zenodo.json`.
4. Tag a release (`v1.0.0`) via GitHub Releases; with the Zenodo–GitHub
   integration enabled (Option 1, step 2a) this mints the archival DOI.

### Option 3 — OSF (project + files, DOI optional)

1. Create/log in to an OSF account at osf.io; create a new public project
   with the manuscript title.
2. Upload this folder (OSF Storage) or connect the GitHub repository as an
   add-on so code stays version-controlled.
3. Add contributors, licence, tags/keywords, and a project description
   (reuse the project description above, including the missing-code
   disclosure).
4. Optionally create a registration only if you intend a frozen, timestamped
   snapshot — note the analyses were exploratory and post-screening, so a
   registration must not be described as pre-registration of confirmatory
   hypotheses. OSF can mint a DOI for the project/registration from its
   settings; record it in `CITATION.cff` and the manuscript.

Whichever route: complete all `[AUTHOR TO COMPLETE]` placeholders, confirm
the licence, re-check that no restricted source data or personal data is
included, and update the manuscript Data/Code Availability statements with
the real URL/DOI only after deposition.
