# Input data — access instructions

No large or licence-restricted source data are redistributed in this package.
This folder contains only (a) the original provenance manifests
(`manifests/`, URLs + byte sizes + SHA-256 of files as used on 2026-12-19)
and (b) the 32 derived result tables (`derived_tables/`).
Region of interest throughout: chr16:3,956,754–4,456,754 (GRCh38,
±250 kb around rs58255304 at 4,206,754), unless a script states otherwise.

## GWAS Catalog (summary statistics)

Access: GWAS Catalog website / REST API for study metadata; harmonised
summary-statistics files from the GWAS Catalog FTP (exact URLs are in the
scripts and manifests; `extract_part3.py`, `stream_regions.py`,
`run_replication.py`, `denhoed_chunked.py` perform remote-tabix or streamed
region extraction so full files need not be downloaded where an index exists).

- Primary: GCST90435254 (HCM-only, 5,900 cases / 68,359 controls),
  GCST90435257 (HCM MTAG sensitivity), GCST90691730 (pulse rate, UK Biobank
  field 102, N = 396,667).
- Screening/secondary: GCST90476338 / GCST90476334 (mean/maximum heart rate,
  MVP), GCST90476403 (systolic BP, MVP), GCST006624 / GCST006630 / GCST006629
  (SBP/DBP/pulse pressure), GCST009541 (heart failure), GCST90179162 and
  GCST90624624 (QRS duration), GCST90435260 / GCST90244711 (LV mass),
  GCST90797571 / GCST90797574 (LV end-diastolic/end-systolic volume).
  Full inventoried candidate list: `derived_tables/gwascatalog_inventory.tsv`.
- Exercise heart rate: GCST005845–GCST005850 (Verweij et al. 2018). The six
  trait files (`Hrinc`, `HRR10`–`HRR50`) were obtained as GWAS Catalog /
  Mendeley mirror files; expected vs observed SHA-256 are in
  `manifests/05_verweij2018__manifest.tsv`. Download script: missing
  (docs/MISSING_COMPONENTS.md A9).
- Replication: GCST90477899, GCST90477900 (MVP HCM), GCST90018641 (BioBank
  Japan HCM), GCST90278636 (Taiwan Biobank resting heart rate),
  GCST90296096 (UK Biobank HCM record — dataset identity flagged
  NOT VERIFIED in the manuscript, author confirmation required),
  GCST001969 (den Hoed heart-rate meta-analysis; no tabix index, chunked
  download in `denhoed_chunked.py`).
- Note: the HCM-only (GCST90435254) region-extract generator script is
  missing (A5); re-extract from the harmonised file as for other accessions.

## eQTL Catalogue / GTEx

Access: eQTL Catalogue FTP (EBI). Release 7 = GTEx v8 reprocessed;
release 8 study QTS000015 = GTEx v10 reprocessed (leafcutter `.cc.parquet`,
range-extracted by `gtex_v10_sqtl.py`). GTEx Portal API was used only for
significant-pairs/probe queries (`extract_part1.py`, `gtex_v10_sqtl.py`);
nominal all-association statistics came from the eQTL Catalogue.

- Primary sQTL (junction chr16:4204634:4206727): QTD000260 (left ventricle,
  n = 382 v8 / 449 v10), QTD000285 (skeletal muscle, n = 702 v8 / 816 v10).
- Expression QTL (secondary): QTD000256 (LV), QTD000281 (muscle).
- Non-cardiac / artery: QTD000145 (tibial artery), QTD000120 (adipose
  subcutaneous), QTD000215 (breast), QTD000220 (fibroblast), QTD000275
  (lung), QTD000320 (skin sun-exposed), QTD000345 (thyroid), QTD000360
  (blood). The 49-tissue junction-presence scan table has no generator (A4).
- Check GTEx data-use terms before redistributing any downloaded QTL files;
  they are not included here.

## Open Targets Platform

Access: GraphQL API, endpoint in code
(`https://api.platform.opentargets.org/api/v4/graphql`), variant
`16_4206754_TC_T`; credible sets and eCAVIAR colocalisation extracted by
`extract_part1.py` / `extract_part2.py`. Platform release version is not
pinned in code and raw JSON is not redistributed (manifest_part1 records
URLs/sizes/SHA-256). Beta sign convention is undocumented; manuscript never
quotes signs from Open Targets alone.

## Ensembl

Access: Ensembl REST (GRCh38 and GRCh37 endpoints in `extract_part1.py`) for
variation and LD (rs58255304, rs9924822, rs889807, all superpopulations);
REST lookup/overlap for negative-control gene symbols
(`neg_controls_gene_symbols.py`). Figure 4 exon coordinates were taken from
an `ensembl_SRL_gene.json` fetch whose script is missing (A6); coordinates
are hard-coded with a comment in `make_figures.py`.

## gnomAD

Manuscript frequencies are from gnomAD r4 (homozygous frameshifting
reference allele 22.8%, 17,298/75,984 genomes; ancestry range 6.2%–52.3%;
Middle Eastern deletion frequency 0.607). ⚠️ No re-derivation script and no
gnomAD source extract were found in the project (A2). To reproduce, query
gnomAD directly for rs58255304 (chr16:4,206,754 TC>T, GRCh38) and recompute
genotype proportions per ancestry; do not treat the derived tables here as
gnomAD source data.

## 1000 Genomes (LD reference)

Access: 1000 Genomes high-coverage GRCh38 chr16 VCF
(`CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz`)
via remote tabix (`extract_ld.py`, `extract_ancestry_ld.py`); phase-3 sample
panel (`integrated_call_samples_v3.20130502.ALL.panel`) for superpopulation
assignment. Panels: EUR n = 503 (primary), AFR n = 661, EAS n = 504,
SAS n = 489 (stress tests). Dosage matrices and LD matrices are regenerated
by the scripts and are not redistributed here.
