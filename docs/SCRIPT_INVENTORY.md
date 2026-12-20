# Script inventory

Total original script files inventoried: **38** (34 Python, 4 R). Unique file contents by SHA-256: **36** (2 exact duplicates: `manuscript/build_package.py` = `manuscript/package_2026-12-19/build_package.py`; `manuscript/make_figures.py` = `manuscript/package_2026-12-19/make_figures.py`). Every file below was copied byte-identical (SHA-256 of copy verified equal to original at packaging time, 2026-12-19); original filenames are preserved. Machine-readable version: `SCRIPT_INVENTORY.tsv` in this folder.


## 01_extraction_screening

### `data/stronger_angle/coloc_abf.py`
- Package path: `scripts/01_extraction_screening/coloc_abf.py` | Python | 32 lines | 1471 bytes
- SHA-256: `50cb51189a0f7c66fe33a844250202a1b6eb1d190621948324ee1bc1be4d9b2a`
- Purpose: Library: Wakefield ABF coloc.abf reimplementation (Giambartolomei 2014) + synthetic sanity checks
- Inputs: beta/SE arrays passed by callers; priors p1=p2=1e-4, p12, W
- Outputs: PP.H0-H4 returned in memory (no file output)

### `data/stronger_angle/tabix_remote.py`
- Package path: `scripts/01_extraction_screening/tabix_remote.py` | Python | 94 lines | 3803 bytes
- SHA-256: `8dcf7f28fe2ee0069ede8badb63c87e7464bab4f14a5f75ff166b6726d5435a0`
- Purpose: Library: pure-Python remote tabix region query over HTTP range requests
- Inputs: Remote .tbi-indexed bgzip URL + region
- Outputs: Region lines returned in memory

### `data/stronger_angle/extract_part1.py`
- Package path: `scripts/01_extraction_screening/extract_part1.py` | Python | 117 lines | 7569 bytes
- SHA-256: `06ed0f01be0dec5ca3981554174e453e38c97de8816842db877bec98a9243c1c`
- Purpose: Ensembl variation/LD (GRCh37+38, all superpopulations), Open Targets GraphQL credible sets + per-set colocalisation, GTEx v8/v10 SRL significant pairs
- Inputs: Ensembl REST, Open Targets GraphQL API v4, GTEx Portal API (rs58255304/rs9924822/rs889807)
- Outputs: results/tables/{harmonisation,ld_index_proxies,opentargets_credible_sets,opentargets_colocalisation,gtex_srl_significant_pairs}.tsv; data/stronger_angle/*.json; manifest_part1.tsv

### `data/stronger_angle/extract_part2.py`
- Package path: `scripts/01_extraction_screening/extract_part2.py` | Python | 121 lines | 7218 bytes
- SHA-256: `ce1e255d2b7a92de9bcc13b09d7a3b7091532b6f6be4ac3ccc672e472cbd421a`
- Purpose: Open Targets GWAS-QTL colocalisation; GWAS Catalog inventory + FTP listing/download of candidate summary statistics
- Inputs: Open Targets GraphQL; GWAS Catalog REST/FTP for inventoried accessions
- Outputs: results/tables/{opentargets_gwas_qtl_colocalisation,gwascatalog_inventory}.tsv; gwascatalog_downloads.tsv; gwascat_*.json; downloaded files in data/stronger_angle/gwascatalog/; manifest_part2.tsv (not retained in project)

### `data/stronger_angle/extract_part3.py`
- Package path: `scripts/01_extraction_screening/extract_part3.py` | Python | 67 lines | 3207 bytes
- SHA-256: `ec45eae1ce20c600f87bc219341d7c08d2424ac0a4c99d740b3925ec21c98d13`
- Purpose: Remote-tabix extraction of chr16:3,956,754-4,456,754 from harmonised GWAS Catalog files
- Inputs: GWAS Catalog FTP harmonised files (accessions hard-coded in script)
- Outputs: data/stronger_angle/regions/{acc}_chr16_3956754_4456754_harmonised.tsv; results/tables/gwascatalog_region_extraction.tsv; manifest_part3.tsv

### `data/stronger_angle/stream_regions.py`
- Package path: `scripts/01_extraction_screening/stream_regions.py` | Python | 51 lines | 2367 bytes
- SHA-256: `649e4e2289a6a7e5941814e74e70d96cff7a8107826a149cdc47e1238ede06d3`
- Purpose: Stream-extract SRL region from non-tabix GWAS files (GCST90624624, GCST006624, GCST006630, GCST009541)
- Inputs: GWAS Catalog FTP URLs hard-coded in script
- Outputs: data/stronger_angle/regions/{acc}_chr16_region_{build}.tsv; gwascatalog_streamed_regions.tsv

### `data/stronger_angle/extract_regions.py`
- Package path: `scripts/01_extraction_screening/extract_regions.py` | Python | 40 lines | 1952 bytes
- SHA-256: `943102acf4670a57b9ead571fcbe4e57950c986c1eda72a3bf5275edd2cb6ae2`
- Purpose: Extract SRL region from already-downloaded GWAS Catalog .gz files; descriptive look-up
- Inputs: data/stronger_angle/gwascatalog/*.gz
- Outputs: data/stronger_angle/regions/{acc}_chr16_region.tsv; results/tables/gwascatalog_region_counts.tsv (not in final 32 TSVs)

### `data/stronger_angle/analyze_regions.py`
- Package path: `scripts/01_extraction_screening/analyze_regions.py` | Python | 24 lines | 1829 bytes
- SHA-256: `81281c043b4a0a058025eaf2c3aba1933642812438f77de60bb1dd89454fc4b8`
- Purpose: Index/proxy look-up (rs58255304, rs9924822, rs889807) in extracted GWAS regions
- Inputs: data/stronger_angle/regions/*_harmonised.tsv; results/tables/gwascatalog_inventory.tsv
- Outputs: results/tables/gwascatalog_srl_lookup.tsv

### `data/stronger_angle/run_coloc.py`
- Package path: `scripts/01_extraction_screening/run_coloc.py` | Python | 55 lines | 3194 bytes
- SHA-256: `f9dd40fc154302d8ac716fa7cd2f97513e24a0ee7a60e8a0dd520885e0d29045`
- Purpose: Screening coloc.abf: extracted GWAS x 4 QTLs (LV/muscle leafcutter QTD000260/QTD000285; LV/muscle expression QTD000256/QTD000281)
- Inputs: data/stronger_angle/regions/*_harmonised.tsv + QTD region files; gwascatalog_inventory.tsv
- Outputs: results/tables/coloc_abf_results.tsv


## 02_primary_traits

### `data/primary_traits/analyze_primary.py`
- Package path: `scripts/02_primary_traits/analyze_primary.py` | Python | 127 lines | 8109 bytes
- SHA-256: `df65c550a6623c33cc39550fb2d119f19d402f66a3d631e089538941a36c026b`
- Purpose: Primary HCM-MTAG (GCST90435257) + pulse (GCST90691730) analyses: coloc.abf window/prior sensitivity, ABF PIPs/95% credible sets + overlap, signed effects, Open Targets tissue contrast/summary, LV/muscle negative controls
- Inputs: Region extracts GCST90435257/GCST90691730; QTD000260/QTD000285 region files; results/tables/opentargets_gwas_qtl_colocalisation.tsv
- Outputs: results/tables/{coloc_sensitivity_hcm_pulse,abf_credible_sets_hcm_pulse,abf_cs_overlap,signed_effects_hcm_pulse,opentargets_tissue_contrast_hcm_pulse,opentargets_tissue_summary_hcm_pulse,negative_controls_hcm_pulse}.tsv; data/primary_traits/abf_pip_*.tsv


## 03_susie_coloc

### `data/susie_coloc/extract_ld.py`
- Package path: `scripts/03_susie_coloc/extract_ld.py` | Python | 139 lines | 6564 bytes
- SHA-256: `e5d12c086400e99b47f641280f863a2768fffcf470fd9ee10bf0d9ca058df009`
- Purpose: Extract EUR dosages (503 samples) for SRL region from 1000 Genomes high-coverage GRCh38 chr16 VCF via remote tabix
- Inputs: 1000G VCF URL in script; GCST90435257/GCST90691730 + QTD000260/QTD000285 region files (variant universe)
- Outputs: data/susie_coloc/{ld_eur_dosages.npz,ld_region_variants.tsv,ld_extraction_info.json,vcf_header.txt}

### `data/susie_coloc/prep_datasets.py`
- Package path: `scripts/03_susie_coloc/prep_datasets.py` | Python | 159 lines | 8185 bytes
- SHA-256: `52bd602337f94592b0fddfa4f3c84f45603a6dd6a3e89d041b142b89713b00d0`
- Purpose: Build pair-specific harmonised datasets + EUR LD matrices (HCM-MTAG/pulse x LV/muscle), allele orientation to 1000G ALT, MAF>=0.01
- Inputs: Region extracts; data/susie_coloc/ld_eur_dosages.npz + ld_region_variants.tsv
- Outputs: data/susie_coloc/{matched_*.tsv,pair_*_*.tsv,pair_*_LD.csv.gz/.npz,pair_summary.tsv}

### `data/susie_coloc/run_susie_coloc.R`
- Package path: `scripts/03_susie_coloc/run_susie_coloc.R` | R | 101 lines | 5256 bytes
- SHA-256: `6f921f0b514e831ba8f8117562bc61433d7a51bfcf2c44953b30086855aa04f8`
- Purpose: SuSiE fits (L=10, 95% coverage) + coloc.susie p12 grid for HCM-MTAG/pulse x LV/muscle; credible sets, PIPs, CS overlap
- Inputs: data/susie_coloc/pair_*.tsv + pair_*_LD.csv.gz
- Outputs: results/tables/{susie_coloc_hcm_pulse,susie_credible_sets_hcm_pulse,susie_cs_overlap_hcm_pulse}.tsv; data/susie_coloc/{susie_pips_all.tsv,susie_fit_*.rds}

### `data/susie_coloc/run_susie_sensitivity.R`
- Package path: `scripts/03_susie_coloc/run_susie_sensitivity.R` | R | 52 lines | 2950 bytes
- SHA-256: `2791ffdd2c73e3fb28711b6148816234f673574dff20f3de49719e42085c56c7`
- Purpose: SuSiE-coloc sensitivity: L, residual-variance estimation, HCM-MTAG effective-N scaling
- Inputs: data/susie_coloc/pair_*.tsv + pair_*_LD.csv.gz
- Outputs: results/tables/susie_coloc_sensitivity_hcm_pulse.tsv


## 04_editorial_hcmonly_noncardiac

### `data/editorial_fixes/prep_hcmonly.py`
- Package path: `scripts/04_editorial_hcmonly_noncardiac/prep_hcmonly.py` | Python | 159 lines | 8294 bytes
- SHA-256: `f736169be449c49a58f6684ec127f4985b8a43efb00b31597956927f7476d6d7`
- Purpose: Build HCM-only (GCST90435254) pair datasets + EUR LD matrices vs LV/muscle (same harmonisation as prep_datasets.py)
- Inputs: data/editorial_fixes/GCST90435254 region extract (generator missing, see docs/MISSING_COMPONENTS.md); QTD region files; EUR LD dosages
- Outputs: data/editorial_fixes/{matched_*.tsv,pair_HCMonly_*.tsv,pair_HCMonly_*_LD.csv.gz/.npz,pair_summary_hcmonly.tsv}

### `data/editorial_fixes/run_susie_hcmonly.R`
- Package path: `scripts/04_editorial_hcmonly_noncardiac/run_susie_hcmonly.R` | R | 33 lines | 3162 bytes
- SHA-256: `5c17e3db642daed4850e495117d62c2d4717c9e0a47708c2015c51b6811b8bc3`
- Purpose: SuSiE fits + coloc.susie p12 grid for HCM-only x LV/muscle (case fraction 5900/74259)
- Inputs: data/editorial_fixes/pair_HCMonly_*.tsv + LD matrices
- Outputs: results/tables/{susie_coloc_hcmonly,susie_credible_sets_hcmonly}.tsv; data/editorial_fixes/{susie_pips_hcmonly.tsv,susie_fit_*.rds}

### `data/editorial_fixes/noncardiac_coloc.py`
- Package path: `scripts/04_editorial_hcmonly_noncardiac/noncardiac_coloc.py` | Python | 52 lines | 3772 bytes
- SHA-256: `7cbcae1e8af23871968ad3d10d148d2891bd6873db2f546b6d4ff0cd37767d1a`
- Purpose: Non-cardiac tissue coloc.abf: 8 GTEx v8 leafcutter tissues (QTD000120/145/215/220/275/320/345/360) vs HCM-only/HCM-MTAG/pulse
- Inputs: eQTL Catalogue r7 QTS000015 .cc.tsv.gz remote tabix; GWAS region extracts
- Outputs: results/tables/noncardiac_coloc_abf.tsv; data/editorial_fixes/{QTD*_junction_region.tsv,noncardiac_manifest.tsv}


## 05_verweij2018_exercise_hr

### `data/verweij2018/analyze_verweij.py`
- Package path: `scripts/05_verweij2018_exercise_hr/analyze_verweij.py` | Python | 45 lines | 2176 bytes
- SHA-256: `d2b7f379d8669b7976badd1b8e5ef0861f96828cf40bba5278754ce49f44a5ce`
- Purpose: Exercise heart-rate look-up (Verweij 2018, GCST005845-GCST005850): region extract + index/proxy effects (GRCh37)
- Inputs: data/verweij2018/{Hrinc,HRR10,HRR20,HRR30,HRR40,HRR50}.GWAS.Exericise.ECG.gz (download script missing)
- Outputs: data/verweij2018/{region_chr16_4150001_4400001_*.tsv,srl_lookup_raw.json}


## 06_strengthening_ancestry_ld

### `data/strengthening/ancestry_ld/extract_ancestry_ld.py`
- Package path: `scripts/06_strengthening_ancestry_ld/extract_ancestry_ld.py` | Python | 254 lines | 11470 bytes
- SHA-256: `f0fcb4eb32e6fb4315d3fbae390c6cc00621b91ffdf952b1c4d908fbc03e172f`
- Purpose: Extract AFR/EAS/SAS (+EUR validation) dosages for EUR pair variant sets from same 1000G high-coverage VCF
- Inputs: 1000G chr16 VCF; phase-3 panel; existing EUR pair files
- Outputs: data/strengthening/ancestry_ld/{dosages_*.npz,union_variants.tsv,variant_af_by_ancestry.tsv,index_proxy_r2.tsv,extraction_info.json,vcf_header.txt}

### `data/strengthening/ancestry_ld/prep_ancestry_pairs.py`
- Package path: `scripts/06_strengthening_ancestry_ld/prep_ancestry_pairs.py` | Python | 96 lines | 5211 bytes
- SHA-256: `acfc37c9de8d63245ea3a73b3ec4080dfa1eaf9215009653c426035ec3070424`
- Purpose: Ancestry-LD pair datasets: prune ancestry MAF<0.01, swap LD matrix/AF, summary statistics untouched
- Inputs: EUR pair files; dosages_*.npz
- Outputs: data/strengthening/ancestry_ld/{pair_*_*.tsv,pair_*_LD.csv.gz/.npz,dropped_*.tsv,pair_summary_ancestry.tsv}

### `data/strengthening/ancestry_ld/run_susie_ancestry.R`
- Package path: `scripts/06_strengthening_ancestry_ld/run_susie_ancestry.R` | R | 152 lines | 8006 bytes
- SHA-256: `43cdb92c59c5c0636229dd53c52b0a21a7cf4a5637703c911b2f7fa99d1827e2`
- Purpose: SuSiE-coloc under AFR/EAS/SAS LD, settings identical to EUR runs; records fit failures
- Inputs: Ancestry pair files + LD matrices
- Outputs: data/strengthening/ancestry_ld/{susie_coloc_ancestry_raw,susie_credible_sets_ancestry,susie_pips_ancestry,susie_fit_summary_ancestry}.tsv, susie_fit_*.rds, fit_failed_*.txt

### `data/strengthening/ancestry_ld/assemble_results.py`
- Package path: `scripts/06_strengthening_ancestry_ld/assemble_results.py` | Python | 104 lines | 5070 bytes
- SHA-256: `ef77fea708acc2524618e11186c5b8118739616679fa8f33571564246e1f6646`
- Purpose: Assemble ancestry_ld_susie_coloc.tsv (AFR/EAS/SAS + EUR reference rows) and stage manifest
- Inputs: susie_coloc_ancestry_raw.tsv; pair_summary_ancestry.tsv; EUR susie tables; extraction_info.json
- Outputs: results/tables/ancestry_ld_susie_coloc.tsv; data/strengthening/ancestry_ld/manifest.tsv


## 07_strengthening_negcontrols_gtexv10

### `data/strengthening/negcontrols_gtexv10/range_file.py`
- Package path: `scripts/07_strengthening_negcontrols_gtexv10/range_file.py` | Python | 44 lines | 2102 bytes
- SHA-256: `87b191ef5d336d0bc0127d703ed37ccde87a17076a4678045415ec5f2dcab229`
- Purpose: Library: seekable read-only file over HTTP Range requests (for remote parquet)
- Inputs: HTTP URL
- Outputs: In-memory file object (no file output)

### `data/strengthening/negcontrols_gtexv10/gtex_v10_sqtl.py`
- Package path: `scripts/07_strengthening_negcontrols_gtexv10/gtex_v10_sqtl.py` | Python | 202 lines | 11890 bytes
- SHA-256: `fcf8d71ba153e7b504f403241ae5ce2b8ab3d2fd089ea0b6ebd0f32b30382bb8`
- Purpose: GTEx v10 sQTL replication via eQTL Catalogue r8 (QTS000015=GTEx_v10, QTD000260/QTD000285 leafcutter parquet, range-extracted); coloc.abf vs HCM-only/pulse
- Inputs: eQTL Catalogue r8 .cc.parquet; r7 region files; GWAS region extracts; GTEx Portal probes
- Outputs: results/tables/{gtex_v10_coloc,gtex_v10_junction_effects}.tsv; QTD*_r8_GTExv10_cc_chr16_region.tsv; dataset_metadata_r8.tsv; manifest_gtexv10.tsv; extract_info.json

### `data/strengthening/negcontrols_gtexv10/neg_controls_gene_symbols.py`
- Package path: `scripts/07_strengthening_negcontrols_gtexv10/neg_controls_gene_symbols.py` | Python | 146 lines | 8428 bytes
- SHA-256: `bed2b723fb319b2c450ad95636c45eb9bb2175a082a7ffc789ad3cca4bc9fafb`
- Purpose: Negative controls with gene symbols: top-3 non-SRL leafcutter junctions per tissue (LV/muscle/tibial artery QTD000260/285/145), coloc.abf vs HCM-only/pulse, Ensembl symbol annotation
- Inputs: eQTL Catalogue r7 region files (+ remote QTD000145); GWAS region extracts; Ensembl REST
- Outputs: results/tables/negative_controls_gene_symbols.tsv; QTD000145_cc_chr16_region.tsv; ensembl_gene_annotation.json; manifest_negcontrols.tsv


## 08_strengthening_replication_multiplicity

### `data/strengthening/replication_multiplicity/search_gwascatalog.py`
- Package path: `scripts/08_strengthening_replication_multiplicity/search_gwascatalog.py` | Python | 59 lines | 3298 bytes
- SHA-256: `82e223fd36ceb6bc5e9464f32fe97b045afdf0c248c5eea8fb35e5fe361b4b50`
- Purpose: GWAS Catalog v2 replication-candidate search (HCM / heart-rate / pulse / resting HR traits)
- Inputs: GWAS Catalog REST API v2
- Outputs: replication_candidates_raw.tsv; search_log.tsv; gwascat_*_page*.json (all in stage folder)

### `data/strengthening/replication_multiplicity/annotate_candidates.py`
- Package path: `scripts/08_strengthening_replication_multiplicity/annotate_candidates.py` | Python | 56 lines | 5821 bytes
- SHA-256: `b0422693433c5526c59ccfd6c6233adf5d03305f6db52662e82c0d5b9e2a85cb`
- Purpose: Annotate replication candidates for independence/suitability (conservative rules + manual shortlist overrides)
- Inputs: replication_candidates_raw.tsv
- Outputs: replication_candidates_annotated.tsv

### `data/strengthening/replication_multiplicity/run_replication.py`
- Package path: `scripts/08_strengthening_replication_multiplicity/run_replication.py` | Python | 132 lines | 7952 bytes
- SHA-256: `aa18c0035de5367043035f4edb25d8a4716459c9472f28d480f1190dd2450a4c`
- Purpose: Independent replication look-up + coloc.abf vs LV junction: GCST90477899/GCST90477900/GCST90018641/GCST90278636/GCST90296096 harmonised region extraction
- Inputs: GWAS Catalog FTP harmonised files (URLs in script); QTD000260 region file
- Outputs: {acc}_chr16_3956754_4456754_harmonised.tsv; replication_lookup.tsv; replication_coloc_lv.tsv; replication_manifest.tsv

### `data/strengthening/replication_multiplicity/denhoed_chunked.py`
- Package path: `scripts/08_strengthening_replication_multiplicity/denhoed_chunked.py` | Python | 88 lines | 5682 bytes
- SHA-256: `0a889672f9346056e1ddccb7fc3f1a364f32456adf8be6d0f16c6c55a9b904fd`
- Purpose: den Hoed GCST001969: chunked download (no .tbi), region extract, look-up, coloc.abf vs LV; appends to replication TSVs
- Inputs: GWAS Catalog FTP GCST001969 harmonised file; QTD000260 region file
- Outputs: GCST001969 region extract; appended replication_lookup/replication_coloc_lv/replication_manifest.tsv

### `data/strengthening/replication_multiplicity/replication_meta.py`
- Package path: `scripts/08_strengthening_replication_multiplicity/replication_meta.py` | Python | 31 lines | 1669 bytes
- SHA-256: `25639581c96f92e2fe86b7ead950139b908cf377eaae1279c93abf53e5a13fd7`
- Purpose: IVW meta-analysis of HCM replication look-ups + power at primary effects (MVP shared-controls caveat in header)
- Inputs: replication_lookup.tsv
- Outputs: replication_hcm_meta.tsv

### `data/strengthening/replication_multiplicity/multiplicity.py`
- Package path: `scripts/08_strengthening_replication_multiplicity/multiplicity.py` | Python | 74 lines | 4392 bytes
- SHA-256: `17fef0878f6adb4b453661279d30893a6052468c29449073269e70b065aeafc1`
- Purpose: Formal multiplicity context: screening (28) and expanded (47) look-up families, Bonferroni/BH; reads screening grid for counts (does NOT generate it)
- Inputs: results/tables/gwascatalog_srl_lookup.tsv + screening_grid_supplement.tsv; data/verweij2018/srl_lookup_raw.json; hard-coded HCM-only/Evangelou/QRS look-ups in script
- Outputs: results/tables/multiplicity_context.tsv


## 09_figures_and_packages/manuscript

### `manuscript/make_figures.py`
- Package path: `scripts/09_figures_and_packages/manuscript/make_figures.py` | Python | 328 lines | 16931 bytes
- SHA-256: `4792be86304841ef02d033babe532a465e604669cbe0a801baf9e98001fc7ebc`
- Purpose: Figures 1-4 + Supplementary Fig. S1, colour + true greyscale, 300 dpi (final-audit redraw)
- Inputs: Region extracts; results/tables TSVs; EUR LD dosages; Ensembl SRL exon coordinates hard-coded from ensembl_SRL_gene.json (fetch script missing)
- Outputs: manuscript/figures/fig{1..4}*.png (+greyscale); supplementary figS1 PNGs


## 09_figures_and_packages/package_2026-12-19

### `manuscript/package_2026-12-19/make_figures.py`
- Package path: `scripts/09_figures_and_packages/package_2026-12-19/make_figures.py` | Python | 328 lines | 16931 bytes
- SHA-256: `4792be86304841ef02d033babe532a465e604669cbe0a801baf9e98001fc7ebc`
- Purpose: Byte-identical copy of manuscript/make_figures.py retained in submission package folder
- Inputs: As manuscript/make_figures.py
- Outputs: As manuscript/make_figures.py


## 09_figures_and_packages/package_word_2026-12-19_source

### `manuscript/package_word_2026-12-19/source/make_figures_600dpi.py`
- Package path: `scripts/09_figures_and_packages/package_word_2026-12-19_source/make_figures_600dpi.py` | Python | 328 lines | 16924 bytes
- SHA-256: `475aea875b21e5c926c4c1ea2afe248335c2354cf9bcad4f7ba9101c524f57cc`
- Purpose: 600-dpi variant of make_figures.py (Figures 1-4 + Fig. S1, colour + greyscale PNG; TIFF conversion script missing)
- Inputs: As manuscript/make_figures.py
- Outputs: package_word_2026-12-19/figures/*.png (+greyscale); supplementary_data/figS1*.png


## 09_figures_and_packages/manuscript

### `manuscript/build_package.py`
- Package path: `scripts/09_figures_and_packages/manuscript/build_package.py` | Python | 164 lines | 8075 bytes
- SHA-256: `af7cb14d40fce8f8e49c9307c1cf9d0855b53d54b39fe670e3e91d7c348064d0`
- Purpose: EJHG submission-package builder (figures, title page, highlights, tables.xlsx, supplementary_tables.xlsx, ZIP). WARNING in header: pre-audit sources, do not rerun
- Inputs: Manuscript .md sources; region extracts; results/tables TSVs
- Outputs: Submission package folder + ZIP (pre-audit; superseded)


## 09_figures_and_packages/package_2026-12-19

### `manuscript/package_2026-12-19/build_package.py`
- Package path: `scripts/09_figures_and_packages/package_2026-12-19/build_package.py` | Python | 164 lines | 8075 bytes
- SHA-256: `af7cb14d40fce8f8e49c9307c1cf9d0855b53d54b39fe670e3e91d7c348064d0`
- Purpose: Byte-identical copy of manuscript/build_package.py retained in package folder (same do-not-rerun warning)
- Inputs: As manuscript/build_package.py
- Outputs: As manuscript/build_package.py


## 10_manuscript_build_forensic

### `manuscript/forensic_audit_2026-12-19/build_forensic.py`
- Package path: `scripts/10_manuscript_build_forensic/build_forensic.py` | Python | 224 lines | 20504 bytes
- SHA-256: `1d94e1fa390b7be3af081b6dff5e4a540a212dee0085d0e76aa4c357aed2e9a7`
- Purpose: Apply forensic-audit text edits to EJHG manuscript .md; build clean revised .docx
- Inputs: manuscript/manuscript_ejhg_2026-12-19.md
- Outputs: manuscript_revised_2026-12-19.md; 01_manuscript_clean_revised.docx

### `manuscript/forensic_audit_2026-12-19/build_deliverables.py`
- Package path: `scripts/10_manuscript_build_forensic/build_deliverables.py` | Python | 120 lines | 12740 bytes
- SHA-256: `22b0b5e34e6fb4be746d29c21901aab7c0fada4720aa29e8ced1c4b53b4eb420`
- Purpose: Build forensic deliverables (comparison, audit report, change log, checklist .md/.docx), copy supplementary package, QC checks, ZIP. Copies (does not regenerate) supplementary_information.docx/.pdf and tables.xlsx
- Inputs: build_forensic.py converter; package_word_2026-12-19 supplementary files; manuscript_ejhg_supplement_2026-12-19.md
- Outputs: 02/04/05/06 .docx + .md sources; supplementary_package/; qc_second_pass.txt; SRL_forensic_audit_package_2026-12-19.zip
