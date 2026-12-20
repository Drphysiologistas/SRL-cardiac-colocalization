#!/usr/bin/env python3
"""Annotate replication candidates for independence/suitability.
Primary: HCM GCST90435254/57/60 (Tadros, PMID 39966646; 7 strata: HCMR,
Canadian, Netherlands, Genomics England, Royal Brompton, Italian, BRRD;
MTAG adds UKB cardiac MRI). Pulse GCST90691730 (Pan-UKB, UKB field 102).
Rules are conservative and stated per row; manual overrides for shortlist."""
import pandas as pd
from pathlib import Path
OUT=Path(__file__).parent
df=pd.read_csv(OUT/"replication_candidates_raw.tsv",sep="\t",dtype=str).fillna("")
MANUAL={
 "GCST90477899":("SELECTED","MVP EUR PheCode HCM; US veterans, not among Tadros 7 strata; independent of HCM-only. Same MVP cohort already used in manuscript for HR/SBP screening, HCM trait itself new."),
 "GCST90477900":("SELECTED","As GCST90477899 (other HCM PheCode; cases largely disjoint, controls shared)."),
 "GCST90018641":("SELECTED","BioBank Japan HCM (Sakaue et al.); EAS, no overlap with Tadros strata; low case count (383) limits power; deletion AF ~0.19 in EAS vs ~0.49 EUR."),
 "GCST90296096":("SELECTED","UKB HCM (Ning et al.); independent of HCM-only strata, but UKB participants overlap pulse primary and MTAG LV-MRI subset; 552 cases."),
 "GCST90278636":("SELECTED","Taiwan Biobank resting HR; independent of UKB pulse; EAS ancestry, deletion AF ~0.27."),
 "GCST001969":("SELECTED","den Hoed et al. 2013 heart-rate meta-analysis (CHARGE-era cohorts, pre-UKB); independent of UKB pulse."),
 "GCST007609":("EXCLUDE_overlap","UK Biobank resting HR (file ZhuZ_..._ukbb.bolt_460K); overlaps pulse primary UKB participants."),
 "GCST90018861":("EXCLUDE_overlap_uncertain","Cross-population HCM meta-analysis incl. European component (507 cases/489,220 controls, likely UKB/FinnGen-type biobanks) + BBJ; component overlap with Tadros/UKB cannot be excluded from Catalog metadata; BBJ-only GCST90018641 used instead."),
 "GCST90480147":("NOT_SELECTED_duplicate","MVP trans-ancestry version of GCST90477899 (EUR+AFR); EUR-only used to match QTL/LD ancestry; AFR-only version GCST90481987 has no full sumstats."),
 "GCST90480148":("NOT_SELECTED_duplicate","MVP trans-ancestry version of GCST90477900; see GCST90480147."),
 "GCST90436096":("NOT_SELECTED_small","UKB PheCode HCM (SAIGE), 131 cases; UKB overlap with pulse/MTAG; superseded by GCST90296096 (552 cases)."),
 "GCST90436097":("NOT_SELECTED_small","UKB PheCode HCM, 163 cases; see GCST90436096."),
 "GCST90726889":("NOT_SELECTED_small","Genes & Health exome-wide HCM, 114 cases, 1.45M variants (exome); index/proxy coverage uncertain, low power."),
 "GCST90727326":("NOT_SELECTED_small","Genes & Health exome-wide heart rate, N=31,180, 1.19M variants; independent of UKB but exome coverage of index/proxies uncertain and power below selected sets."),
 "GCST001778":("EXCLUDE_no_sumstats","Early HCM GWAS 174 cases; no full sumstats; cohort may feed later HCM consortia."),
 "GCST011211":("EXCLUDE_no_sumstats_overlap","Harper et al. HCM GWAS; cohorts overlap Tadros strata (HCMR/Royal Brompton era); no full sumstats."),
 "GCST011205":("EXCLUDE_no_sumstats_overlap","Harper et al. HCM MTAG; as GCST011211."),
 "GCST012101":("EXCLUDE_no_sumstats_overlap","Tadros-group HCM GWAS (2,780 cases) predating 2025 meta-analysis; cases subsumed in primary; no full sumstats."),
 "GCST012099":("EXCLUDE_no_sumstats_overlap","Sarcomere-negative subset of GCST012101; subsumed in primary."),
 "GCST012100":("EXCLUDE_no_sumstats_overlap","Sarcomere-positive subset of GCST012101; subsumed in primary."),
 "GCST90132261":("EXCLUDE_no_sumstats","ICD-10 HCM, 363 cases; no full sumstats."),
}
def classify(r):
    acc,trait,pmid=r.accession,r.trait,r.pubmed_id
    if acc in MANUAL: return MANUAL[acc]
    if pmid=="39966646": return ("EXCLUDE_primary","Tadros et al. primary/sensitivity dataset.")
    if acc=="GCST90691730": return ("EXCLUDE_primary","Primary pulse dataset.")
    if pmid=="40968291": return ("EXCLUDE_overlap","Pan-UKB pulse, same UKB participants as primary (other ancestry/field subsets).")
    if "structural variant" in trait: return ("EXCLUDE_SV_only","Structural-variant analysis (324,821 variants); not SNP/indel summary statistics for index/proxies; UKB-based.")
    if "CNV" in trait or "Gene-based" in trait: return ("EXCLUDE_CNV_genebased","CNV/gene-based burden model; not SNP-level sumstats; UKB-based.")
    if r.full_summary_stats_available!="True":
        return ("EXCLUDE_no_sumstats","No full summary statistics in GWAS Catalog.")
    if "UKB data field" in trait or "UKB" in trait:
        return ("EXCLUDE_overlap","UK Biobank pulse/HR; overlaps primary pulse participants.")
    if "heart rate (HR," in trait:
        return ("NOT_SELECTED_MVP_already_screened","MVP HR trait; EUR mean/maximum already in screening grid (GCST90476338/34); other ancestry/mean-min-max variants are same MVP cohort, not independent replication of pulse beyond what manuscript already reports.")
    if "beta blockers" in trait: return ("EXCLUDE_trait","Heart-rate response to beta blockers; not resting pulse/HR.")
    if "Childhood" in trait: return ("NOT_SELECTED","Childhood heart rate; different life stage, not selected.")
    if trait in ("Pulse rate","Resting heart rate","Heart rate"):
        return ("NOT_SELECTED_small_or_uncertain","Full sumstats but small N and/or cohort independence not verified from Catalog metadata; larger verified independent sets selected.")
    return ("NOT_SELECTED","Not a resting pulse/HR or HCM replication trait, or not selected; see trait column.")
df[['verdict','independence_note']]=df.apply(lambda r:pd.Series(classify(r)),axis=1)
df.to_csv(OUT/"replication_candidates_annotated.tsv",sep="\t",index=False)
print(df.verdict.value_counts().to_string())
print(df[df.verdict=="SELECTED"][['accession','trait','initial_sample_size']].to_string(index=False))
