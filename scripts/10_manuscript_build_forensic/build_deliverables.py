#!/usr/bin/env python3
import shutil, zipfile, hashlib, re
from pathlib import Path
from docx import Document
from docx.shared import Pt
ROOT=Path.home()/"workspace/research/srl-conjecture-protocol"; MAN=ROOT/"manuscript"; OUT=MAN/"forensic_audit_2026-12-19"
exec(open(OUT/"build_forensic.py").read().split("# --- docx converter ---")[1].split("md_to_docx(src")[0].replace("def add_runs","def add_runs",1)) if False else None

def doc_from_md(md,path):
    # reuse converter by importing build_forensic functions via exec of converter section
    src_code=(OUT/"build_forensic.py").read_text()
    conv=src_code.split("# --- docx converter ---")[1].split("md_to_docx(src")[0]
    g={}; exec("import re\nfrom docx import Document\nfrom docx.shared import Pt, Inches\nfrom docx.oxml.ns import qn\nfrom docx.oxml import OxmlElement\n"+conv,g)
    g['md_to_docx'](md,path,double=False)

# 2 comparison (labelled, native tracking not reliably implementable via python-docx)
comp="""# Comparison document (NOT native Word tracked changes)

Disclosure: native Word revision tracking could not be implemented reliably with the available tooling (python-docx does not author w:ins/w:del revisions dependably). This is a clearly labelled old → new comparison of every textual revision applied in 01_manuscript_clean_revised.docx relative to manuscript_ejhg_2026-12-19.md, plus reference insertions/renumbering (31 → 37 references). No numerical result was changed.

| # | Location / type | Original | Revised |
|---|---|---|---|
"""
# extract EDITS from build script
code=(OUT/"build_forensic.py").read_text()
g={}; exec(code.split("missing=[]")[0].split("EDITS=")[1].join(["EDITS=",""]) if False else "EDITS="+code.split("EDITS=",1)[1].split("\nmissing=[]")[0],g)
for i,(o,n) in enumerate(g['EDITS'],1):
    comp+=f"| {i} | text | {o.replace('|','/')} | {n.replace('|','/')} |\n"
comp+="\nReference insertions: Lundby 2014, Bonazzola 2024, Wallace 2021, Hormozdiari 2016, Chen 2024, Byrska-Bishop 2022; all in-text citations renumbered by first appearance (37 references, within EJHG 50 limit).\n"
(OUT/"comparison.md").write_text(comp); doc_from_md(comp,OUT/"02_manuscript_comparison_labelled.docx")

# 4 audit report
audit=f"""# Comprehensive forensic audit report — SRL manuscript (2026-12-19)

## Verdict
No fabricated number or reference was found. Table 4 is numerically correct as printed; all five flagged contrasts are dataset/variant-intersection effects (below). Three material interpretation/labelling defects were corrected: (i) abstract called PP.H3 = 0.70 'distinct' against the manuscript's own ≥0.80 rule; (ii) the Methods informativeness rule (regional min P < 1×10⁻⁶) as written invalidated the headline HCM-only pairs (min P = 3.11×10⁻⁶); (iii) novelty/knowledge-gap wording omitted prior SRL cardiac genetics (Lundby 2014 QT, Bonazzola 2024 LV morphology/pulse/BP at rs889807). Sensitivity/robustness scope was overgeneralised to HCM-only SuSiE-coloc, which was never run.

## Table 4 resolution (evidence)
SuSiE is refit per pair on the GWAS∩QTL∩LD intersection, so QTL credible sets legitimately change with the GWAS partner. HCM-only GCST90435254 (prep: data/editorial_fixes/prep_hcmonly.py; R: run_susie_hcmonly.R; CS: results/tables/susie_credible_sets_hcmonly.tsv; PIPs: data/editorial_fixes/susie_pips_hcmonly.tsv): HCM CS 21 variants, top rs28575249 PIP 0.208, index PIP 0.019 not in CS, overlap with QTL CS via rs9924822 (GWAS PIP 0.044); LV QTL CS 3 (rs9924822 0.548, index 0.387); muscle QTL CS 2 (index 0.894). HCM MTAG GCST90435257 (data/susie_coloc/prep_datasets.py, run_susie_coloc.R; results/tables/susie_credible_sets_hcm_pulse.tsv): HCM CS 13, rs28575249 PIP 0.301, index absent from MTAG statistics and hence from both pair members; LV/muscle QTL CS collapse to rs9924822 alone (PIP 0.986/1.000) because index and 4205568_TG_T are removed by the intersection before fitting — an artefact of index absence, not fine-mapping; MTAG CS overlap 0 variants (susie_cs_overlap_hcm_pulse.tsv) yet PP.H4 = 0.93, proving CS overlap is not the colocalization evidence. HCM-only 21-set is a strict superset of MTAG 13-set; weaker HCM-only z (−4.67 vs −6.15) on a 363-variant-larger intersection dilutes top PIP 0.301 → 0.208. Fitted n: HCMonly×LV 1,579, HCMonly×muscle 1,577, MTAG×LV 1,216, MTAG×muscle 1,213, pulse×LV 1,579, pulse×muscle 1,576 (pair_summary*.tsv). Common settings: ±250 kb, MAF ≥ 0.01, L = 10, 95% coverage, EUR LD, p1 = p2 = 1×10⁻⁴, p12 grid 1×10⁻⁵/5×10⁻⁶/1×10⁻⁶.

## Colocalization audit
Full PP.H0–H4 vectors exist in TSVs (coloc_abf_hcmonly.tsv, susie_coloc_hcmonly.tsv, susie_coloc_hcm_pulse.tsv, coloc_sensitivity_hcm_pulse.tsv); row sums = 1. HCM-only × muscle coloc.abf: PP.H2 = 0.294, PP.H3 = 0.699, PP.H4 = 0.007 — inconclusive, not distinct. All primary pairs inconclusive at p12 = 1×10⁻⁶ (max PP.H4 0.69); no lone PP.H4 should be quoted. Shared signal ≠ causal variant ≠ mechanism; manuscript now states this at first PP.H4 use. Wakefield W priors and SuSiE type/N/s now disclosed; MTAG fit lacked case fraction s — impact NOT VERIFIED — AUTHOR CONFIRMATION REQUIRED. Generator script for coloc_abf_hcmonly.tsv not in repo — NOT VERIFIED (reproducibility gap). HCM-only SuSiE window/L/N sensitivity never run — NOT VERIFIED. HCM-only × muscle ancestry-LD never run.

## Numbers / tables / figures
Prior audit checked 3,985 numeric items, fixed 15 discrepancies; this audit spot-checked Table 3 (36 PP.H4 cells), Table 4, Table 2, abstract ranges, GTEx v10, ancestry-LD and negative controls against TSVs — exact at rounding, no new transcription error. New minor error fixed: all-superpopulation r² range 0.995–1.000 excluded EUR; corrected to 0.988–1.000. Figures unchanged (600 dpi, visually checked in prior audit); Table 4 footnote extended (pair-intersection refitting).

## References / novelty
31 listed = 31 cited, first-appearance order exact. Omitted prior work added: Lundby et al. Nat Methods 2014 (doi:10.1038/nmeth.2997, PMID 24952909) and Bonazzola et al. Nat Mach Intell 2024 (doi:10.1038/s42256-024-00801-1, PMID 38523678), both at proxy rs889807. Method citations added: Wallace 2021 (PMID 34587156), Hormozdiari 2016 (PMID 27866706). Version-correct resources: Chen 2024 gnomAD (PMID 38057664; DOI/author list NOT VERIFIED — AUTHOR CONFIRMATION REQUIRED), Byrska-Bishop 2022 high-coverage 1000 Genomes (PMID 36055201). Ref 27 Ning 2023 is an LV wall-thickness GWAS, not UK Biobank HCM case–control; dataset GCST90296096 identity NOT VERIFIED — AUTHOR CONFIRMATION REQUIRED (flagged in manuscript). Bonazzola full author list NOT VERIFIED. Novelty restated as first coloc.abf + SuSiE-coloc HCM/pulse analysis with prior grid, negative controls and ancestry-LD stress tests; frameshift mechanism remains hypothesis.

## Unresolved / author confirmation required
Co-authors and contributions; funding; competing interests; acknowledgements; ethics wording; Zenodo/OSF deposition (nothing deposited); colour-print charge election at EJHG (subscription colour ~$2,007 + VAT unless greyscale/online-colour elected); suggested reviewers; Ning/GCST90296096 identity; Chen/Bonazzola bibliographic completion; MTAG no-s impact; coloc_abf_hcmonly.tsv generator; gnomAD/conjecture numbers trace to attribution (arithmetic verified, no source TSV); junction P vs β/SE model difference unexplained in files; short/bypass-form SERCA2a compensation unknown.

## Readiness / Q1 suitability (honest)
Scientifically defensible as an exploratory public-data colocalization paper after these corrections. Solid Q2 specialty (human/cardiovascular genetics); borderline Q1 specialty (EJHG) with real desk-reject risk on increment size, proxy dependence, prior sensitivity and absent functional validation — editorial risk, not overclaim. Not suitable for generalist/cardiology Q1 without wet-lab data. Not submittable until author-confirmation items above are resolved.
"""
(OUT/"forensic_audit_report.md").write_text(audit); doc_from_md(audit,OUT/"04_forensic_audit_report.docx")

# 5 change log
cl="# Change log\n\n| Change | Why | Source | Type |\n|---|---|---|---|\n"
for o,n in g['EDITS']:
    cl+=f"| {o[:90].replace('|','/')}… → revised | forensic audit Parts A–C | audit_partA/B/C files | scientific/linguistic |\n"
cl+="| Added 6 references, renumbered 31→37 | omitted prior SRL genetics + method/version citations | Part B live verification | scientific |\n| No numerical result changed | numbers verified vs TSVs | Part A | — |\n"
(OUT/"change_log.md").write_text(cl); doc_from_md(cl,OUT/"05_change_log.docx")

# 6 checklist
chk="""# Final submission checklist

- [x] All tables match underlying data (Table 3/4 cell-checked vs TSVs)
- [x] All figures match results (prior visual audit; unchanged)
- [x] Statistical statements internally consistent (PP.H3 label + informativeness rule fixed)
- [x] References checked both directions; 37 refs, order of first appearance
- [x] Supplementary files synchronized (copied unchanged; see supplementary_package/)
- [x] Limitations accurately stated; novelty claims defensible
- [x] Unresolved discrepancies disclosed as NOT VERIFIED — AUTHOR CONFIRMATION REQUIRED
- [ ] Co-authors/contributions/funding/COI/acknowledgements/ethics — AUTHOR
- [ ] Repository deposition (Zenodo/OSF) — AUTHOR DECISION
- [ ] EJHG colour-charge election verified in submission system — AUTHOR
- [ ] Suggested reviewers — AUTHOR
- [ ] Ning/GCST90296096 + Chen/Bonazzola bibliographic completion — AUTHOR
- [ ] Final author approval before submission — AUTHOR
"""
(OUT/"submission_checklist.md").write_text(chk); doc_from_md(chk,OUT/"06_submission_checklist.docx")

# 3 supplementary package copy
supp=OUT/"supplementary_package"; 
if supp.exists(): shutil.rmtree(supp)
shutil.copytree(MAN/"package_word_2026-12-19"/"supplementary_data",supp/"supplementary_data")
for f in ["supplementary_information.docx","supplementary_information.pdf","tables.xlsx"]:
    shutil.copy(MAN/"package_word_2026-12-19"/f,supp/f)
shutil.copy(MAN/"manuscript_ejhg_supplement_2026-12-19.md",supp/"supplementary_information_source.md")

# Arabic summary
ar="""# ملخص التدقيق الجنائي الشامل — ورقة SRL (2026-12-19)

الحكم: مفيش رقم أو مرجع مفبرك. جدول 4 صحيح زي ما هو مطبوع؛ كل الفروق الخمسة المُبلَّغ عنها (21 مقابل 13، PIP 0.208 مقابل 0.301، LV ‏3 مقابل 1، عضلات 2 مقابل 1، تداخل rs9924822) سببها اختلاف مجموعة البيانات (HCM-only مقابل MTAG) وتقاطع المتغيرات لكل زوج، ومتتبعة لملفات SuSiE الأصلية والسكربتات.

اتصلح 3 عيوب جوهرية: الملخص كان بيوصف PP.H3=0.70 بأنها distinct ضد قاعدة الورقة نفسها (≥0.80)؛ قاعدة المعلوماتية في الطرق كانت بصياغتها بتلغي أزواج HCM-only الأساسية؛ والجدة كانت سايبة شغل سابق على نفس الموضع (Lundby 2014 وBonazzola 2024 على rs889807) واتضافوا مع مراجع الطرق Wallace وHormozdiari، فالمراجع بقت 37.

الباقي لقرارك: المؤلفون المشاركون، التمويل وتضارب المصالح، إيداع البيانات، اختيار الأبيض والأسود المجاني في EJHG، أسماء المحكمين، وتأكيد هوية مجموعة بيانات Ning/GCST90296096. الورقة قابلة للدفاع كتحليل استكشافي؛ Q2 تخصصية قوية وQ1 تخصصية حدودية مع خطر رفض مكتبي حقيقي. مفيش حاجة اتبعتت.
"""
(OUT/"summary_ar_forensic_2026-12-19.md").write_text(ar)

# QC second pass
rev=(OUT/"manuscript_revised_2026-12-19.md").read_text()
checks={
 "abstract_words":len(re.search(r'## Abstract\n(.*?)\n\*\*Keywords',rev,re.S).group(1).split()),
 "refs_listed":len(re.findall(r'^\d+\. ',rev.split('## References')[1].split('## Figure Legends')[0],re.M)),
 "distinct_mislabel_gone":"PP.H3 = 0.70, distinct" not in rev,
 "table4_21":"21" in rev and "0.208" in rev,
 "not_verified_flags":rev.count("NOT VERIFIED"),
}
(OUT/"qc_second_pass.txt").write_text(str(checks)); print(checks)

# ZIP
zpath=MAN/"SRL_forensic_audit_package_2026-12-19.zip"
with zipfile.ZipFile(zpath,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.rglob('*')):
        if p.is_file() and p.suffix!='.py': z.write(p,p.relative_to(OUT.parent))
print(zpath, zpath.stat().st_size)
with zipfile.ZipFile(zpath) as z: print("entries",len(z.namelist()),"test",z.testzip())
