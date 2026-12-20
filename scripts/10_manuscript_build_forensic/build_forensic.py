#!/usr/bin/env python3
import re, shutil, zipfile, hashlib, os
from pathlib import Path
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

ROOT=Path.home()/"workspace/research/srl-conjecture-protocol"
MAN=ROOT/"manuscript"; OUT=MAN/"forensic_audit_2026-12-19"
src=(MAN/"manuscript_ejhg_2026-12-19.md").read_text()
orig=src
# strip header comment
src=re.sub(r'^<!--.*?-->\s*','',src,flags=re.S)

EDITS=[
# title
("# Colocalization of sarcalumenin (*SRL*) splicing with hypertrophic cardiomyopathy and pulse rate at a common frameshift locus",
 "# Colocalization of *SRL* splicing signals with hypertrophic cardiomyopathy and pulse rate at a locus containing a common predicted frameshift"),
# abstract
("Sarcalumenin, encoded by *SRL*, stabilises the SERCA2a Ca²⁺ pump in cardiac and skeletal muscle.",
 "Sarcalumenin, encoded by *SRL*, stabilises the sarco/endoplasmic reticulum Ca²⁺-ATPase SERCA2a in mouse cardiac and skeletal muscle."),
("22.8% of gnomAD genomes carry two frameshifted copies.",
 "22.8% of gnomAD genomes are homozygous for the frameshifting reference allele."),
("The hypothesised chain — frameshift, reduced long-form sarcalumenin, SERCA2a destabilisation, impaired Ca²⁺ handling, and hence hypertrophic cardiomyopathy (HCM) susceptibility and higher pulse rate — is a hypothesis, not an established mechanism.",
 "The hypothesised chain (frameshift, reduced long-form sarcalumenin, SERCA2a destabilisation, impaired Ca²⁺ handling, higher HCM susceptibility and pulse rate) is unproven."),
("we colocalized GWAS signals (±250 kb) with GTEx v8 *SRL* leafcutter splicing QTLs",
 "we colocalized genome-wide association study (GWAS) signals (±250 kb) with Genotype-Tissue Expression (GTEx) v8 *SRL* leafcutter splicing quantitative trait loci (QTLs)"),
("(coloc.abf and SuSiE-coloc; shared: PP.H4 ≥ 0.80)",
 "(coloc.abf, approximate Bayes factors, and SuSiE-coloc, Sum of Single Effects colocalization; shared signal: posterior probability PP.H4 ≥ 0.80)"),
("The deletion allele (EUR r² = 0.993 with rs9924822) was associated with higher junction usage, lower pulse rate (P = 4.9×10⁻¹⁰) and, via the coupled proxy, lower HCM log-odds (P = 2.0×10⁻⁵; index null in a subset, P = 0.67).",
 "The deletion allele (European-ancestry r² = 0.993 with rs9924822) was associated with higher junction usage and lower pulse rate (P = 4.9×10⁻¹⁰); the coupled proxy rs9924822 C was associated with lower HCM log-odds (P = 2.0×10⁻⁵), whereas the index variant was null in the subset where present (P = 0.67)."),
("HCM × muscle was method-dependent (coloc.abf PP.H3 = 0.70, distinct; SuSiE-coloc PP.H4 = 0.76) and inconclusive without multi-trait analysis;",
 "HCM × skeletal muscle was method-dependent and inconclusive (PP.H3 = 0.70; SuSiE-coloc PP.H4 = 0.76);"),
("all pairs were inconclusive at the most stringent prior.",
 "all primary pairs were inconclusive at the most stringent prior."),
# intro rationale / novelty
("where it interacts with the sarco/endoplasmic reticulum Ca²⁺-ATPase SERCA2a and prolongs the pump's half-life.<sup>1,2</sup>",
 "where it interacts with the sarco/endoplasmic reticulum Ca²⁺-ATPase SERCA2a; in cell and pressure-overload systems sarcalumenin prolongs the pump's half-life.<sup>1,2</sup>"),
("Human variation reducing long-form sarcalumenin could therefore modify cardiac Ca²⁺ handling, particularly under sustained load, but whether such variation exists at appreciable frequency, and whether it tracks with human cardiac phenotypes, is unknown.",
 "Human variation reducing long-form sarcalumenin could therefore modify cardiac Ca²⁺ handling, particularly under sustained load. Associations at this locus with QT interval,<sup>NEW_LUNDBY</sup> left-ventricular morphology, pulse rate and blood pressure<sup>NEW_BONAZZOLA</sup> were already known; what was unknown is whether a common predicted frameshift explains them. Whether the short form, or the predicted 857-residue bypass form, also interacts with SERCA2a and could compensate for reduced long-form sarcalumenin is not established, so the knockout phenotype cannot be assumed for isoform-specific reduction, and none of the mouse studies is a hypertrophic cardiomyopathy model."),
("a common one-base deletion (rs58255304) restores the full-length 932-residue long form, while splicing that bypasses the frameshift yields a shortened 857-residue form (protein lengths are predictions).<sup>4</sup>",
 "a common one-base deletion (rs58255304) is predicted to restore the reading frame and permit a 932-residue long form, while splicing that bypasses the frameshift is predicted to yield a shortened 857-residue form; neither protein has been quantified by genotype in human heart.<sup>4</sup>"),
("The frameshifted allele is common: 22.8% of gnomAD genomes (17,298/75,984) carry two copies,",
 "The frameshifting reference allele is common: 22.8% of gnomAD genomes (17,298/75,984) are homozygous for it,"),
("No colocalization analysis allowing multiple causal signals (SuSiE-coloc) has been reported for this locus, and Open Targets ECAVIAR posteriors are not interchangeable with coloc.abf/SuSiE-coloc posteriors.",
 "Open Targets eCAVIAR colocalization of cardiac signals with *SRL* long-form-exon usage has been reported;<sup>4,NEW_HORMOZDIARI</sup> eCAVIAR posteriors are not interchangeable with coloc.abf/SuSiE-coloc posteriors. We are not aware of a multiple-causal-signal colocalization analysis (SuSiE-coloc)<sup>NEW_WALLACE</sup> of HCM and pulse-rate signals against *SRL* splicing QTLs with negative controls."),
("After exploratory screening of cardiac trait families, hypertrophic cardiomyopathy (HCM) and pulse rate were specified as primary traits on 19 December 2026, after screening;",
 "After exploratory screening of cardiac trait families, HCM and pulse rate were specified as primary traits on 19 December 2026; left ventricle is the proposed causal tissue for HCM, skeletal muscle is an expressing-tissue comparator, and pulse rate is a systemic trait whose sharing would support a shared variant, not a ventricular mechanism for pulse."),
# methods fixes
("Frequencies were re-derived from gnomAD r4 <sup>6</sup>, reproducing the conjecture values.",
 "Frequencies were re-derived from gnomAD r4,<sup>6,NEW_CHEN</sup> reproducing the conjecture values."),
("1000 Genomes high-coverage genotypes (503 EUR unrelated samples;",
 "1000 Genomes high-coverage genotypes<sup>NEW_BYRSKA</sup> (503 EUR unrelated samples;"),
("UK Biobank HCM <sup>27</sup>",
 "UK Biobank HCM record GCST90296096 <sup>27</sup> [NOT VERIFIED — AUTHOR CONFIRMATION REQUIRED: cited paper is an LV wall-thickness GWAS; confirm dataset identity]"),
("Shared signal: PP.H4 ≥ 0.80; distinct: PP.H3 ≥ 0.80; pairs interpreted only if regional minimum P < 1×10⁻⁶ in both datasets.",
 "PP.H4 is the posterior probability that the two traits share a causal variant for the signal tested; PP.H3 denotes distinct causal variants; neither identifies which variant is causal. Shared signal: PP.H4 ≥ 0.80; distinct: PP.H3 ≥ 0.80. Screening and replication pairs were interpreted only if regional minimum P < 1×10⁻⁶ in both datasets; the primary HCM-only pairs are an explicit exception (HCM regional minimum P = 3.1×10⁻⁶), retained because HCM was a specified primary trait, and their weaker GWAS signal is a stated limitation."),
("At ~1,200–2,100 variants per pair, p12/p1 = 0.1 encodes a 10% prior that a causal variant is shared;",
 "At ~1,200–2,100 variants per pair, p12/p1 = 0.1 encodes an approximately 10% conditional prior that a variant causal for one trait is shared;"),
("Sensitivity varied window (±250/100/50 kb), SuSiE L, residual-variance estimation and HCM N scaling.",
 "Sensitivity varied window (±250/100/50 kb), SuSiE L, residual-variance estimation and HCM N scaling for the MTAG and pulse pairs; for HCM-only pairs only coloc.abf window sensitivity was run [HCM-only SuSiE sensitivity NOT VERIFIED — not run]. Wakefield priors were W = 0.2² for HCM log-odds and 0.15² otherwise. SuSiE inputs: HCM-only type = case–control with case fraction 5,900/74,259; MTAG type = case–control, effective N = 28,106, without a case fraction [impact NOT VERIFIED — AUTHOR CONFIRMATION REQUIRED]. Per-variant sample sizes in HCM-only statistics vary (index n = 11,935); analyses treat β/SE as arising from one sample, so precision differences are carried by the standard errors."),
# results
("LD with rs9924822 is high in all superpopulations (r² = 0.995–1.000), whereas rs889807 coupling varies (AFR r² = 0.273).",
 "LD with rs9924822 is high in all superpopulations examined (r² = 0.988–1.000), whereas rs889807 coupling varies (AFR r² = 0.267–0.273 by panel)."),
("so sharing is specific to the *SRL* junction in these files, not a generic property of strong sQTLs in the window.",
 "so sharing was not seen for the negative-control junctions tested and is not a generic property of the strong sQTLs examined in the window."),
("so the tissue contrast is not a v8 artefact.",
 "so the tissue contrast was also seen in v10, whose donors overlap v8."),
("collapse reflects SuSiE fragmentation under mismatched LD",
 "collapse coincided with SuSiE fragmentation under mismatched LD"),
# discussion
("robust to window and model settings;",
 "unchanged by window choice where tested;"),
("long-form loss would be expected to destabilise SERCA2a, impair Ca²⁺ reuptake and plausibly raise HCM susceptibility.<sup>1,2,3</sup>",
 "if the reference allele reduces long-form sarcalumenin in human cardiomyocytes and the short/bypass forms do not compensate, SERCA2a destabilisation and impaired Ca²⁺ reuptake would be plausible by analogy with mouse deficiency;<sup>1,2,3</sup> a specific link from impaired reuptake to hypertrophy, rather than to diastolic dysfunction or heart failure, remains to be shown."),
("Pulse, QRS and plasma peptide associations <sup>30</sup> are compatible with a cardiac correlate, but broader molecular sharing is not cardiac-specific, so a broadly active splicing effect with cardiac readout is the defensible framing.",
 "Pulse, QRS<sup>15</sup> and plasma peptide<sup>30</sup> associations are compatible with a cardiac correlate, but broader molecular sharing is not cardiac-specific, so the defensible framing is a splicing signal that is not demonstrably cardiac-specific, with cardiac trait sharing in left ventricle."),
("Our analysis reproduces the conjecture's frequencies and QRS colocalization, extends it with multiple-signal colocalization, and adds HCM/pulse sharing, negative controls and an honest exercise null.",
 "Our analysis reproduces the conjecture's frequencies and QRS colocalization and adds the first coloc.abf and SuSiE-coloc analysis of HCM (HCM-only and MTAG) and pulse-rate signals against *SRL* splicing QTLs in left ventricle and skeletal muscle, with prior-sensitivity, negative-control and cross-ancestry-LD stress tests and an exercise null; pulse-rate association, HCM-MTAG association and eCAVIAR sharing predate this work.<sup>NEW_LUNDBY,NEW_BONAZZOLA,4</sup>"),
("an allele carried in two frameshifted copies by 22.8% of gnomAD genomes (52.3% East Asian, 6.2% African ancestry) would be among the most common functional cardiac variants known",
 "an allele homozygous in 22.8% of gnomAD genomes (52.3% East Asian, 6.2% African ancestry) would be a very common candidate functional cardiac variant"),
("plasma assays conflict,<sup>30</sup>",
 "plasma assays conflict as reported in the conjecture,<sup>4</sup>"),
("muscle inconclusive without MTAG) and pulse rate,",
 "skeletal muscle inconclusive) and pulse rate,"),
("the frameshift mechanism remains a well-supported hypothesis, not an established cause.",
 "the frameshift mechanism remains a coherent, testable hypothesis with supportive colocalization at the primary prior, not an established cause."),
("The hypothesised exercise phenotype was null.",
 "The exercise phenotype closest to the mouse training rationale was null, albeit with limited power."),
# table 4 footnote
("\\* Index absent from HCM MTAG summary statistics, hence from both members of MTAG pairs.",
 "\\* Index absent from HCM MTAG summary statistics, hence from both members of MTAG pairs. QTL credible sets are refit on each pair's variant intersection, so QTL set size is not a tissue property; MTAG pairs exclude the index variant and 4205568_TG_T before fitting. CS, credible set."),
]

EDITS += [
("in mouse cardiac and skeletal muscle.","in mouse muscle."),
("Using only public summary statistics, we colocalized","Using public summary statistics, we colocalized"),
("Negative controls showed no sharing; exercise heart-rate traits showed no convincing association.","Negative controls showed no sharing; exercise heart-rate traits were null."),
("A candidate-discovery catalogue proposed that the reference allele at rs58255304 frameshifts the long form of sarcalumenin, whereas a common deletion restores it;",
 "A candidate-discovery catalogue proposed that the rs58255304 reference allele frameshifts long-form sarcalumenin and a common deletion restores it;"),
("Primary traits, specified after exploratory screening, were HCM (HCM-only, 5,900 cases/68,359 controls) and pulse rate (N = 396,667).",
 "Primary traits, specified after screening, were HCM (5,900 cases/68,359 controls) and pulse rate (N = 396,667)."),
("pulse sharing was supported in both tissues (PP.H4 = 0.86–0.96 across both methods, primary prior); all primary pairs were inconclusive at the most stringent prior.",
 "pulse sharing was supported in both tissues (PP.H4 = 0.86–0.96, primary prior); all primary pairs were inconclusive at the strictest prior."),
("This associational evidence is compatible with, but does not prove, a frameshift-mediated mechanism; protein-level validation is required.",
 "This evidence is compatible with, but does not prove, a frameshift mechanism; protein validation is required."),
("whereas the index variant was null in the subset where present (P = 0.67).",
 "whereas the index was null where present (P = 0.67)."),
]

missing=[]
for old,new in EDITS:
    if old not in src: missing.append(old[:70])
    else: src=src.replace(old,new,1)
print("missing edits:",missing)

# --- reference renumbering ---
# split refs
m=re.search(r'\n## References\n(.*?)\n## Figure Legends',src,re.S)
refs_raw=m.group(1).strip().split('\n')
oldrefs={}
for line in refs_raw:
    mm=re.match(r'(\d+)\.\s+(.*)',line)
    if mm: oldrefs[int(mm.group(1))]=mm.group(2)
NEW={
 'NEW_LUNDBY':"Lundby A, Rossin EJ, Steffensen AB, Acha MR, Newton-Cheh C, Malarstig A, et al. Annotation of loci from genome-wide association studies using tissue-specific quantitative interaction proteomics. Nat Methods. 2014;11(8):868–874. doi:10.1038/nmeth.2997. PMID: 24952909",
 'NEW_BONAZZOLA':"Bonazzola R, et al. Deep learning of human heart anatomy and function from 3D cardiac MRI. Nat Mach Intell. 2024;6(3):291–306. doi:10.1038/s42256-024-00801-1. PMID: 38523678 [author list to confirm at proof — NOT VERIFIED in full]",
 'NEW_WALLACE':"Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal variants. PLoS Genet. 2021;17(9):e1009440. doi:10.1371/journal.pgen.1009440. PMID: 34587156",
 'NEW_HORMOZDIARI':"Hormozdiari F, van de Bunt M, Segre AV, Li X, Joo JWJ, Bilow M, et al. Colocalization of GWAS and eQTL signals detects target genes. Am J Hum Genet. 2016;99(6):1245–1260. doi:10.1016/j.ajhg.2016.10.003. PMID: 27866706",
 'NEW_CHEN':"Chen S, et al. A genomic mutational constraint map using variation in 76,156 human genomes. Nature. 2024;625(7993):92–100. PMID: 38057664 [DOI/author list NOT VERIFIED — AUTHOR CONFIRMATION REQUIRED]",
 'NEW_BYRSKA':"Byrska-Bishop M, Evani US, Zhao X, Basile AO, Abel HJ, Regier AA, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426–3440. doi:10.1016/j.cell.2022.08.004. PMID: 36055201",
}
order=[1,2,3,4,'NEW_LUNDBY','NEW_BONAZZOLA','NEW_WALLACE','NEW_HORMOZDIARI',5,6,'NEW_CHEN',7,8,'NEW_BYRSKA']+list(range(9,32))
newnum={k:i+1 for i,k in enumerate(order)}
def repl_sup(mm):
    inner=mm.group(1)
    parts=[p.strip() for p in inner.split(',')]
    out=[]
    for p in parts:
        if p in NEW: out.append(str(newnum[p]))
        elif p.isdigit(): out.append(str(newnum[int(p)]))
        else: out.append(p)
    return "<sup>"+",".join(out)+"</sup>"
body,refs_part=src[:m.start()],src[m.end():]
# only renumber sup in body (before refs) ; refs_part contains legends/tables with sup too
body=re.sub(r'<sup>([^<]+)</sup>',repl_sup,body)
refs_part=re.sub(r'<sup>([^<]+)</sup>',repl_sup,refs_part)
newrefs=[]
for k in order:
    txt=NEW[k] if isinstance(k,str) else oldrefs[k]
    newrefs.append(f"{newnum[k]}. {txt}")
src=body+"\n## References\n"+"\n".join(newrefs)+"\n"+refs_part

# renumber by actual first appearance
_body,_rest=src.split("## References",1)
_lines=_rest.strip().split("\n"); _refs="\n".join(_lines[:37]); _tail="\n".join(_lines[37:])
_order=[]
for _m in re.finditer(r'<sup>([^<]+)</sup>',_body):
    for _p in _m.group(1).split(','):
        _p=_p.strip()
        if _p.isdigit() and int(_p) not in _order: _order.append(int(_p))
for _n in range(1,38):
    if _n not in _order: _order.append(_n)
_map={old:i+1 for i,old in enumerate(_order)}
def _rs(mm):
    return "<sup>"+",".join(str(_map[int(x.strip())]) if x.strip().isdigit() else x.strip() for x in mm.group(1).split(','))+"</sup>"
_body=re.sub(r'<sup>([^<]+)</sup>',_rs,_body)
_tail=re.sub(r'<sup>([^<]+)</sup>',_rs,_tail)
_refdict={}
for _line in _refs.strip().split('\n'):
    _mm=re.match(r'(\d+)\.\s+(.*)',_line)
    if _mm: _refdict[int(_mm.group(1))]=_mm.group(2)
src=_body+"## References\n"+"\n".join(f"{_map[o]}. {_refdict[o]}" for o in _order)+"\n\n## Figure Legends\n"+_tail.lstrip("\n")

(OUT/"manuscript_revised_2026-12-19.md").write_text(src)
# word counts
abs_m=re.search(r'## Abstract\n(.*?)\n\*\*Keywords',src,re.S)
print("abstract words",len(abs_m.group(1).split()))
print("refs",len(newrefs))

# --- docx converter ---
def add_runs(p,text):
    # handle **bold**, *italic*, <sup>
    tokens=re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*|<sup>[^<]+</sup>)',text)
    for t in tokens:
        if not t: continue
        if t.startswith('**'): r=p.add_run(t[2:-2]); r.bold=True
        elif t.startswith('<sup>'): r=p.add_run(t[5:-6]); r.font.superscript=True
        elif t.startswith('*') and t.endswith('*'): r=p.add_run(t[1:-1]); r.italic=True
        else: p.add_run(t)
def md_to_docx(md,path,title=None,double=True):
    doc=Document()
    s=doc.sections[0]; s.top_margin=Inches(1); s.bottom_margin=Inches(1); s.left_margin=Inches(1.2); s.right_margin=Inches(1.2)
    style=doc.styles['Normal']; style.font.name='Calibri'; style.font.size=Pt(11)
    if double: style.paragraph_format.line_spacing=2.0
    # line numbers
    sectPr=s._sectPr; ln=OxmlElement('w:lnNumType'); ln.set(qn('w:countBy'),'1'); ln.set(qn('w:restart'),'continuous'); sectPr.append(ln)
    lines=md.split('\n'); i=0
    while i<len(lines):
        line=lines[i].rstrip()
        if line.startswith('|') and i+1<len(lines) and re.match(r'\|[\s\-\|]+\|',lines[i+1]):
            rows=[]
            while i<len(lines) and lines[i].startswith('|'):
                cells=[c.strip() for c in lines[i].strip().strip('|').split('|')]
                if not re.match(r'^[\-\s]+$',cells[0]): rows.append(cells)
                i+=1
            t=doc.add_table(rows=len(rows),cols=len(rows[0])); t.style='Table Grid'
            for ri,row in enumerate(rows):
                for ci,c in enumerate(row):
                    cell=t.cell(ri,ci); cell.text=''
                    p=cell.paragraphs[0]; p.paragraph_format.line_spacing=1.0; add_runs(p,c)
                    for r in p.runs: r.font.size=Pt(9)
            doc.add_paragraph(); continue
        if line.startswith('# '): doc.add_heading(re.sub(r'\*','',line[2:]),level=0)
        elif line.startswith('## '): doc.add_heading(line[3:],level=1)
        elif line.startswith('### '): doc.add_heading(line[4:],level=2)
        elif line.strip():
            p=doc.add_paragraph(); add_runs(p,line)
        i+=1
    doc.save(path)
md_to_docx(src,OUT/"01_manuscript_clean_revised.docx")
print("docx done")
