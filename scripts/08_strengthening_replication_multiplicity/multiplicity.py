#!/usr/bin/env python3
"""Formal multiplicity context for SRL manuscript.
Family A (screening look-ups, table-defined): gwascatalog_srl_lookup.tsv
  10 GWAS accessions x 3 variants (index+2 proxies) = 30 planned, 28 performed
  (index absent in GCST009541 and GCST90435257).
Family B (expanded draft look-ups): A + HCM-only GCST90435254 (3) +
  Verweij exercise HR (6 traits x 2 proxies = 12) + Evangelou SBP/DBP proxy
  look-ups reported in draft (2) + QRS catalog-record look-ups reported in
  draft (GCST90179162 index, GCST90624624 rs889807; 2) = 47 performed.
Colocalization is NOT a P-value family: PP.H4/PP.H3 are posterior
probabilities. Counts are reported for context only:
  screening coloc.abf grid 10 GWAS x 4 QTL (2 tissues x leafcutter/ge) = 40;
  primary coloc HCM-only/pulse (+MTAG sensitivity) x 2 tissues x 2 methods
  (coloc.abf, SuSiE-coloc) at primary prior, plus sensitivity grids
  (36 coloc.abf + 24 SuSiE configurations in tables; 18 HCM-only coloc.abf
  window x p12 rows); negative controls 12; non-cardiac artery coloc 9
  (3 GWAS x 3 p12) after 49-tissue junction-presence scan.
Bonferroni alpha=0.05/m; BH-FDR q-values within each family."""
import pandas as pd, json
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
lk=pd.read_csv(BASE/"results/tables/gwascatalog_srl_lookup.tsv",sep="\t")
rows=[]
for r in lk.itertuples(index=False):
    d=r._asdict()
    rows.append(dict(family="A_screening_lookup",accession=d['accession'],trait=d['trait'],
                     variant=d['rsid'],status=d['status'],p=d['p'],source="gwascatalog_srl_lookup.tsv"))
extra=[
 ("GCST90435254","Hypertrophic cardiomyopathy (HCM only)","rs58255304",0.665604,"editorial_fixes region file"),
 ("GCST90435254","Hypertrophic cardiomyopathy (HCM only)","rs9924822",0.0000204,"editorial_fixes region file"),
 ("GCST90435254","Hypertrophic cardiomyopathy (HCM only)","rs889807",0.0000289,"editorial_fixes region file"),
 ("GCST006624","Systolic blood pressure (Evangelou)","rs9924822",1.3e-6,"draft text (rounded)"),
 ("GCST006630","Diastolic blood pressure (Evangelou)","rs9924822",5.3e-7,"draft text (rounded)"),
 ("GCST90179162","QRS duration (catalog record)","rs58255304",2e-12,"draft text (rounded)"),
 ("GCST90624624","QRS duration (small)","rs889807",0.071,"draft text (rounded)"),
]
ver=json.load(open(BASE/"data/verweij2018/srl_lookup_raw.json"))
for trait,v in ver.items():
    for hit,rsid in zip(v['hits'],["rs9924822","rs889807"]):
        extra.append((v['accession'],f"Exercise heart rate {trait} (Verweij)",rsid,float(hit[7]),
                      "data/verweij2018/srl_lookup_raw.json"))
for acc,tr,rsid,p,src in extra:
    rows.append(dict(family="B_expanded_draft_lookup_extra",accession=acc,trait=tr,
                     variant=rsid,status="present",p=p,source=src))
df=pd.DataFrame(rows)
# Family B = A performed + extras
def bh(pvals):
    m=len(pvals); order=sorted(range(m),key=lambda i:pvals[i]); q=[None]*m; prev=1.0
    for rank,i in enumerate(reversed(order),start=1):
        k=m-rank+1; val=min(prev,pvals[i]*m/k); q[i]=min(val,1.0); prev=q[i]
    return q
out=[]
for fam,sub in [("A_screening_lookup",df[df.family=="A_screening_lookup"]),
                ("B_expanded_draft_lookup",df)]:
    perf=sub[sub.status=="present"].copy(); m=len(perf)
    perf['family_label']=fam; perf['m_performed']=m
    perf['bonferroni_alpha_0.05']=0.05/m
    perf['bonferroni_p']=(perf.p*m).clip(upper=1.0)
    perf['bh_q']=bh(list(perf.p))
    perf['survives_bonferroni_0.05']=perf.p<=0.05/m
    perf['survives_bh_fdr_0.05']=perf.bh_q<=0.05
    out.append(perf.sort_values('p'))
    print(fam,"m=",m,"Bonf alpha=",0.05/m,
          "survive Bonf:",int(perf['survives_bonferroni_0.05'].sum()),
          "survive BH0.05:",int(perf['survives_bh_fdr_0.05'].sum()))
res=pd.concat(out)[['family_label','m_performed','accession','trait','variant','p',
    'bonferroni_alpha_0.05','bonferroni_p','bh_q','survives_bonferroni_0.05',
    'survives_bh_fdr_0.05','source']]
res.to_csv(BASE/"results/tables/multiplicity_context.tsv",sep="\t",index=False)
print(res.to_string(index=False))
# coloc counts
sg=pd.read_csv(BASE/"results/tables/screening_grid_supplement.tsv",sep="\t")
print("screening coloc rows",len(sg),"GWAS",sg.accession.nunique(),"QTL",sg.qtl.nunique(),
      "shared verdicts",int((sg.label.str.startswith('shared')).sum()))
