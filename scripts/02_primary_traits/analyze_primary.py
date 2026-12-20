#!/usr/bin/env python3
import pandas as pd, numpy as np, sys, math, json
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
sys.path.insert(0,str(BASE/"data/stronger_angle"))
from coloc_abf import coloc_abf, log_abf
REG=BASE/"data/stronger_angle/regions"; TAB=BASE/"results/tables"; OUT=BASE/"data/primary_traits"; OUT.mkdir(parents=True,exist_ok=True)
CENTER=4206754
traits={"HCM":"GCST90435257","pulse":"GCST90691730"}
qtls={"LV_leafcutter":("QTD000260_cc","16:4204634:4206727:clu_1869_-"),
      "Muscle_leafcutter":("QTD000285_cc","16:4204634:4206727:clu_1713_-")}
def load_gwas(acc):
 g=pd.read_csv(REG/f"{acc}_chr16_3956754_4456754_harmonised.tsv",sep="\t",dtype=str)
 for c in ["base_pair_location","beta","standard_error","p_value","effect_allele_frequency"]:
  g[c]=pd.to_numeric(g[c],errors="coerce")
 return g.dropna(subset=["beta","standard_error"])
def load_qtl(file,trait):
 df=pd.read_csv(REG/f"{file}_chr16_region.tsv",sep="\t")
 df=df[df.molecular_trait_id==trait].copy()
 df["key"]=df.position.astype(str)+":"+df.ref+":"+df.alt
 return df.drop_duplicates("key")
def merged(g,q,half):
 g=g[(g.base_pair_location>=CENTER-half)&(g.base_pair_location<=CENTER+half)]
 q=q[(q.position>=CENTER-half)&(q.position<=CENTER+half)]
 m=g.merge(q,left_on="base_pair_location",right_on="position",suffixes=("_g","_q"))
 rows=[]
 for r in m.itertuples(index=False):
  d=r._asdict(); ea,oa=str(d["effect_allele"]).upper(),str(d["other_allele"]).upper()
  ref,alt=str(d["ref"]).upper(),str(d["alt"]).upper()
  if ea==alt and oa==ref: beta=d["beta_g"]
  elif ea==ref and oa==alt: beta=-d["beta_g"]
  else: continue
  if any(pd.isna(x) for x in [beta,d["standard_error"],d["beta_q"],d["se"]]) or d["standard_error"]<=0 or d["se"]<=0: continue
  rows.append(dict(pos=int(d["base_pair_location"]),ref=ref,alt=alt,rsid=d.get("rsid_q"),beta_gwas_alt=beta,se_gwas=d["standard_error"],p_gwas=d["p_value"],beta_qtl_alt=d["beta_q"],se_qtl=d["se"],p_qtl=d["pvalue"]))
 return pd.DataFrame(rows).drop_duplicates(["pos","ref","alt"])
# 1 sensitivity
rows=[]
for tname,acc in traits.items():
 g=load_gwas(acc); W1=0.2**2 if tname=="HCM" else 0.15**2
 for qname,(file,trait) in qtls.items():
  q=load_qtl(file,trait)
  for half in [250000,100000,50000]:
   m=merged(g,q,half)
   for p12 in [1e-5,5e-6,1e-6]:
    r=coloc_abf(m.beta_gwas_alt.tolist(),m.se_gwas.tolist(),m.beta_qtl_alt.tolist(),m.se_qtl.tolist(),p12=p12,W1=W1)
    rows.append(dict(trait=tname,accession=acc,qtl=qname,window_kb=half//1000,p12=p12,nsnps=len(m),
      **{k:r[k] for k in ["PP.H0","PP.H1","PP.H2","PP.H3","PP.H4"]},
      verdict="shared" if r["PP.H4"]>=0.8 else ("distinct" if r["PP.H3"]>=0.8 else "inconclusive")))
sens=pd.DataFrame(rows); sens.to_csv(TAB/"coloc_sensitivity_hcm_pulse.tsv",sep="\t",index=False)
print(sens.to_string(index=False))
# 2 ABF credible sets (not SuSiE): per dataset PIP from Wakefield ABF, 95% CS
def cs(df,beta,se,W,label):
 l=np.array([log_abf(b,s,W) for b,s in zip(df[beta],df[se])]); pip=np.exp(l-l.max()); pip=pip/pip.sum()
 d=df.copy(); d["PIP_ABF"]=pip; d=d.sort_values("PIP_ABF",ascending=False); d["cumPIP"]=d.PIP_ABF.cumsum()
 cs95=d[d.cumPIP-d.PIP_ABF<0.95]
 return d,cs95
cs_rows=[]; cs_sets={}
datasets=[]
for tname,acc in traits.items():
 g=load_gwas(acc); g=g.rename(columns={"base_pair_location":"pos","effect_allele":"ea","other_allele":"oa"})
 # orient to alt=ea for PIP (sign irrelevant)
 datasets.append((tname,g,"beta","standard_error",0.2**2 if tname=="HCM" else 0.15**2))
for qname,(file,trait) in qtls.items():
 q=load_qtl(file,trait); q=q[(q.position>=CENTER-250000)&(q.position<=CENTER+250000)].rename(columns={"position":"pos","alt":"ea","ref":"oa"})
 datasets.append((qname,q,"beta","se",0.15**2))
for label,df,b,s,W in datasets:
 d,c=cs(df,b,s,W,label); cs_sets[label]=set(zip(c.pos,c.ea.astype(str).str.upper(),c.oa.astype(str).str.upper())) | set(zip(c.pos,c.oa.astype(str).str.upper(),c.ea.astype(str).str.upper()))
 for target,pos in [("rs58255304",4206754),("rs9924822",4207285),("rs889807",4208172)]:
  hit=d[d.pos==pos]
  cs_rows.append(dict(dataset=label,cs95_size=len(c),cs95_pos_min=int(c.pos.min()),cs95_pos_max=int(c.pos.max()),
    top_pos=int(d.iloc[0].pos),top_PIP=float(d.iloc[0].PIP_ABF),variant=target,
    PIP=float(hit.PIP_ABF.iloc[0]) if len(hit) else None,in_cs95=bool(len(hit) and hit.index[0] in c.index)))
 d.to_csv(OUT/f"abf_pip_{label}.tsv",sep="\t",index=False)
csdf=pd.DataFrame(cs_rows); csdf.to_csv(TAB/"abf_credible_sets_hcm_pulse.tsv",sep="\t",index=False)
print(csdf.to_string(index=False))
ov=[]
labs=list(cs_sets)
for i in range(len(labs)):
 for j in range(i+1,len(labs)):
  inter=len(cs_sets[labs[i]]&cs_sets[labs[j]])//1
  ov.append(dict(a=labs[i],b=labs[j],overlap_keys=inter))
pd.DataFrame(ov).to_csv(TAB/"abf_cs_overlap.tsv",sep="\t",index=False); print(ov)
# 3 signed effects: reference allele = deletion (T, long-form intact) for index; proxies C allele (LD-coupled, sign concordance)
signed=[]
# GWAS
for tname,acc in traits.items():
 g=load_gwas(acc)
 for rsid,pos in [("rs58255304",4206754),("rs9924822",4207285),("rs889807",4208172)]:
  hit=g[g.base_pair_location==pos]
  if not len(hit): signed.append(dict(source=tname,variant=rsid,status="absent")); continue
  r=hit.iloc[0]
  signed.append(dict(source=tname,variant=rsid,pos=pos,effect_allele=r.effect_allele,other_allele=r.other_allele,beta=float(r.beta),se=float(r.standard_error),eaf=float(r.effect_allele_frequency),p=float(r.p_value),status="present"))
for qname,(file,trait) in qtls.items():
 q=load_qtl(file,trait)
 for rsid,pos in [("rs58255304",4206754),("rs9924822",4207285),("rs889807",4208172)]:
  hit=q[q.position==pos]
  if not len(hit): signed.append(dict(source=qname,variant=rsid,status="absent")); continue
  r=hit.iloc[0]
  signed.append(dict(source=qname,variant=rsid,pos=pos,effect_allele=r.alt,other_allele=r.ref,beta=float(r.beta),se=float(r.se),eaf=float(r.maf),p=float(r.pvalue),status="present"))
sdf=pd.DataFrame(signed); sdf.to_csv(TAB/"signed_effects_hcm_pulse.tsv",sep="\t",index=False); print(sdf.to_string(index=False))
# 4 OT tissue contrast
ot=pd.read_csv(TAB/"opentargets_gwas_qtl_colocalisation.tsv",sep="\t")
ot=ot[ot.gwasStudyId.isin(traits.values())].copy()
ot.to_csv(TAB/"opentargets_tissue_contrast_hcm_pulse.tsv",sep="\t",index=False)
summ=ot.groupby(["gwasStudyId"]).agg(n=("h4","size"),h4_ge_080=("h4",lambda x:(x>=0.8).sum()),h4_median=("h4","median"),h4_max=("h4","max")).reset_index()
print(summ.to_string(index=False)); summ.to_csv(TAB/"opentargets_tissue_summary_hcm_pulse.tsv",sep="\t",index=False)
# SRL-specific OT rows
srl=ot[ot.qtlTrait.astype(str).str.contains("ENSG00000185739|ENST00000399609|ENST00000572111",case=False,na=False)]
print("OT SRL rows",len(srl),"H4>=0.8",(srl.h4>=0.8).sum())
print(srl.groupby("gwasStudyId").h4.agg(["count","median","max"]).to_string())
# 5 negative controls: other-gene leafcutter traits in LV/muscle cc files with strong signal
neg=[]
for qname,file in [("LV_leafcutter","QTD000260_cc"),("Muscle_leafcutter","QTD000285_cc")]:
 df=pd.read_csv(REG/f"{file}_chr16_region.tsv",sep="\t")
 df=df[df.gene_id!="ENSG00000185739"]
 # strongest trait by min p within +-250kb
 df=df[(df.position>=CENTER-250000)&(df.position<=CENTER+250000)]
 g=df.groupby(["molecular_trait_id","gene_id"]).pvalue.min().sort_values()
 print(qname,"neg candidate traits",g.head(5).to_dict())
 for (trait,gene),minp in list(g.head(3).items()):
  q=df[df.molecular_trait_id==trait].copy(); q["key"]=q.position.astype(str)+":"+q.ref+":"+q.alt; q=q.drop_duplicates("key")
  for tname,acc in traits.items():
   m=merged(load_gwas(acc),q,250000); W1=0.2**2 if tname=="HCM" else 0.15**2
   if len(m)<10: continue
   r=coloc_abf(m.beta_gwas_alt.tolist(),m.se_gwas.tolist(),m.beta_qtl_alt.tolist(),m.se_qtl.tolist(),W1=W1)
   neg.append(dict(trait=tname,qtl_file=qname,neg_trait=trait,neg_gene=gene,neg_minp=minp,nsnps=len(m),PP_H3=r["PP.H3"],PP_H4=r["PP.H4"]))
negdf=pd.DataFrame(neg); negdf.to_csv(TAB/"negative_controls_hcm_pulse.tsv",sep="\t",index=False); print(negdf.to_string(index=False))
