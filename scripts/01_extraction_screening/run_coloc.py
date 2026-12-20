#!/usr/bin/env python3
import pandas as pd, sys, glob
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from coloc_abf import coloc_abf
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
REG=BASE/"data/stronger_angle/regions"; TAB=BASE/"results/tables"
qtl_defs=[
 ("LV_leafcutter_4204634_4206727","QTD000260_cc","16:4204634:4206727:clu_1869_-"),
 ("Muscle_leafcutter_4204634_4206727","QTD000285_cc","16:4204634:4206727:clu_1713_-"),
 ("LV_ge_SRL","QTD000256_all","ENSG00000185739"),
 ("Muscle_ge_SRL","QTD000281_all","ENSG00000185739"),
]
qtls={}
for name,file,trait in qtl_defs:
 df=pd.read_csv(REG/f"{file}_chr16_region.tsv",sep="\t")
 df=df[df.molecular_trait_id==trait].copy()
 df["key"]=df.position.astype(str)+":"+df.ref+":"+df.alt
 df=df.drop_duplicates("key")
 qtls[name]=df
 print(name,len(df),"minp",df.pvalue.min())
inv=pd.read_csv(TAB/"gwascatalog_inventory.tsv",sep="\t")
traitmap={r.accession:(r.family,r.trait) for r in inv.itertuples()}
rows=[]
for path in sorted(REG.glob("*_chr16_3956754_4456754_harmonised.tsv")):
 acc=path.name.split("_")[0]
 g=pd.read_csv(path,sep="\t",dtype=str)
 for c in ["base_pair_location","beta","standard_error","p_value"]:
  g[c]=pd.to_numeric(g[c],errors="coerce")
 g=g.dropna(subset=["beta","standard_error"]).rename(columns={"beta":"beta_gwas","standard_error":"se_gwas","p_value":"p_gwas"})
 fam,tr=traitmap.get(acc,("",""))
 for qname,q0 in qtls.items():
  q=q0.rename(columns={"beta":"beta_qtl","se":"se_qtl","pvalue":"p_qtl"})[["position","ref","alt","beta_qtl","se_qtl","p_qtl"]]
  m=g[["base_pair_location","effect_allele","other_allele","beta_gwas","se_gwas"]].merge(q,left_on="base_pair_location",right_on="position")
  b1=[];s1=[];b2=[];s2=[]
  for r in m.itertuples(index=False):
   r=r._asdict()
   ea,oa=str(r["effect_allele"]).upper(),str(r["other_allele"]).upper()
   ref,alt=str(r["ref"]).upper(),str(r["alt"]).upper()
   if ea==alt and oa==ref: beta=r["beta_gwas"]
   elif ea==ref and oa==alt: beta=-r["beta_gwas"]
   else: continue
   if pd.isna(beta) or pd.isna(r["se_gwas"]) or pd.isna(r["beta_qtl"]) or pd.isna(r["se_qtl"]) or r["se_gwas"]<=0 or r["se_qtl"]<=0: continue
   b1.append(beta);s1.append(r["se_gwas"]);b2.append(r["beta_qtl"]);s2.append(r["se_qtl"])
  W1=0.2**2 if acc=="GCST90435257" else 0.15**2
  res=coloc_abf(b1,s1,b2,s2,W1=W1,W2=0.15**2) if b1 else {}
  sens={}
  for p12 in [1e-6,1e-4]:
   sens[p12]=coloc_abf(b1,s1,b2,s2,p12=p12,W1=W1,W2=0.15**2)["PP.H4"] if b1 else None
  label="shared_PP.H4>=0.80" if res.get("PP.H4",0)>=0.8 else ("distinct_PP.H3>=0.80" if res.get("PP.H3",0)>=0.8 else "inconclusive")
  if not (g.p_gwas.min()<1e-6 and q.p_qtl.min()<1e-6): label+=";not_informative_minP_rule"
  rows.append([fam,acc,tr,qname,len(b1),g.p_gwas.min(),q.p_qtl.min(),res.get("PP.H0"),res.get("PP.H1"),res.get("PP.H2"),res.get("PP.H3"),res.get("PP.H4"),sens[1e-6],sens[1e-4],label])
out=pd.DataFrame(rows,columns=["family","accession","trait","qtl","nsnps_overlap","gwas_region_minp","qtl_minp","PP.H0","PP.H1","PP.H2","PP.H3","PP.H4","PP.H4_p12_1e-6","PP.H4_p12_1e-4","label"])
out.to_csv(TAB/"coloc_abf_results.tsv",sep="\t",index=False)
print(out.to_string(index=False))
