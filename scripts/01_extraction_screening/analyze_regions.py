#!/usr/bin/env python3
import pandas as pd, glob, os, json
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
REG=BASE/"data/stronger_angle/regions"; TAB=BASE/"results/tables"
inv=pd.read_csv(TAB/"gwascatalog_inventory.tsv",sep="\t")
trait={r.accession:(r.family,r.trait,r.initial_sample_size,r.full_summary_stats_available) for r in inv.itertuples()}
rows=[]
for path in sorted(REG.glob("*_chr16_3956754_4456754_harmonised.tsv")):
 acc=path.name.split("_")[0]
 df=pd.read_csv(path,sep="\t",dtype=str)
 for c in ["base_pair_location","beta","standard_error","effect_allele_frequency","p_value"]:
  if c in df: df[c]=pd.to_numeric(df[c],errors="coerce")
 fam,tr,ns,full=trait.get(acc,("","","",""))
 minrow=df.loc[df.p_value.idxmin()] if len(df) and df.p_value.notna().any() else None
 for label,rsid,pos in [("index","rs58255304",4206754),("proxy_rs9924822","rs9924822",4207285),("proxy_rs889807","rs889807",4208172)]:
  sub=df[df.rsid==rsid] if "rsid" in df else df.iloc[0:0]
  if len(sub)==0:
   rows.append([fam,acc,tr,label,rsid,pos,"absent","","","","","","",len(df),minrow.rsid if minrow is not None else "",minrow.base_pair_location if minrow is not None else "",minrow.p_value if minrow is not None else ""])
  for _,r in sub.iterrows():
   rows.append([fam,acc,tr,label,rsid,r.base_pair_location,"present",r.effect_allele,r.other_allele,r.beta,r.standard_error,r.effect_allele_frequency,r.p_value,len(df),minrow.rsid,minrow.base_pair_location,minrow.p_value])
out=pd.DataFrame(rows,columns=["family","accession","trait","variant_label","rsid","pos_b38","status","effect_allele","other_allele","beta","se","eaf","p","region_rows","region_minp_rsid","region_minp_pos","region_minp_p"])
out.to_csv(TAB/"gwascatalog_srl_lookup.tsv",sep="\t",index=False)
print(out.to_string(index=False))
