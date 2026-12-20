#!/usr/bin/env python3
"""GCST001969 harmonised file has no .tbi and long transfers drop via proxy:
download in 8 MB HTTP range chunks with retries, verify size, extract region,
look up index/proxies, coloc.abf vs LV junction. Appends to replication TSVs."""
import subprocess, os, gzip, hashlib, sys
from pathlib import Path
import pandas as pd
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"; OUT=Path(__file__).parent
sys.path.insert(0,str(BASE/"data/stronger_angle")); from coloc_abf import coloc_abf
URL="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST001001-GCST002000/GCST001969/harmonised/23583979-GCST001969-EFO_0004326.h.tsv.gz"
TOTAL=107421411; CH=8*1024*1024; TMP=OUT/".denhoed_chunks"; TMP.mkdir(exist_ok=True)
for i,start in enumerate(range(0,TOTAL,CH)):
    end=min(start+CH,TOTAL)-1; part=TMP/f"part{i:02d}"
    if part.exists() and part.stat().st_size==end-start+1: continue
    for attempt in range(8):
        r=subprocess.run(["curl","-sS","-L","--max-time","120","-r",f"{start}-{end}","-o",str(part),URL])
        if part.exists() and part.stat().st_size==end-start+1: break
        print("retry",i,attempt,part.stat().st_size if part.exists() else None,flush=True)
    else: raise SystemExit(f"chunk {i} failed")
    print("chunk",i,"ok",flush=True)
full=OUT/".denhoed_full.h.tsv.gz"
with open(full,'wb') as o:
    for i in range((TOTAL+CH-1)//CH): o.write((TMP/f"part{i:02d}").read_bytes())
assert full.stat().st_size==TOTAL, full.stat().st_size
print("assembled",TOTAL,"sha256",hashlib.sha256(full.read_bytes()).hexdigest())
BEG,END=3956754,4456754; lines=[]; header=None
with gzip.open(full,'rt',errors='replace') as gz:
    for line in gz:
        line=line.rstrip('\n')
        if header is None: header=line; continue
        f=line.split('\t')
        # hm_chrom=col2, hm_pos=col3 (0-based)
        if len(f)>3 and f[2]=='16' and BEG<=int(f[3])<=END: lines.append(line)
path=OUT/f"GCST001969_chr16_{BEG}_{END}_harmonised.tsv"
path.write_text(header+"\n"+"\n".join(lines)+"\n"); print("region rows",len(lines))
g=pd.read_csv(path,sep="\t",dtype=str)
g=g[['hm_chrom','hm_pos','hm_effect_allele','hm_other_allele','hm_beta','hm_rsid',
     'hm_effect_allele_frequency','standard_error','p_value']].rename(columns={
 'hm_chrom':'chromosome','hm_pos':'base_pair_location','hm_effect_allele':'effect_allele',
 'hm_other_allele':'other_allele','hm_beta':'beta','hm_rsid':'rsid',
 'hm_effect_allele_frequency':'effect_allele_frequency'})
for c in ["base_pair_location","beta","standard_error","p_value","effect_allele_frequency"]:
    g[c]=pd.to_numeric(g[c],errors="coerce")
label="Heart rate, den Hoed et al. CHARGE meta-analysis"
look=[]
for rsid,pos in [("rs58255304",4206754),("rs9924822",4207285),("rs889807",4208172)]:
    sub=g[g.rsid==rsid]
    if len(sub)==0: sub=g[g.base_pair_location==pos]
    if len(sub)==0:
        look.append(["GCST001969",label,rsid,pos,"absent","","","","","","",len(g),
                     g.loc[g.p_value.idxmin(),'rsid'],g.p_value.min()])
    for r in sub.itertuples(index=False):
        d=r._asdict(); look.append(["GCST001969",label,rsid,pos,"present",d['effect_allele'],
            d['other_allele'],d['beta'],d['standard_error'],d['effect_allele_frequency'],
            d['p_value'],len(g),g.loc[g.p_value.idxmin(),'rsid'],g.p_value.min()])
q=pd.read_csv(BASE/"data/stronger_angle/regions/QTD000260_cc_chr16_region.tsv",sep="\t")
q=q[q.molecular_trait_id=="16:4204634:4206727:clu_1869_-"].drop_duplicates(subset=['position','ref','alt'])
m=g.dropna(subset=["beta","standard_error"]).merge(q,left_on="base_pair_location",right_on="position",suffixes=('_gwas','_qtl'))
b1=[];s1=[];b2=[];s2=[]
for r in m.itertuples(index=False):
    d=r._asdict(); ea,oa=str(d['effect_allele']).upper(),str(d['other_allele']).upper()
    ref,alt=str(d['ref']).upper(),str(d['alt']).upper()
    if ea==alt and oa==ref: beta=d['beta_gwas']
    elif ea==ref and oa==alt: beta=-d['beta_gwas']
    else: continue
    if pd.isna(beta) or d['standard_error']<=0 or pd.isna(d['beta_qtl']) or d['se']<=0: continue
    b1.append(beta);s1.append(d['standard_error']);b2.append(d['beta_qtl']);s2.append(d['se'])
col=[]
for p12 in [1e-5,5e-6,1e-6]:
    # beta is in bpm (rs889807 beta=-0.181, SE=0.055 at N~92k): trait SD ~11.8 bpm
    # from SE~SD/sqrt(2*N*p*q); scale prior sd 0.15 SD-units -> 0.15*11.8 bpm.
    # Unscaled W1=0.15^2 would give PP.H4=0.79/0.66/0.28 (prior too narrow for bpm).
    res=coloc_abf(b1,s1,b2,s2,p1=1e-4,p2=1e-4,p12=p12,W1=(0.15*11.8)**2,W2=0.15**2)
    col.append(["GCST001969",label,"LV_leafcutter_4204634_4206727",p12,len(b1),g.p_value.min(),
                res['PP.H0'],res['PP.H1'],res['PP.H2'],res['PP.H3'],res['PP.H4']])
    print(p12,len(b1),res['PP.H3'],res['PP.H4'])
lk=pd.read_csv(OUT/"replication_lookup.tsv",sep="\t")
lk=lk[lk.accession!="GCST001969"]
pd.concat([lk,pd.DataFrame(look,columns=lk.columns)]).to_csv(OUT/"replication_lookup.tsv",sep="\t",index=False)
co=pd.read_csv(OUT/"replication_coloc_lv.tsv",sep="\t"); co=co[co.accession!="GCST001969"]
pd.concat([co,pd.DataFrame(col,columns=co.columns)]).to_csv(OUT/"replication_coloc_lv.tsv",sep="\t",index=False)
man=pd.read_csv(OUT/"replication_manifest.tsv",sep="\t"); man=man[man.accession!="GCST001969"]
man=pd.concat([man,pd.DataFrame([dict(accession="GCST001969",label=label,url=URL,
    method="harmonised file chunked range download (no .tbi), streamed+filtered",
    region_rows=len(lines),file=path.name,bytes=path.stat().st_size,
    sha256=hashlib.sha256(path.read_bytes()).hexdigest())])])
man.to_csv(OUT/"replication_manifest.tsv",sep="\t",index=False)
print(pd.DataFrame(look).to_string(index=False))
