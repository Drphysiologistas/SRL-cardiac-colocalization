#!/usr/bin/env python3
"""Independent replication: region chr16:3,956,754-4,456,754 (GRCh38, +-250kb
around rs58255304 at 4,206,754), index/proxy look-up + coloc.abf vs GTEx v8
LV leafcutter junction 16:4204634:4206727 (QTD000260).
Harmonised tabix remote query where .tbi exists; den Hoed harmonised file has
no .tbi, so it is streamed and filtered (107 MB)."""
import sys, os, csv, gzip, hashlib, urllib.request
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
OUT=Path(__file__).parent
sys.path.insert(0,str(BASE/"data/stronger_angle"))
from tabix_remote import query
from coloc_abf import coloc_abf
import pandas as pd

BEG,END=3956754,4456754  # 1-based inclusive target; query() beg<pos<=end
DATASETS=[
 # accession, label, harmonised URL, W1 (GWAS prior sd^2), tabix?
 ("GCST90477899","HCM obstructive PheCode 425.11, MVP EUR",
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90477001-GCST90478000/GCST90477899/harmonised/GCST90477899.h.tsv.gz",0.2**2,True),
 ("GCST90477900","HCM other PheCode 425.12, MVP EUR",
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90477001-GCST90478000/GCST90477900/harmonised/GCST90477900.h.tsv.gz",0.2**2,True),
 ("GCST90018641","HCM, BioBank Japan EAS",
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018641/harmonised/GCST90018641.h.tsv.gz",0.2**2,True),
 ("GCST90296096","HCM, UK Biobank EUR (Ning et al.)",
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90296001-GCST90297000/GCST90296096/harmonised/GCST90296096.h.tsv.gz",0.2**2,True),
 ("GCST90278636","Resting heart rate, Taiwan Biobank",
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90278001-GCST90279000/GCST90278636/harmonised/GCST90278636.h.tsv.gz",0.15**2,True),
 # GCST001969 (den Hoed) handled separately: no .tbi, chunked download (see denhoed_chunked.py)
]
def fetch_header(url):
    import requests, zlib
    import time
    for i in range(6):
        try:
            r=requests.get(url,headers={'Range':'bytes=0-262143'},timeout=120); r.raise_for_status(); break
        except Exception as e:
            print('header retry',i,e); time.sleep(3*(i+1))
    out=zlib.decompressobj(31).decompress(r.content)
    return out.decode(errors='replace').splitlines()[0]

def stream_filter(url):
    import subprocess
    tmp="/tmp/GCST001969.h.tsv.gz"
    subprocess.run(["curl","-sS","-L","--retry","5","--retry-all-errors","-C","-","-o",tmp,url],check=True)
    lines=[]; header=None
    with open(tmp,'rb') as r:
        with gzip.GzipFile(fileobj=r) as gz:
            for raw in gz:
                line=raw.decode(errors='replace').rstrip('\n')
                if header is None: header=line; continue
                f=line.split('\t')
                if len(f)>1 and f[0] in ('16','chr16'):
                    try: pos=int(f[1])
                    except: continue
                    if BEG<=pos<=END: lines.append(line)
    return header,lines

# QTL
q=pd.read_csv(BASE/"data/stronger_angle/regions/QTD000260_cc_chr16_region.tsv",sep="\t")
q=q[q.molecular_trait_id=="16:4204634:4206727:clu_1869_-"].drop_duplicates(subset=['position','ref','alt'])
print("QTL junction variants",len(q),"minp",q.pvalue.min())

lookups=[]; colocrows=[]; manifest=[]
for acc,label,url,W1,tabix in DATASETS:
    cache=OUT/f"{acc}_chr16_{BEG}_{END}_harmonised.tsv"
    if tabix and cache.exists() and cache.stat().st_size>10000:
        lines=cache.read_text().splitlines()[1:]; header=fetch_header(url)
        method="harmonised tabix remote range query (cached region rows, header re-fetched)"
    elif tabix:
        lines,idx=query(url,"16",BEG-1,END); header=fetch_header(url)
        method="harmonised tabix remote range query"
    else:
        header,lines=stream_filter(url); method="harmonised file streamed+filtered (no .tbi)"
    print(acc,method,"region rows",len(lines),"header:",header[:120],flush=True)
    path=OUT/f"{acc}_chr16_{BEG}_{END}_harmonised.tsv"
    path.write_text(header+"\n"+"\n".join(lines)+("\n" if lines else ""))
    manifest.append({'accession':acc,'label':label,'url':url,'method':method,'region_rows':len(lines),
                     'file':path.name,'bytes':path.stat().st_size,
                     'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    g=pd.read_csv(path,sep="\t",dtype=str)
    if 'hm_pos' in g.columns:  # den Hoed harmonised layout
        g=g.rename(columns={'hm_chrom':'chromosome','hm_pos':'base_pair_location',
            'hm_effect_allele':'effect_allele','hm_other_allele':'other_allele',
            'hm_beta':'beta','hm_rsid':'rsid','hm_effect_allele_frequency':'effect_allele_frequency'})
    if 'odds_ratio' in g.columns:  # MVP: beta=log OR, SE from CI (SE column is NA)
        import numpy as np
        for c in ['odds_ratio','ci_lower','ci_upper']: g[c]=pd.to_numeric(g[c],errors='coerce')
        g['beta']=np.log(g['odds_ratio'])
        g['standard_error']=(np.log(g['ci_upper'])-np.log(g['ci_lower']))/(2*1.959964)
    for c in ["base_pair_location","beta","standard_error","p_value","effect_allele_frequency"]:
        if c in g: g[c]=pd.to_numeric(g[c],errors="coerce")
    # look-ups by rsid and by position
    for rsid,pos in [("rs58255304",4206754),("rs9924822",4207285),("rs889807",4208172)]:
        sub=g[g.rsid==rsid] if 'rsid' in g else g.iloc[0:0]
        if len(sub)==0: sub=g[g.base_pair_location==pos]
        if len(sub)==0:
            lookups.append([acc,label,rsid,pos,"absent","","","","","","",len(g),
                            g.loc[g.p_value.idxmin(),'rsid'] if g.p_value.notna().any() else "",
                            g.p_value.min()])
        for r in sub.itertuples(index=False):
            d=r._asdict()
            lookups.append([acc,label,rsid,pos,"present",d.get('effect_allele'),d.get('other_allele'),
                            d.get('beta'),d.get('standard_error'),d.get('effect_allele_frequency'),
                            d.get('p_value'),len(g),
                            g.loc[g.p_value.idxmin(),'rsid'] if g.p_value.notna().any() else "",
                            g.p_value.min()])
    # coloc vs LV junction, allele-aligned to QTL alt (as run_coloc.py)
    gg=g.dropna(subset=["beta","standard_error"])
    m=gg.merge(q,left_on="base_pair_location",right_on="position",suffixes=('_gwas','_qtl'))
    b1=[];s1=[];b2=[];s2=[]
    for r in m.itertuples(index=False):
        d=r._asdict(); ea,oa=str(d['effect_allele']).upper(),str(d['other_allele']).upper()
        ref,alt=str(d['ref']).upper(),str(d.get('alt_qtl',d.get('alt'))).upper()
        if ea==alt and oa==ref: beta=d['beta_gwas']
        elif ea==ref and oa==alt: beta=-d['beta_gwas']
        else: continue
        if pd.isna(beta) or d['standard_error']<=0 or pd.isna(d['beta_qtl']) or d['se']<=0: continue
        b1.append(beta);s1.append(d['standard_error']);b2.append(d['beta_qtl']);s2.append(d['se'])
    for p12 in [1e-5,5e-6,1e-6]:
        res=coloc_abf(b1,s1,b2,s2,p1=1e-4,p2=1e-4,p12=p12,W1=W1,W2=0.15**2) if b1 else {}
        colocrows.append([acc,label,"LV_leafcutter_4204634_4206727",p12,len(b1),g.p_value.min(),
                          res.get('PP.H0'),res.get('PP.H1'),res.get('PP.H2'),res.get('PP.H3'),res.get('PP.H4')])
        print(" ",acc,"p12",p12,"nsnps",len(b1),"PP.H3",res.get('PP.H3'),"PP.H4",res.get('PP.H4'))

pd.DataFrame(lookups,columns=["accession","label","rsid","pos_b38","status","effect_allele","other_allele",
    "beta","se","eaf","p","region_rows","region_minp_rsid","region_minp_p"]).to_csv(
    OUT/"replication_lookup.tsv",sep="\t",index=False)
pd.DataFrame(colocrows,columns=["accession","label","qtl","p12","nsnps_overlap","gwas_region_minp",
    "PP.H0","PP.H1","PP.H2","PP.H3","PP.H4"]).to_csv(OUT/"replication_coloc_lv.tsv",sep="\t",index=False)
pd.DataFrame(manifest).to_csv(OUT/"replication_manifest.tsv",sep="\t",index=False)
print("done")
