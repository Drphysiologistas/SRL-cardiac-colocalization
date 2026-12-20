#!/usr/bin/env python3
"""IVW meta-analysis of HCM replication look-ups + power at primary effects.
MVP PheCode pair shares controls: naive IVW SEs are anti-conservative,
labelled as such. Primary effects: HCM-only proxy log-OR -0.094;
pulse beta -0.0159 SD."""
import pandas as pd, numpy as np
from scipy import stats
from pathlib import Path
OUT=Path(__file__).parent
lk=pd.read_csv(OUT/"replication_lookup.tsv",sep="\t")
HCM=['GCST90477899','GCST90477900','GCST90018641','GCST90296096']
rows=[]
def meta(sub,label,rsid):
    w=1/sub.se**2; b=(w*sub.beta).sum()/w.sum(); se=np.sqrt(1/w.sum())
    Q=float((w*(sub.beta-b)**2).sum()); df=len(sub)-1
    rows.append(dict(meta=label,variant=rsid,k=len(sub),beta=b,se=se,OR=np.exp(b),
        p=2*stats.norm.sf(abs(b/se)),Q=Q,df=df,p_Q=stats.chi2.sf(Q,df),
        I2_pct=max(0,(Q-df)/Q)*100 if Q>0 else 0))
for rsid in ['rs58255304','rs9924822','rs889807']:
    s=lk[(lk.rsid==rsid)&lk.accession.isin(HCM)]
    meta(s,"HCM_all4",rsid)
    meta(s[s.accession.isin(['GCST90477899','GCST90477900'])],
         "HCM_MVP_PheCode_pair_naive_IVW_shared_controls",rsid)
    meta(s[s.accession!='GCST90018641'],"HCM_EUR3",rsid)
pd.DataFrame(rows).to_csv(OUT/"replication_hcm_meta.tsv",sep="\t",index=False)
print(pd.DataFrame(rows).to_string(index=False))
for acc,se,eff in [('GCST90477899',0.0533,-0.094),('GCST90477900',0.0610,-0.094),
                   ('GCST90018641',0.0919,-0.094),('GCST90296096',0.0832,-0.094),
                   ('GCST90278636',0.00555,-0.0159)]:
    pw=stats.norm.cdf(-1.959964+abs(eff)/se)+stats.norm.cdf(-1.959964-abs(eff)/se)
    print(acc,"power at primary effect, alpha=0.05:",round(float(pw),3))
