import sys, hashlib, pandas as pd
sys.path.insert(0,'data/stronger_angle')
from tabix_remote import query
from coloc_abf import coloc_abf
tissues=[("adipose_subcutaneous","QTD000120",581),("artery_tibial","QTD000145",584),("breast","QTD000215",394),("fibroblast","QTD000220",483),("lung","QTD000275",510),("skin_sun_exposed","QTD000320",602),("thyroid","QTD000345",574),("blood","QTD000360",670)]
# GWAS region files
gwas={}
for name,path,W in [("HCMonly","data/editorial_fixes/GCST90435254_chr16_3956754_4456754_harmonised.tsv",0.2**2),
                    ("HCM_MTAG","data/stronger_angle/regions/GCST90435257_chr16_3956754_4456754_harmonised.tsv",0.2**2),
                    ("pulse","data/stronger_angle/regions/GCST90691730_chr16_3956754_4456754_harmonised.tsv",0.15**2)]:
    g=pd.read_csv(path,sep='\t',dtype=str)
    for c in ["base_pair_location","beta","standard_error","p_value"]: g[c]=pd.to_numeric(g[c],errors='coerce')
    gwas[name]=(g.dropna(subset=["beta","standard_error"]),W)
rows=[]; manifest=[]
for tissue,qtd,n in tissues:
    url=f"https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{qtd}/{qtd}.cc.tsv.gz"
    try:
        lines,idx=query(url,"16",3956754,4456754)
    except Exception as e:
        print(tissue,"FETCH FAIL",e); rows.append(dict(tissue=tissue,qtd=qtd,n=n,status=f"fetch_fail:{e}")); continue
    # header from existing QTD file
    header=open('data/stronger_angle/regions/QTD000260_cc_chr16_region.tsv').readline().strip().split('\t')
    print(tissue,qtd,'region lines',len(lines),'cols',len(header), 'fields', len(lines[0].split('\t')) if lines else 0)
    recs=[l.split('\t') for l in lines if len(l.split('\t'))==len(header)]
    q=pd.DataFrame(recs,columns=header)
    for c in ["position","beta","se","pvalue"]: q[c]=pd.to_numeric(q[c],errors='coerce')
    q=q[q.molecular_trait_id.str.startswith("16:4204634:4206727:")]
    print(' junction rows',len(q), q.molecular_trait_id.unique()[:3], 'minp', q.pvalue.min() if len(q) else None)
    q.to_csv(f'data/editorial_fixes/{qtd}_junction_region.tsv',sep='\t',index=False)
    manifest.append((tissue,qtd,url,len(lines),len(q)))
    if not len(q):
        rows.append(dict(tissue=tissue,qtd=qtd,n=n,status='junction_absent')); continue
    # index lookup
    ix=q[q.position==4206754]
    for gname,(g,W) in gwas.items():
        m=g.merge(q,left_on="base_pair_location",right_on="position",suffixes=('_g','_q'))
        b1=[];s1=[];b2=[];s2=[]
        for r in m.itertuples(index=False):
            r=r._asdict(); ea,oa=str(r['effect_allele']).upper(),str(r['other_allele']).upper(); ref,alt=str(r['ref']).upper(),str(r['alt']).upper()
            if ea==alt and oa==ref: beta=r['beta_g']
            elif ea==ref and oa==alt: beta=-r['beta_g']
            else: continue
            if pd.isna(beta) or r['standard_error']<=0 or pd.isna(r['beta_q']) or r['se']<=0: continue
            b1.append(beta);s1.append(r['standard_error']);b2.append(r['beta_q']);s2.append(r['se'])
        for p12 in [1e-5,5e-6,1e-6]:
            res=coloc_abf(b1,s1,b2,s2,p12=p12,W1=W,W2=0.15**2)
            rows.append(dict(tissue=tissue,qtd=qtd,n=n,gwas=gname,p12=p12,nsnps=len(b1),junction_minp=q.pvalue.min(),
                             index_beta=float(ix.beta.iloc[0]) if len(ix) else None,index_p=float(ix.pvalue.iloc[0]) if len(ix) else None,
                             PP_H3=res['PP.H3'],PP_H4=res['PP.H4'],status='ok'))
            print(tissue,gname,p12,'H4=%.3f H3=%.3f n=%d'%(res['PP.H4'],res['PP.H3'],len(b1)))
pd.DataFrame(rows).to_csv('results/tables/noncardiac_coloc_abf.tsv',sep='\t',index=False)
pd.DataFrame(manifest,columns=['tissue','qtd','url','region_lines','junction_rows']).to_csv('data/editorial_fixes/noncardiac_manifest.tsv',sep='\t',index=False)
