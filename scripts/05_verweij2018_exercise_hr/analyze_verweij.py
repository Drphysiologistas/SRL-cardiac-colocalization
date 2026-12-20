import gzip, os, json, csv, sys
base="/home/hatch/workspace/research/srl-conjecture-protocol/data/verweij2018"
traits=[("Hrinc","Hrinc.GWAS.Exericise.ECG.gz","GCST005845"),
("HRR10","HRR10.GWAS.Exericise.ECG.gz","GCST005846"),
("HRR20","HRR20.GWAS.Exericise.ECG.gz","GCST005847"),
("HRR30","HRR30.GWAS.Exericise.ECG.gz","GCST005850"),
("HRR40","HRR40.GWAS.Exericise.ECG.gz","GCST005849"),
("HRR50","HRR50.GWAS.Exericise.ECG.gz","GCST005848")]
targets={"rs58255304","rs9924822","rs889807"}
# GRCh37 region corresponding to GRCh38 4.10-4.35Mb, offset +50001 at locus
lo,hi=4150001,4400001
out={}
for trait,fn,acc in traits:
    path=os.path.join(base,fn)
    region=[]; hits=[]; n=0; header=None; minrow=None
    with gzip.open(path,'rt',errors='replace') as f:
        header=f.readline().rstrip('\n').split()
        idx={c:i for i,c in enumerate(header)}
        print(trait,acc,"header",header,flush=True)
        for line in f:
            n+=1
            p=line.rstrip('\n').split()
            if len(p)<len(header): continue
            # chr col
            try:
                chrom=p[idx.get('chr',1)]; bp=int(float(p[idx.get('bp',2)]))
            except Exception:
                continue
            old=p[idx['oldID']] if 'oldID' in idx else ''
            if old in targets:
                hits.append(p)
            if chrom in ('16','chr16') and lo<=bp<=hi:
                region.append(p)
                try:
                    pv=float(p[idx['pval']])
                except: pv=1
                if minrow is None or pv<float(minrow[idx['pval']]): minrow=p
    out[trait]={"accession":acc,"file":fn,"header":header,"n_rows":n,"hits":hits,"region_n":len(region),"region_min":minrow,
                "region_sorted_top10":sorted(region,key=lambda r: float(r[idx['pval']]))[:10]}
    print(trait,"rows",n,"hits",hits,"region_n",len(region),"min",minrow,flush=True)
    # save region extract
    with open(os.path.join(base,f"region_chr16_{lo}_{hi}_{trait}.tsv"),'w',newline='') as o:
        w=csv.writer(o,delimiter='\t'); w.writerow(header); w.writerows(region)
json.dump(out,open(os.path.join(base,"srl_lookup_raw.json"),'w'),indent=2)
print("DONE")
