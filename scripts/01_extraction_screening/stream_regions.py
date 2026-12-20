#!/usr/bin/env python3
import requests, gzip, hashlib, csv, sys
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
REG=BASE/"data/stronger_angle/regions"; TAB=BASE/"results/tables"
jobs=[
 ("GCST90624624","GRCh37","https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90624001-GCST90625000/GCST90624624/GCST90624624.tsv.gz"),
 ("GCST006624","GRCh37","https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006624/Evangelou_30224653_SBP.txt.gz"),
 ("GCST006630","GRCh37","https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006630/Evangelou_30224653_DBP.txt.gz"),
 ("GCST009541","GRCh38_harmonised","https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009541/harmonised/31919418-GCST009541-EFO_0003144.h.tsv.gz"),
]
only=sys.argv[1:] or None
rows=[]
for acc,build,url in jobs:
 if only and acc not in only: continue
 win=(4006755,4506755) if build=="GRCh37" else (3956754,4456754)
 out=REG/f"{acc}_chr16_region_{build}.tsv"
 print(acc,build,url,flush=True)
 n=0; total=0; sha=hashlib.sha256(); header=None
 with requests.get(url,stream=True,timeout=120) as r:
  r.raise_for_status()
  # tee hash via raw read wrapper
  class Tee:
   def __init__(s,raw): s.raw=raw
   def read(s,n=-1):
    d=s.raw.read(n); sha.update(d); return d
   def readable(s): return True
  gz=gzip.GzipFile(fileobj=Tee(r.raw))
  with open(out,"w") as fh:
   for rawline in gz:
    line=rawline.decode(errors="replace").rstrip("\r\n")
    if header is None:
     header=line; fh.write(header+"\n"); print(acc,"header",header,flush=True); continue
    total+=1
    f=line.split("\t")
    # detect chr/pos
    chrom=pos=None
    if acc.startswith("GCST0066"):  # MarkerName CHR:POS:TYPE
     parts=f[0].split(":")
     if len(parts)>=2: chrom,pos=parts[0],parts[1]
    else:
     chrom,pos=f[0],f[1]
    if str(chrom).replace("chr","")!="16": continue
    try: pos=int(float(pos))
    except: continue
    if win[0]<=pos<=win[1]:
     fh.write(line+"\n"); n+=1
 print(acc,"total rows",total,"region",n,"sha256_fullfile",sha.hexdigest(),flush=True)
 rows.append([acc,build,url,total,n,sha.hexdigest(),str(out.relative_to(BASE))])
with open(TAB/"gwascatalog_streamed_regions.tsv","a",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerows(rows)
