#!/usr/bin/env python3
"""Extract chr16 SRL region from downloaded GWAS Catalog files; descriptive lookup."""
import gzip, csv, re
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
DL=BASE/"data/stronger_angle/gwascatalog"; TAB=BASE/"results/tables"; REG=BASE/"data/stronger_angle/regions"; REG.mkdir(exist_ok=True)
# GRCh38 window 4.10-4.35Mb; GRCh37 approx +50001 offset at locus (verified at index); use wider GRCh37 window then flag build
WIN38=(4100000,4350000); WIN37=(4150001,4400001)
summary=[]
for path in sorted(DL.glob("*.gz")):
 acc=path.name.split("_")[0]
 out=REG/f"{acc}_chr16_region.tsv"
 n=0; header=None; rows=[]
 with gzip.open(path,"rt",errors="replace") as fh:
  header=fh.readline().rstrip("\n").split("\t")
  idx={c.lower():i for i,c in enumerate(header)}
  def col(names):
   for nm in names:
    if nm in idx: return idx[nm]
   return None
  ci_chr=col(["chromosome","chr","chrom","#chrom","hm_chrom"])
  ci_pos=col(["base_pair_location","bp","pos","position","hm_pos","basepair_location"])
  ci_rsid=col(["rsid","rs_id","snp","variant_id","hm_rsid","markername","snpid"])
  print(acc,header)
  print(" cols chr/pos/rsid",ci_chr,ci_pos,ci_rsid)
  for line in fh:
   f=line.rstrip("\n").split("\t")
   if ci_chr is None or ci_pos is None or len(f)<=max(ci_chr,ci_pos): continue
   chrom=f[ci_chr].replace("chr","")
   if chrom!="16": continue
   try: pos=int(float(f[ci_pos]))
   except: continue
   if WIN38[0]<=pos<=WIN38[1] or WIN37[0]<=pos<=WIN37[1]:
    rows.append(f); n+=1
 with open(out,"w",newline="") as fh:
  w=csv.writer(fh,delimiter="\t"); w.writerow(header); w.writerows(rows)
 summary.append([acc,path.name,n,";".join(header)])
 print(acc,"region rows (union of b37/b38 windows)",n)
with open(TAB/"gwascatalog_region_counts.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["accession","file","region_rows_union_windows","header"]); w.writerows(summary)
