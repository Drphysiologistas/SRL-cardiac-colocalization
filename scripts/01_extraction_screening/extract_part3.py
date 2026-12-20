#!/usr/bin/env python3
import requests, json, csv, hashlib, re, time, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from tabix_remote import query, fetch_range
import zlib
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
OUT=BASE/"data/stronger_angle"; TAB=BASE/"results/tables"; REG=OUT/"regions"; REG.mkdir(exist_ok=True)
S=requests.Session(); S.headers.update({"User-Agent":"srl-protocol/1.0"})
candidates={
 "QRS":["GCST90179162","GCST90624624"],
 "heart_rate_pulse":["GCST90476338","GCST90476334","GCST90691730"],
 "blood_pressure":["GCST006624","GCST006630","GCST006629","GCST90476403"],
 "HCM":["GCST90435257"],
 "heart_failure":["GCST009541"],
 "LV_mass":["GCST90435260","GCST90244711"],
 "LV_volume":["GCST90797571","GCST90797574"],
}
def bin_url(acc):
 n=int(acc[4:]); w=len(acc[4:]); s=((n-1)//1000)*1000+1
 return f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{s:0{w}d}-GCST{s+999:0{w}d}/{acc}/"
def listing(url):
 for i in range(5):
  try:
   r=S.get(url,timeout=30)
   if r.status_code==404: return []
   r.raise_for_status()
   return [x for x in re.findall(r'href="([^"]+)"',r.text) if not x.startswith("?") and not x.startswith("/") and x!="../"]
  except Exception as e: print("listing retry",url,e); time.sleep(3*(i+1))
 return []
def header_of(url):
 data=fetch_range(url,0,65536)
 d=zlib.decompressobj(31); out=d.decompress(data)
 return out.decode(errors="replace").splitlines()[0]
rows=[]; manifest=[]
for fam,accs in candidates.items():
 for acc in accs:
  base=bin_url(acc)
  if list(REG.glob(acc+"_chr16_*_harmonised.tsv")):
   print(acc,"already extracted, skip"); continue
  files=listing(base); harm=listing(base+"harmonised/") if "harmonised/" in files else []
  print(acc,files,"harm",harm)
  (OUT/f"gwascat_listing_{acc}.json").write_text(json.dumps({"dir":base,"files":files,"harmonised":harm},indent=1))
  hfile=[f for f in harm if f.endswith(".h.tsv.gz")]
  if hfile and (hfile[0]+".tbi") in harm:
   url=base+"harmonised/"+hfile[0]
   # size via HEAD
   size=""
   for i in range(3):
    try:
     hr=S.head(url,timeout=60); size=hr.headers.get("Content-Length",""); break
    except Exception as e: print("head retry",e); time.sleep(3)
   hdr=header_of(url)
   lines,idx=query(url,"16",3956754,4456754)
   out=REG/f"{acc}_chr16_3956754_4456754_harmonised.tsv"
   out.write_text(hdr+"\n"+"\n".join(lines)+"\n")
   sha=hashlib.sha256(out.read_bytes()).hexdigest()
   manifest.append([str(out.relative_to(BASE)),url+" (tabix region chr16:3956754-4456754; full file bytes="+str(size)+")",out.stat().st_size,sha])
   rows.append([fam,acc,"harmonised_tabix",url,size,len(lines),hdr])
   print(acc,"region lines",len(lines))
  else:
   rows.append([fam,acc,"no_harmonised_tabix",base,"",0,"files="+",".join(files)])
with open(TAB/"gwascatalog_region_extraction.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["family","accession","method","url","full_file_bytes","region_rows","header_or_note"]); w.writerows(rows)
with open(OUT/"manifest_part3.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["path","source_url","bytes","sha256"]); w.writerows(manifest)
print(rows)
