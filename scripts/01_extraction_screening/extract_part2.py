#!/usr/bin/env python3
import requests, json, csv, hashlib, re, time, gzip, os
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
OUT=BASE/"data/stronger_angle"; TAB=BASE/"results/tables"; DL=OUT/"gwascatalog"; DL.mkdir(parents=True,exist_ok=True)
H={"Accept":"application/json","User-Agent":"srl-protocol/1.0 (research)"}
S=requests.Session(); S.headers.update(H)
manifest=[]
def save(name,obj,url):
 p=OUT/name; txt=json.dumps(obj,indent=1) if not isinstance(obj,str) else obj
 p.write_text(txt); manifest.append([str(p.relative_to(BASE)),url,len(txt.encode()),hashlib.sha256(txt.encode()).hexdigest()]); return p
def get(url,params=None,tries=4):
 for i in range(tries):
  try:
   r=S.get(url,params=params,timeout=90); print(url,params,r.status_code,len(r.content)); return r
  except Exception as e:
   print("retry",url,e); time.sleep(3*(i+1))
 raise RuntimeError(url)

# OT QTL colocalisation for GWAS credible sets
OT="https://api.platform.opentargets.org/api/v4/graphql"
cs=list(csv.DictReader(open(TAB/"opentargets_credible_sets.tsv"),delimiter="\t"))
gwas=[r for r in cs if r["studyType"]=="gwas"]
rows=[]
for r in gwas:
 lid=r["studyLocusId"]
 q='{ credibleSet(studyLocusId:"%s"){ studyId studyType colocalisation(studyTypes:[eqtl,sqtl,tuqtl,pqtl],page:{index:0,size:200}){ count rows{ colocalisationMethod h3 h4 clpp numberColocalisingVariants rightStudyType otherStudyLocus{ studyId studyType study{ traitFromSource } } } } } }'%lid
 resp=S.post(OT,json={"query":q},timeout=120); j=resp.json(); save(f"opentargets_gwas_qtl_coloc_{r['studyId']}.json",j,OT+" POST "+q[:250])
 csx=(j.get("data") or {}).get("credibleSet") or {}
 for x in ((csx.get("colocalisation") or {}).get("rows") or []):
  o=x.get("otherStudyLocus") or {}
  rows.append([r["studyId"],r["trait"],lid,o.get("studyId"),x.get("rightStudyType"),(o.get("study") or {}).get("traitFromSource"),x.get("colocalisationMethod"),x.get("h3"),x.get("h4"),x.get("clpp"),x.get("numberColocalisingVariants")])
 print(r["studyId"],"qtl coloc rows",len([x for x in rows if x[0]==r["studyId"]]))
with open(TAB/"opentargets_gwas_qtl_colocalisation.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["gwasStudyId","gwasTrait","studyLocusId","qtlStudyId","qtlType","qtlTrait","method","h3","h4","clpp","nColocVariants"]); w.writerows(rows)

# GWAS Catalog inventory
candidates={
 "QRS":["GCST90179162","GCST90624624"],
 "heart_rate_pulse":["GCST90476338","GCST90476334","GCST90691730"],
 "blood_pressure":["GCST006624","GCST006630","GCST006629","GCST90476403"],
 "HCM":["GCST90435257"],
 "heart_failure":["GCST009541"],
 "LV_mass":["GCST90435260","GCST90244711"],
 "LV_volume":["GCST90797571","GCST90797574"],
}
B="https://www.ebi.ac.uk/gwas/rest/api/v2"
def bin_url(acc):
 n=int(acc[4:]); w=len(acc[4:]); s=((n-1)//1000)*1000+1
 return f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{s:0{w}d}-GCST{s+999:0{w}d}/{acc}/"
inv=[]
allacc=[]
for fam,accs in candidates.items():
 for acc in accs:
  allacc.append(acc)
  r=get(f"{B}/studies/{acc}"); j=r.json() if r.headers.get("content-type","").find("json")>=0 else {}
  save(f"gwascat_study_{acc}.json",j,f"{B}/studies/{acc}")
  # ancestry via ancestries endpoint if present in links? try studies/{acc}/ancestries
  anc=""
  try:
   r2=get(f"{B}/studies/{acc}/ancestries"); j2=r2.json(); save(f"gwascat_ancestries_{acc}.json",j2,f"{B}/studies/{acc}/ancestries")
   anc=json.dumps(j2)[:500]
  except Exception as e: anc=f"error {e}"
  inv.append([fam,acc,j.get("disease_trait"),j.get("pubmed_id"),j.get("initial_sample_size"),j.get("full_summary_stats_available"),bin_url(acc),anc])
# LV EF/volume efo search
for trait in ["left ventricular systolic function measurement","left ventricular diastolic function measurement","left ventricular ejection fraction","left ventricular end-diastolic volume","left ventricular end-systolic volume"]:
 r=get(f"{B}/studies",params={"efo_trait":trait,"size":100,"page":0}); j=r.json()
 save("gwascat_efo_"+re.sub(r'[^A-Za-z0-9]+','_',trait)+".json",j,f"{B}/studies?efo_trait={trait}")
 studies=(j.get("_embedded") or {}).get("studies",[])
 print("EFO",trait,len(studies),j.get("page"))
 for s in studies:
  if s.get("full_summary_stats_available"):
   inv.append(["LV_EF_volume_candidate",s.get("accession_id"),s.get("disease_trait"),s.get("pubmed_id"),s.get("initial_sample_size"),s.get("full_summary_stats_available"),bin_url(s["accession_id"]),"efo:"+trait])
with open(TAB/"gwascatalog_inventory.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["family","accession","trait","pubmed_id","initial_sample_size","full_summary_stats_available","ftp_dir","ancestry_or_note"]); w.writerows(inv)

# FTP listings + download harmonised preferred, else main tsv.gz, if <2GB
def listing(url):
 r=get(url); 
 if r.status_code!=200: return []
 return [x for x in re.findall(r'href="([^"]+)"',r.text) if not x.startswith("?") and not x.startswith("/") and x!="../"]
downloads=[]
for fam,accs in candidates.items():
 for acc in accs:
  base=bin_url(acc); files=listing(base); print(acc,"files",files)
  harm=[]
  if "harmonised/" in files:
   harm=listing(base+"harmonised/"); print(acc,"harmonised",harm)
  save(f"gwascat_listing_{acc}.json",{"dir":base,"files":files,"harmonised":harm},base)
  # choose file: harmonised *.h.tsv.gz or *.tsv.gz ; else main *.tsv.gz/*.gz not meta/md5/readme
  choice=None; choice_url=None
  for f in harm:
   if f.endswith(".gz"): choice=f; choice_url=base+"harmonised/"+f; break
  if not choice:
   for f in files:
    if f.endswith(".gz"): choice=f; choice_url=base+f; break
  if not choice:
   downloads.append([fam,acc,"","","no downloadable gz in listing"]); continue
  # HEAD size
  try:
   hr=S.head(choice_url,timeout=60,allow_redirects=True); size=int(hr.headers.get("Content-Length") or 0)
  except Exception as e: size=0; print("HEAD fail",acc,e)
  print(acc,"choice",choice_url,size)
  if size>2_000_000_000:
   downloads.append([fam,acc,choice_url,size,"skipped >2GB"]); continue
  dest=DL/f"{acc}_{choice}"
  if not dest.exists() or (size and dest.stat().st_size!=size):
   import subprocess
   for attempt in range(6):
    rc=subprocess.run(["curl","-L","--retry","5","--retry-all-errors","-C","-","-o",str(dest),choice_url]).returncode
    if size and dest.exists() and dest.stat().st_size==size: break
    if rc==0 and (not size or dest.stat().st_size==size): break
    print("curl attempt",attempt,"rc",rc,"size",dest.stat().st_size if dest.exists() else 0,"expected",size); time.sleep(5)
  sha=hashlib.sha256(dest.read_bytes()).hexdigest() if dest.stat().st_size<3_000_000_000 else ""
  manifest.append([str(dest.relative_to(BASE)),choice_url,dest.stat().st_size,sha])
  downloads.append([fam,acc,choice_url,dest.stat().st_size,"downloaded "+str(dest.relative_to(BASE))])
with open(TAB/"gwascatalog_downloads.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["family","accession","url","bytes","status"]); w.writerows(downloads)
with open(OUT/"manifest_part2.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["path","source_url","bytes","sha256"]); w.writerows(manifest)
print("done",downloads)
