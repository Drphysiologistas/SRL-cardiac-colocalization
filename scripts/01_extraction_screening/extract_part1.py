#!/usr/bin/env python3
import requests, json, csv, hashlib, os, time
from pathlib import Path
BASE=Path.home()/"workspace/research/srl-conjecture-protocol"
OUT=BASE/"data/stronger_angle"; TAB=BASE/"results/tables"
OUT.mkdir(parents=True,exist_ok=True); TAB.mkdir(parents=True,exist_ok=True)
H={"Accept":"application/json","User-Agent":"srl-protocol/1.0 (research)"}
manifest=[]
def save(name,obj,url):
 p=OUT/name; txt=json.dumps(obj,indent=1) if not isinstance(obj,str) else obj
 p.write_text(txt); manifest.append([str(p.relative_to(BASE)),url,len(txt.encode()),hashlib.sha256(txt.encode()).hexdigest()]); return p
def get(url):
 r=requests.get(url,headers=H,timeout=90); print(url,r.status_code,len(r.content))
 try: j=r.json()
 except: j={"_text":r.text[:2000],"_status":r.status_code}
 return r.status_code,j

# 1 Ensembl variation both builds + LD all superpops
variants=["rs58255304","rs9924822","rs889807"]
harm=[]
for build,host in [("GRCh38","https://rest.ensembl.org"),("GRCh37","https://grch37.rest.ensembl.org")]:
 for v in variants:
  url=f"{host}/variation/human/{v}?content-type=application/json"
  st,j=get(url); save(f"ensembl_{build}_{v}.json",j,url)
  for m in j.get("mappings",[]) if isinstance(j,dict) else []:
   harm.append([v,build,m.get("seq_region_name"),m.get("start"),m.get("end"),m.get("allele_string"),m.get("strand"),j.get("minor_allele"),j.get("MAF"),j.get("var_class"),j.get("most_severe_consequence")])
with open(TAB/"harmonisation.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow("rsid build chrom start end allele_string strand minor_allele MAF var_class consequence".split()); w.writerows(harm)

ldrows=[]
for pop in ["EUR","AFR","EAS","SAS","AMR"]:
 for proxy in ["rs9924822","rs889807"]:
  url=f"https://rest.ensembl.org/ld/human/pairwise/rs58255304/{proxy}?population_name=1000GENOMES:phase_3:{pop}&content-type=application/json"
  st,j=get(url); save(f"ensembl_ld_{pop}_{proxy}.json",j,url)
  if isinstance(j,list) and j:
   for row in j: ldrows.append([pop,"rs58255304",proxy,row.get("r2"),row.get("d_prime")])
  else: ldrows.append([pop,"rs58255304",proxy,"",""])
  time.sleep(0.2)
with open(TAB/"ld_index_proxies.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["population","variant1","variant2","r2","d_prime"]); w.writerows(ldrows)
print("LD",ldrows)

# 2 Open Targets
OT="https://api.platform.opentargets.org/api/v4/graphql"
def gql(q,name):
 r=requests.post(OT,json={"query":q},headers=H,timeout=120); print(name,r.status_code,len(r.content))
 j=r.json(); save(name,j,OT+" POST "+q[:300]); return j
V="16_4206754_TC_T"
gql('{ variant(variantId:"%s"){ id chromosome position referenceAllele alternateAllele rsIds hgvsId mostSevereConsequence{label} alleleFrequencies{populationName alleleFrequency} dbXrefs{id source} } }'%V,"opentargets_variant.json")
cs=gql('{ variant(variantId:"%s"){ credibleSets(page:{index:0,size:100}){ count rows{ studyLocusId studyId studyType finemappingMethod pValueMantissa pValueExponent beta standardError sampleSize confidence locus(variantIds:["%s"]){ rows{ posteriorProbability is95CredibleSet is99CredibleSet r2Overall variant{id} } } study{ id traitFromSource publicationFirstAuthor pubmedId hasSumstats } } } } }'%(V,V),"opentargets_credible_sets.json")
rows=cs.get("data",{}).get("variant",{}).get("credibleSets",{}).get("rows",[]) if isinstance(cs,dict) else []
print("OT credible sets",len(rows), cs.get("data",{}).get("variant",{}).get("credibleSets",{}).get("count") if rows else cs)
# colocalisation per credible set (all study types)
coloc_all={}
for i,row in enumerate(rows):
 lid=row["studyLocusId"]
 q='{ credibleSet(studyLocusId:"%s"){ studyId studyType colocalisation(page:{index:0,size:200}){ count rows{ colocalisationMethod h3 h4 clpp numberColocalisingVariants rightStudyType otherStudyLocus{ studyId studyType study{ traitFromSource } } } } } }'%lid
 j=gql(q,f"opentargets_coloc_{lid}.json"); coloc_all[lid]=j
 time.sleep(0.1)
save("opentargets_coloc_all.json",coloc_all,OT+" (per-credible-set colocalisation queries)")

# summary tables
def pval(m,e):
 try: return float(m)*10**int(e)
 except: return ""
with open(TAB/"opentargets_credible_sets.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["studyLocusId","studyId","studyType","trait","finemapping","p","beta","betaSE","sampleSize","PIP_index","in95","in99","r2Overall","hasSumstats","pubmedId"])
 for r in rows:
  loc=(r.get("locus") or {}).get("rows") or [{}]; l=loc[0] if loc else {}
  st=r.get("study") or {}
  w.writerow([r.get("studyLocusId"),r.get("studyId"),r.get("studyType"),st.get("traitFromSource"),r.get("finemappingMethod"),pval(r.get("pValueMantissa"),r.get("pValueExponent")),r.get("beta"),r.get("standardError"),r.get("sampleSize"),l.get("posteriorProbability"),l.get("is95CredibleSet"),l.get("is99CredibleSet"),l.get("r2Overall"),st.get("hasSumstats"),st.get("pubmedId")])
with open(TAB/"opentargets_colocalisation.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["leftStudyLocusId","leftStudyId","leftStudyType","rightStudyId","rightStudyType","rightTrait","method","h3","h4","clpp","nColocVariants"])
 for lid,j in coloc_all.items():
  csx=(j.get("data") or {}).get("credibleSet") or {}
  for r in ((csx.get("colocalisation") or {}).get("rows") or []):
   o=r.get("otherStudyLocus") or {}; ost=o.get("study") or {}
   w.writerow([lid,csx.get("studyId"),csx.get("studyType"),o.get("studyId"),r.get("rightStudyType") or o.get("studyType"),ost.get("traitFromSource"),r.get("colocalisationMethod"),r.get("h3"),r.get("h4"),r.get("clpp"),r.get("numberColocalisingVariants")])

# 4 GTEx
G="https://gtexportal.org/api/v2"
# gene versions
for ds,gv in [("gtex_v8","v26"),("gtex_v10","v39")]:
 url=f"{G}/reference/gene?geneId=SRL&gencodeVersion={gv}&genomeBuild=GRCh38%2Fhg38"
 st,j=get(url); save(f"gtex_gene_{ds}.json",j,url); print(ds,j)
def gtex_pull(kind,tissue,ds,gid):
 rows=[];page=0
 while True:
  url=f"{G}/association/{kind}?gencodeId={gid}&tissueSiteDetailId={tissue}&datasetId={ds}&itemsPerPage=250&page={page}"
  st,j=get(url)
  data=j.get("data",[]) if isinstance(j,dict) else []
  rows+=data
  total=(j.get("paging_info") or {}).get("totalNumberOfItems",len(rows)) if isinstance(j,dict) else len(rows)
  if (page+1)*250>=total or not data: break
  page+=1
 save(f"gtex_{ds}_{kind}_{tissue}.json",rows,f"{G}/association/{kind}?gencodeId={gid}&tissueSiteDetailId={tissue}&datasetId={ds}")
 return rows
# determine gencode ids from gene query files
gids={}
for ds in ["gtex_v8","gtex_v10"]:
 j=json.loads((OUT/f"gtex_gene_{ds}.json").read_text())
 data=j.get("data") or []
 gids[ds]=data[0].get("gencodeId") if data else "ENSG00000185739.13"
print("gids",gids)
gtex_rows=[]
for ds in ["gtex_v8","gtex_v10"]:
 for tissue in ["Heart_Left_Ventricle","Muscle_Skeletal"]:
  for kind in ["singleTissueEqtl","singleTissueSqtl"]:
   rows=gtex_pull(kind,tissue,ds,gids[ds]); print(ds,tissue,kind,len(rows))
   for r in rows:
    gtex_rows.append([ds,tissue,kind,r.get("variantId"),r.get("snpId"),r.get("phenotypeId") or r.get("gencodeId"),r.get("pValue"),r.get("nes"),r.get("maf")])
with open(TAB/"gtex_srl_significant_pairs.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["dataset","tissue","kind","variantId","snpId","phenotypeId","pValue","nes","maf"]); w.writerows(gtex_rows)

with open(OUT/"manifest_part1.tsv","w",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["path","source_url","bytes","sha256"]); w.writerows(manifest)
print("done manifest",len(manifest))
