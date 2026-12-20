#!/usr/bin/env python3
"""GWAS Catalog v2 replication search, 2026-12-19.
Queries: efo_trait=hypertrophic cardiomyopathy (MONDO_0005045),
efo_trait=heart rate (OBA_1001087; pulse GCST90691730 maps here),
disease_trait=Pulse rate / resting heart rate (reported-trait substring checks).
Saves raw JSON pages + candidate TSV."""
import urllib.request, urllib.parse, json, csv, os, datetime, time
BASE="https://www.ebi.ac.uk/gwas/rest/api/v2/studies"
OUT=os.path.dirname(os.path.abspath(__file__))
def get(url):
    req=urllib.request.Request(url, headers={'Accept':'application/json','User-Agent':'SRL-replication-search/1.0 (research)'})
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode())
def fetch_all(label, params):
    studies=[]; page=0; total=None; urls=[]
    while True:
        p=dict(params, size=100, page=page)
        url=BASE+"?"+urllib.parse.urlencode(p); urls.append(url)
        d=get(url)
        json.dump(d, open(os.path.join(OUT,f"gwascat_{label}_page{page}.json"),"w"), indent=1)
        total=d['page']['totalElements']
        studies += d.get('_embedded',{}).get('studies',[])
        print(label, "page",page,"total",total,"got",len(studies), flush=True)
        if len(studies)>=total or not d.get('_embedded'): break
        page+=1; time.sleep(0.3)
    return studies,total,urls

queries=[
 ("hcm_efo",{'efo_trait':'hypertrophic cardiomyopathy'}),
 ("heartrate_efo",{'efo_trait':'heart rate'}),
 ("pulse_disease",{'disease_trait':'Pulse rate'}),
 ("restinghr_disease",{'disease_trait':'resting heart rate'}),
 ("pulse_efo",{'efo_trait':'pulse rate'}),
 ("restinghr_efo",{'efo_trait':'resting heart rate'}),
]
log=[]; allrows={}
for label,params in queries:
    studies,total,urls=fetch_all(label,params)
    log.append({'label':label,'params':str(params),'urls':" ; ".join(urls),'totalElements':total,'retrieved':len(studies),
                'date_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
    for s in studies:
        acc=s['accession_id']
        r=allrows.setdefault(acc,{'accession':acc,'queries':[],'trait':s.get('disease_trait'),
            'efo_traits':";".join(f"{e['efo_id']}:{e['efo_trait']}" for e in s.get('efo_traits',[])),
            'pubmed_id':s.get('pubmed_id'),'initial_sample_size':s.get('initial_sample_size'),
            'replication_sample_size':s.get('replication_sample_size'),
            'full_summary_stats_available':s.get('full_summary_stats_available'),
            'snp_count':s.get('snp_count')})
        r['queries'].append(label)
with open(os.path.join(OUT,"search_log.tsv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(log[0]),delimiter="\t"); w.writeheader(); w.writerows(log)
rows=sorted(allrows.values(),key=lambda r:r['accession'])
for r in rows: r['queries']=";".join(r['queries'])
with open(os.path.join(OUT,"replication_candidates_raw.tsv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t"); w.writeheader(); w.writerows(rows)
print("unique candidates",len(rows))
for r in rows:
    if 'hcm_efo' in r['queries'] or 'pulse' in r['queries'] or 'resting' in r['queries']:
        print(r['accession'],r['queries'],r['full_summary_stats_available'],r['pubmed_id'],r['trait'],'|',r['initial_sample_size'])
