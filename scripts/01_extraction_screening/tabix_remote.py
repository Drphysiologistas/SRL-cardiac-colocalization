#!/usr/bin/env python3
"""Minimal remote tabix region query (pure python, HTTP range requests)."""
import gzip, struct, requests, io
S=requests.Session(); S.headers.update({"User-Agent":"srl-protocol/1.0"})
def reg2bins(beg,end):
 end-=1; bins=[]
 for k in range(1+(beg>>14),1+(end>>14)+1): bins.append(4681+k-1)  # placeholder replaced below
 bins=[]
 for shift,offset in [(14,4681),(17,585),(20,73),(23,9),(26,1)]:
  for k in range(offset+(beg>>shift), offset+(end>>shift)+1): bins.append(k)
 bins.append(0)
 return bins
def parse_tbi(data):
 raw=gzip.decompress(data); off=0
 assert raw[:4]==b"TBI\x01", raw[:4]; off=4
 n_ref,fmt,col_seq,col_beg,col_end,meta,skip,l_nm=struct.unpack_from("<8i",raw,off); off+=32
 names=raw[off:off+l_nm].split(b"\x00"); off+=l_nm
 refs={}
 for i in range(n_ref):
  n_bin,=struct.unpack_from("<i",raw,off); off+=4; bins={}
  for _ in range(n_bin):
   b,n_chunk=struct.unpack_from("<Ii",raw,off); off+=8; chunks=[]
   for _ in range(n_chunk):
    beg,end=struct.unpack_from("<QQ",raw,off); off+=16; chunks.append((beg,end))
   bins[b]=chunks
  n_intv,=struct.unpack_from("<i",raw,off); off+=4; ioff=struct.unpack_from(f"<{n_intv}Q",raw,off); off+=8*n_intv
  refs[names[i].decode()]=(bins,ioff)
 return {"format":fmt,"col_seq":col_seq-1,"col_beg":col_beg-1,"col_end":col_end-1,"meta":meta,"skip":skip,"refs":refs}
def fetch_range(url,start,end):  # inclusive
 import time
 for i in range(5):
  try:
   r=S.get(url,headers={"Range":f"bytes={start}-{end}"},timeout=120); r.raise_for_status(); assert r.status_code==206, f"range ignored status {r.status_code} len {len(r.content)}"; return r.content
  except Exception as e:
   print("range retry",i,e); time.sleep(3*(i+1))
 raise RuntimeError(url)
def query(url,chrom,beg,end):
 """beg/end 0-based half-open. Returns list of text lines (no header)."""
 import time
 for i in range(5):
  try:
   tbi=S.get(url+".tbi",timeout=120); tbi.raise_for_status(); break
  except Exception as e:
   print("tbi retry",i,e); time.sleep(3*(i+1))
 idx=parse_tbi(tbi.content)
 # try chrom name variants
 key=None
 for cand in [chrom,f"chr{chrom}",str(chrom)]:
  if cand in idx["refs"]: key=cand; break
 if key is None: raise KeyError(f"{chrom} not in {list(idx['refs'])[:10]}")
 bins,ioff=idx["refs"][key]
 chunks=[]
 for b in reg2bins(beg,end):
  chunks+=bins.get(b,[])
 if not chunks: return [],idx
 min_off=ioff[beg>>14] if (beg>>14)<len(ioff) else 0
 chunks=[c for c in chunks if c[1]>min_off]
 # merge overlapping virtual-offset spans
 spans=sorted((c[0]>>16,c[1]>>16) for c in chunks)
 merged=[]
 for s,e in spans:
  if merged and s<=merged[-1][1]+65536: merged[-1]=(merged[-1][0],max(merged[-1][1],e))
  else: merged.append((s,e))
 lines=[]
 for s,e in merged:
  data=fetch_range(url,s,e+65536)
  import zlib
  out=b""; pos=0
  while pos < len(data):
   d=zlib.decompressobj(31)
   try:
    out+=d.decompress(data[pos:pos+65536])
    out+=d.flush()
   except Exception:
    break
   consumed=len(data[pos:pos+65536])-len(d.unused_data)
   if consumed<=0: break
   pos+=consumed
  text=out.decode(errors="replace")
  for line in text.splitlines():
   if line.startswith("#"): continue
   f=line.split("\t")
   if len(f)<=max(idx["col_seq"],idx["col_beg"]): continue
   if f[idx["col_seq"]].replace("chr","")!=str(chrom): continue
   try: pos=int(f[idx["col_beg"]])
   except: continue
   # tabix col_beg is 1-based in file for BED? GWAS harmonised: base_pair_location 1-based, col_beg points to it; treat pos as 1-based
   if beg < pos <= end: lines.append(line)
 return sorted(set(lines),key=lambda x:int(x.split("\t")[idx["col_beg"]])),idx
if __name__=="__main__":
 import sys
 url=sys.argv[1]; lines,idx=query(url,"16",4100000,4350000)
 print(idx["col_seq"],idx["col_beg"],"lines",len(lines))
 for l in lines[:5]: print(l[:300])
