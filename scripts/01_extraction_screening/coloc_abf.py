#!/usr/bin/env python3
"""coloc.abf (Giambartolomei et al. 2014) reimplementation.
Wakefield ABF per variant: lbf = 0.5*(log(V/(V+W)) + W/(V+W)*z^2), V=se^2.
H0=1; H1=p1*S1; H2=p2*S2; H3=p1*p2*(S1*S2-S12); H4=p12*S12,
S1=sum ABF1, S2=sum ABF2, S12=sum ABF1*ABF2 over shared variants."""
import math
def _lse(xs):
 m=max(xs); return m+math.log(sum(math.exp(x-m) for x in xs))
def log_abf(beta,se,W):
 V=se*se; z=beta/se
 return 0.5*(math.log(V/(V+W)) + (W/(V+W))*z*z)
def coloc_abf(b1,s1,b2,s2,p1=1e-4,p2=1e-4,p12=1e-5,W1=0.15**2,W2=0.15**2):
 assert len(b1)==len(b2)==len(s1)==len(s2) and len(b1)>0
 l1=[log_abf(b,s,W1) for b,s in zip(b1,s1)]
 l2=[log_abf(b,s,W2) for b,s in zip(b2,s2)]
 L1=_lse(l1); L2=_lse(l2); L12=_lse([a+b for a,b in zip(l1,l2)])
 # log H3 term: log(exp(L1+L2)-exp(L12))
 a=L1+L2
 logH3 = math.log(p1)+math.log(p2)+ (a+math.log1p(-math.exp(L12-a)) if L12<a else -math.inf)
 logs=[0.0, math.log(p1)+L1, math.log(p2)+L2, logH3, math.log(p12)+L12]
 tot=_lse(logs)
 pp=[math.exp(x-tot) for x in logs]
 return {"nsnps":len(b1),"PP.H0":pp[0],"PP.H1":pp[1],"PP.H2":pp[2],"PP.H3":pp[3],"PP.H4":pp[4],
         "logS1":L1,"logS2":L2,"logS12":L12}
if __name__=="__main__":
 # synthetic sanity: shared signal at variant 0 in both; distinct signals variant0 vs variant1
 n=200; se=[0.05]*n
 b=[0.0]*n; b[0]=0.5
 print("shared",coloc_abf(b,se,b,se))
 b2=[0.0]*n; b2[1]=0.5
 print("distinct",coloc_abf(b,se,b2,se))
 print("null",coloc_abf([0.0]*n,se,[0.0]*n,se))
