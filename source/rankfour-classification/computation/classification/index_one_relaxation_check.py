"""Bounded necessary-relaxation exclusions for the38 remaining index-one charts.
Generation requires numpy, scipy, sympy. --verify-only needs standard Python.
Every exclusion is accepted only after an exact rational dual identity check.
"""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction as F
from math import gcd
from functools import reduce
import json,time,sys
ROOT=Path(__file__).resolve().parent
source=json.loads((ROOT/'six-basis-output.json').read_text())
def verify(result,source):
 charts={tuple([e['graph_mask'],e['negative_mask']]):e for e in source['bases'] if e.get('index')==1}
 def multiply(B,c):return [sum(x*y for x,y in zip(row,c)) for row in B]
 def dot(a,b):return sum(x*y for x,y in zip(a,b))
 def invert(B):
  n=len(B);A=[[F(x) for x in row]+[F(int(i==j)) for j in range(n)] for i,row in enumerate(B)]
  for k in range(n):
   p=next(i for i in range(k,n) if A[i][k]);A[k],A[p]=A[p],A[k]
   scale=A[k][k];A[k]=[x/scale for x in A[k]]
   for i in range(n):
    if i!=k:
     scale=A[i][k];A[i]=[x-scale*y for x,y in zip(A[i],A[k])]
  return [row[n:] for row in A]
 pairs=list(combinations(range(6),2));seen=set()
 for cert in result['certificates']:
  key=tuple(cert['chart']);assert key in charts and key not in seen;seen.add(key)
  B=charts[key]['B'];inv=invert(B)
  tr=[sum(inv[i][i] for i in range(6))]+[2*inv[i][j] for i,j in pairs]
  total=[F(cert['alpha'])*x for x in tr];bound=F(0)
  for term in cert['terms']:
   weight=F(term['weight']);assert weight>=0
   v=term['c'] if term['kind']=='null' else term['v']
   assert len(v)==6 and all(isinstance(x,int) for x in v) and any(v)
   row=[sum(x*x for x in v)]+[2*v[i]*v[j] for i,j in pairs]
   if term['kind']=='null':
    assert dot(v,multiply(B,v))==0;row[0]-=1;rhs=0
   else:
    assert term['kind']=='psd' and term['sign'] in (-1,1)
    rhs=term['sign']*dot(v,multiply(B,v))
   total=[x+weight*y for x,y in zip(total,row)];bound+=weight*rhs
  assert total==[1]+[0]*15 and bound==F(cert['lower_bound']) and bound>F(3,2)
 remaining={tuple(x['chart']) for x in json.loads((ROOT/'weighted-basis-output.json').read_text())['remaining_charts'] if tuple(x['chart']) in charts}
 unexcluded=[tuple(x['chart']) for x in result['unexcluded_charts']]
 assert len(set(unexcluded))==len(unexcluded) and not seen.intersection(unexcluded)
 assert seen.union(unexcluded)==remaining and len(remaining)==result['input_charts']
if '--verify-only' in sys.argv:
 result=json.loads((ROOT/'index-one-relaxation-output.json').read_text());verify(result,source)
 print('Exact rational certificates and chart partition verified.');sys.exit(0)
import numpy as np
import sympy as sp
from scipy.optimize import linprog
remaining={tuple(x['chart']) for x in json.loads((ROOT/'weighted-basis-output.json').read_text())['remaining_charts']}
charts=[e for e in source['bases'] if e.get('index')==1 and (e['graph_mask'],e['negative_mask']) in remaining]
charts.sort(key=lambda e:(e['graph_mask'],e['negative_mask']))
assert len(charts)==38
pairs=list(combinations(range(6),2));basis=[]
for i,j in pairs:
 X=np.zeros((6,6));X[i,j]=X[j,i]=1;basis.append(X)
basis=np.array([np.eye(6)]+basis)
records=[];start=time.monotonic()
def canonint(v):
 v=tuple(int(x) for x in v);g=reduce(gcd,v)
 if g:v=tuple(x//abs(g) for x in v)
 return v if next(x for x in v if x)>0 else tuple(-x for x in v)
for e in charts:
 B=np.array(e['B'],dtype=np.int64);inv=np.array(sp.Matrix(e['B']).inv(),dtype=np.int64)
 vectors=[]
 for b in product((-1,0,1),repeat=6):
  if not any(b):continue
  c=inv@b
  if next(x for x in c if x)<0 or c@B@c:continue
  vectors.append(tuple(int(x) for x in c))
 def coeff(v):return [sum(x*x for x in v)]+[2*v[i]*v[j] for i,j in pairs]
 rows=[];rhs=[];metadata=[];scales=[]
 def add(row,right,meta):
  rows.append(row);rhs.append(int(right));metadata.append(meta);scales.append(max(max(abs(x) for x in row),abs(right),1))
 for c in vectors:
  row=coeff(c);row[0]-=1
  if any(row):add(row,0,{'kind':'null','c':c})
 seen=set()
 def addcut(v,sign):
  v=canonint(v)
  if (v,sign) in seen:return
  seen.add((v,sign));add(coeff(v),sign*int(np.array(v)@B@np.array(v)),{'kind':'psd','v':v,'sign':sign})
 for v in product((-1,0,1),repeat=6):
  if not any(v) or next(x for x in v if x)<0:continue
  for bsign in (-1,1):addcut(v,bsign)
 tracecoef=np.array([int(np.trace(inv))]+[2*int(inv[i,j]) for i,j in pairs],dtype=np.int64)
 def H(x):return np.einsum('k,kij->ij',x,basis)
 certificate=None
 for iteration in range(40):
  scalesn=np.array(scales);rn=np.array(rows,dtype=float)/scalesn[:,None];bn=np.array(rhs,dtype=float)/scalesn
  r=linprog(np.r_[1.,np.zeros(15)],A_ub=-rn,b_ub=-bn,A_eq=[tracecoef],b_eq=[0.],bounds=[(None,None)]*16,method='highs')
  assert r.success,r.message
  if r.fun>1.5000001:
   support=[i for i,w in enumerate(r.ineqlin.marginals) if w < -1e-8]
   M=sp.Matrix.hstack(*[sp.Matrix(rows[i]) for i in support],sp.Matrix(tracecoef.tolist()))
   sol=list(sp.linsolve((M,sp.Matrix([1]+[0]*15))))
   assert len(sol)==1 and not any(x.free_symbols for x in sol[0]),(len(support),M.rank())
   dual=sol[0];assert all(x>=0 for x in dual[:-1])
   lower=sum(dual[j]*rhs[i] for j,i in enumerate(support));assert lower>sp.Rational(3,2)
   certificate={'chart':[e['graph_mask'],e['negative_mask']],'iteration':iteration,'lower_bound':str(lower),'alpha':str(dual[-1]),'terms':[dict(metadata[i],weight=str(dual[j])) for j,i in enumerate(support) if dual[j]],'inequality_count':len(rows)}
   break
  mineig=0
  for sign in (-1,1):
   vals,U=np.linalg.eigh(H(r.x)-sign*B)
   mineig=min(mineig,min(vals))
   for k in range(6):
    if vals[k]<-1e-7:addcut(np.rint(U[:,k]*100000).astype(int),sign)
  if mineig>=-1e-7:break
 item={'chart':[e['graph_mask'],e['negative_mask']],'iterations':iteration+1,'certificate':certificate}
 records.append(item)
 print(item['chart'],'LP',r.fun,'iterations',iteration+1,'CERT',certificate is not None,'secs',time.monotonic()-start,flush=True)
result={'scope':'Exact rational LP dual exclusions from necessary convex relaxation; unexcluded charts are not asserted feasible. No SLSQP result or cached certificate input is used.',
 'input_charts':len(charts),'maximum_LP_rounds_per_chart':40,
 'initial_psd_grid':'primitive directions of {−1,0,1}^6 modulo sign; both signs of B',
 'adaptive_cut_rule':'for each eigenvalue below −1e−7 of H−sign*B, round its unit eigenvector times100000 to an integer vector and divide its gcd',
 'certificates':[r['certificate'] for r in records if r['certificate']],
 'unexcluded_charts':[{'chart':r['chart'],'LP_rounds':r['iterations']} for r in records if not r['certificate']]}
verify(result,source)
(ROOT/'index-one-relaxation-output.json').write_text(json.dumps(result,indent=2)+'\n')
print('Exact exclusions:',len(result['certificates']),'Unexcluded:',len(result['unexcluded_charts']),'elapsed:',time.monotonic()-start)
