"""Regenerate two exact Rankin-equality/D4 reductions.
Requires numpy, scipy, sympy. No stored LP witness is an input.
"""
from pathlib import Path
from itertools import product,combinations
import json
import numpy as np
import sympy as s
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parent
source=json.loads((ROOT/'six-basis-output.json').read_text())['bases']
pairs=list(combinations(range(6),2));results=[]
def row(v):return [sum(x*x for x in v)]+[2*v[i]*v[j] for i,j in pairs]
for key in [(759,0),(5919,256)]:
 entry=next(e for e in source if (e['graph_mask'],e['negative_mask'])==key)
 assert entry['index']==1
 B=s.Matrix(entry['B']);inv=B.inv();rows=[];rhs=[];meta=[];scales=[]
 def add(a,b,term):
  rows.append(a);rhs.append(b);meta.append(term);scales.append(max(max(abs(x) for x in a),abs(b),1))
 for bb in product((-1,0,1),repeat=6):
  if not any(bb):continue
  c=inv*s.Matrix(bb)
  if next(x for x in c if x)<0 or (c.T*B*c)[0]:continue
  assert all(x.q==1 for x in c);c=[int(x) for x in c]
  a=row(c);a[0]-=1
  if any(a):add(a,0,{'kind':'null','c':c})
 for v in product((-1,0,1),repeat=6):
  if not any(v) or next(x for x in v if x)<0:continue
  for sign in (-1,1):add(row(v),int(sign*(s.Matrix(v).T*B*s.Matrix(v))[0]),{'kind':'psd','v':v,'sign':sign})
 tr=[int(s.trace(inv))]+[int(2*inv[i,j]) for i,j in pairs]
 A=np.array(rows,dtype=float)/np.array(scales)[:,None];b=np.array(rhs,dtype=float)/np.array(scales)
 lp=linprog([1]+[0]*15,A_ub=-A,b_ub=-b,A_eq=[tr],b_eq=[0],bounds=[(None,None)]*16,method='highs')
 assert lp.success
 support=[i for i,w in enumerate(lp.ineqlin.marginals) if w < -1e-8]
 M=s.Matrix.hstack(*[s.Matrix(rows[i]) for i in support],s.Matrix(tr))
 solutions=list(s.linsolve((M,s.Matrix([1]+[0]*15))))
 assert len(solutions)==1 and not any(x.free_symbols for x in solutions[0])
 dual=solutions[0];assert all(w>=0 for w in dual[:-1])
 assert M*s.Matrix(dual)==s.Matrix([1]+[0]*15)
 lower=sum(dual[j]*rhs[i] for j,i in enumerate(support));assert lower==s.Rational(3,2)
 terms=[dict(meta[i],weight=str(dual[j])) for j,i in enumerate(support) if dual[j]>0]
 # At t=3/2, every positive-dual inequality is an equality. A zero quadratic
 # form for a PSD matrix places its test vector in the kernel.
 x=s.symbols('x0:15');H=s.eye(6)*s.Rational(3,2)
 for (i,j),z in zip(pairs,x):H[i,j]=H[j,i]=z
 equations=[s.trace(inv*H)]
 for term in terms:
  if term['kind']=='psd':equations.extend((H-term['sign']*B)*s.Matrix(term['v']))
  else:
   c=s.Matrix(term['c']);equations.append((c.T*H*c)[0]-s.Rational(3,2))
 linear=list(s.linsolve(equations,x));assert len(linear)==1
 HH=H.subs(dict(zip(x,linear[0])))
 assert not HH.free_symbols
 assert HH*inv*HH==B
 assert all(HH[:k,:k].det()>0 for k in range(1,7))
 # Find eight forced minimum directions. Only these explicit witnesses are
 # needed for the selected-eight implication; no maximal-set assumption enters.
 vectors=[]
 for bb in product((-1,0,1),repeat=6):
  if not any(bb):continue
  c=inv*s.Matrix(bb)
  if next(t for t in c if t)<0 or (c.T*B*c)[0] or (c.T*HH*c)[0]!=s.Rational(3,2):continue
  assert all(t.q==1 for t in c);vectors.append(tuple(int(t) for t in c))
 columns=[s.Matrix(v) for v in vectors]
 pair=[[int((u.T*B*v)[0]) for v in columns] for u in columns]
 stars=[]
 for ids in combinations(range(len(columns)),3):
  if all(pair[i][j]==0 for i,j in combinations(ids,2)) and s.Matrix.hstack(*(columns[i] for i in ids)).rank()==3:stars.append(set(ids))
 chosen=next(ids for ids in combinations(range(len(vectors)),8) if not any(star.issubset(ids) for star in stars))
 witness=[vectors[i] for i in chosen]
 assert len(set(witness))==8 and all(any(v) for v in witness)
 for ids in combinations(chosen,3):
  if all(pair[i][j]==0 for i,j in combinations(ids,2)):assert s.Matrix.hstack(*(columns[i] for i in ids)).rank()<3
 results.append({'chart':key,'exact_lower_bound':str(lower),'dual_alpha':str(dual[-1]),'dual_terms':terms,
  'kernel_and_trace_linear_solution':[str(t) for t in linear[0]],
  'reconstruction':'unique rational solution of the positive-dual kernel equations and trace equality',
  'normalized_H':[[str(t) for t in rr] for rr in HH.tolist()],
  'found_null_vectors_at_norm_three_halves':len(vectors),'starfree_eight':witness,
  'conclusion':'Every actual lattice realizing this minimum basis is D4 by the independent selected-eight theorem.'})
report={'scope':'Two exact equality-case reductions to already classified D4; not strict convex-relaxation exclusions and not full classification.','cases':results}
(ROOT/'index-one-equality-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('Two exact equality cases reconstructed and supplied with star-free eight witnesses.')
