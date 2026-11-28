"""Exact Rankin-bound saturation exclusion for eight full-set representatives.
Reads only the freshly generated full-cover output. No numerical inputs.
"""
import json,itertools,sympy as s,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
D=json.load(open(ROOT/'canonical-full-cover-output.json'));ch=next(c for c in D['charts'] if c['chart']==[657,0]);B=s.Matrix(ch['B']);V=s.Matrix(ch['candidate_vectors']);hs=s.symbols('h:21');H=s.zeros(6)
for (i,j),h in zip(itertools.combinations_with_replacement(range(6),2),hs):H[i,j]=H[j,i]=h
from math import gcd
from functools import reduce
assert len({tuple(row) for row in V.tolist()})==V.rows
assert all(reduce(gcd,(abs(int(x)) for x in row))==1 and (s.Matrix([row])*B*s.Matrix(row))[0]==0 for row in V.tolist())
records=[]
for size,reps in [(10,[37,38,39,40,48,50]),(11,[12,13])]:
 layer=next(l for l in ch['layers'] if l['extra_count']==size-6)
 for idx in reps:
  X=s.Matrix(layer['equivalence']['representative_sets'][idx]['vectors']);C=X*B*X.T
  for sub in itertools.combinations(range(size),4):
   CC=C.extract(sub,sub);AA=(CC*CC+3*s.eye(4))/4
   if AA*AA==CC*CC and AA.trace()==6 and all(AA[:i,:i].det()>0 for i in range(1,5)):break
  else:raise AssertionError('no quartet')
  Y=X[list(sub),:];eq=list(H*Y.T-s.Rational(2,3)*B*Y.T*CC*AA.inv())+[(X[i,:]*H*X[i,:].T)[0]-1 for i in range(size)]+[s.trace(B.inv()*H)]
  sol=s.linsolve(eq,hs);assert len(sol)==1;ss=next(iter(sol));assert not any(x.free_symbols for x in ss)
  HH=H.subs(dict(zip(hs,ss)));assert HH*B.inv()*HH==s.Rational(4,9)*B
  count=sum((V[i,:]*HH*V[i,:].T)[0]==1 for i in range(V.rows));assert count>size
  records.append({'size':size,'representative':idx,'quartet':list(sub),'forced_metric':[[str(x) for x in row] for row in HH.tolist()],'forced_distinct_minimum_directions':int(count)})
  print(size,idx,'quartet',sub,'forced minimum count',count,flush=True)

(ROOT/'config-657-saturation-output.json').write_text(json.dumps(records,indent=2)+'\n')
