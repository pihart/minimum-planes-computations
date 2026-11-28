"""Exact chart691 exclusion; input consists solely of newly generated census data.
Usage: python config_691_check.py
Requires SymPy. No saved metric, root, or certificate is used as input.
"""
import itertools,json,sys
from pathlib import Path
import sympy as s
root=Path(__file__).resolve().parent
charts=json.loads((root/'canonical-small-charts-output.json').read_text())['charts']
c=next(c for c in charts if c['chart']==[691,0])
bases=json.loads((root/'six-basis-output.json').read_text())['bases']
b=next(b for b in bases if b['graph_mask']==691 and b['negative_mask']==0)
B=s.Matrix(b['B']);V=s.Matrix(c['vectors']);fixed=c['fixed'];quads=c['all_basis_test']['kept_extra_quadruples']
assert len(quads)==12 and B.det()==-1
pairs=list(itertools.combinations_with_replacement(range(6),2));hs=s.symbols('h:21');H=s.zeros(6)
for (i,j),h in zip(pairs,hs):H[i,j]=H[j,i]=h
records=[];common=None
for q in quads:
 ids=fixed+q;X=V[ids,:];C=X*B*X.T
 witness=None
 for sub in itertools.combinations(range(10),4):
  C4=C.extract(sub,sub);A=(C4*C4+3*s.eye(4))/4
  if A*A==C4*C4 and A.trace()==6 and all(A[:i,:i].det()>0 for i in range(1,5)):
   witness=(sub,C4,A);break
 assert witness is not None
 sub,C4,A=witness;Y=X[list(sub),:];sign=C4*A.inv()
 assert sign==sign.T and sign*sign==s.eye(4)
 eq=list(H*Y.T-s.Rational(2,3)*B*Y.T*sign)
 eq += [(X[i,:]*H*X[i,:].T)[0]-1 for i in range(10)]
 eq += [s.trace(B.inv()*H)]
 sol=s.linsolve(eq,hs);assert len(sol)==1
 hsol=next(iter(sol));assert not any(x.free_symbols for x in hsol)
 HH=H.subs(dict(zip(hs,hsol)))
 assert all(HH[:i,:i].det()>0 for i in range(1,7))
 assert HH*B.inv()*HH==s.Rational(4,9)*B
 if common is None:common=HH
 assert HH==common
 extra=[i for i in range(V.rows) if i not in ids and (V[i,:]*HH*V[i,:].T)[0]==1]
 assert extra
 records.append({'quad':q,'saturating_quartet':[ids[i] for i in sub],'forced_additional_minima_indices':extra})
result={'status':'all 12 excluded as full minimum sets, conditional on global h2 <= 3/2','count':len(records),'forced_H':[[str(x) for x in row] for row in common.tolist()],'records':records}
(root/'config-691-output.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
