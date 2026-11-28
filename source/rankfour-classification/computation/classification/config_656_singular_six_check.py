"""Exact rational dual certificates for six singular-support full sets in chart656."""
import json,itertools,sympy as s,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
D=json.load(open(ROOT/'canonical-full-cover-output.json'));ch=next(c for c in D['charts'] if c['chart']==[656,0]);B=s.Matrix(ch['B']);hs=s.symbols('h:21');H=s.zeros(6)
for (i,j),h in zip(itertools.combinations_with_replacement(range(6),2),hs):H[i,j]=H[j,i]=h
def psd(A):
 A=A.applyfunc(s.simplify)
 for k in range(A.rows):
  pivot=s.simplify(A[k,k]);assert s.ask(s.Q.nonnegative(pivot))
  if pivot==0:
   assert all(s.simplify(A[k,j])==0 for j in range(k+1,A.rows));continue
  for i in range(k+1,A.rows):
   for j in range(k+1,A.rows):A[i,j]=s.simplify(A[i,j]-A[i,k]*A[k,j]/pivot)
records=[]
for size,idx in [(10,6),(10,7),(10,56),(10,86),(11,18),(12,15)]:
 X=s.Matrix(next(l for l in ch['layers'] if l['extra_count']==size-6)['equivalence']['representative_sets'][idx]['vectors']);C=X*B*X.T
 for sub in itertools.combinations(range(size),4):
  CC=C.extract(sub,sub)
  if CC*CC==2*s.eye(4):break
 else:raise AssertionError('no quartet')
 Y=X[list(sub),:];ss=next(iter(s.linsolve(list(H*Y.T-B*Y.T*CC/2),hs)));HH=H.subs(dict(zip(hs,ss)));free=HH.free_symbols
 assign={v:(s.Rational(7,8) if any(H[i,i]==v for i in range(6)) else 0) for v in free};HH=HH.subs(assign)
 assert not HH.free_symbols
 assert all(HH[:i,:i].det()>0 for i in range(1,7))
 psd(HH-B/s.sqrt(2));psd(HH+B/s.sqrt(2))
 M=Y.T*Y/4;assert HH*M*HH==B*M*B/2
 norms=[(X[i,:]*HH*X[i,:].T)[0] for i in range(size)];assert all(n<=1 for n in norms) and any(n<1 for n in norms)
 assert M.rank()==4 and all(norms[i]==1 for i in sub)
 assert all(norms[i]==s.Rational(7,8) for i in range(size) if i not in sub)
 records.append({'size':size,'representative':idx,'support':list(sub),'metric':[[str(x) for x in row] for row in HH.tolist()],'norms':[str(x) for x in norms],'covariance_rank':4})
 print('PASS',size,idx,'support',sub,'norms',norms,'M rank',M.rank(),flush=True)

(ROOT/'config-656-singular-six-output.json').write_text(json.dumps(records,indent=2)+'\n')
