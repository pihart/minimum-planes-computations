"""Fresh proposals and exact reference-metric certificates for23 residual cases.
No stored optimizer output or metric witness is read. Exact acceptance only.
"""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction
import json,time
import numpy as np,sympy as s
from scipy.optimize import minimize,linprog
ROOT=Path(__file__).resolve().parent
KEYS=[(656,10,27),(656,10,30),(656,10,48),(656,10,83),(656,11,29),(656,11,34),(656,11,52),(656,11,72),(656,11,74),(656,12,11),(656,12,17),(656,12,19),(656,12,31),(656,12,32),(656,13,2),(657,10,6),(657,10,44),(657,10,49),(657,10,70),(657,11,4),(657,11,6),(657,11,10),(657,11,15)]
RADICAL={(656,10,27),(656,10,30),(656,10,83),(656,11,52)}
source=json.loads((ROOT/'canonical-full-cover-output.json').read_text());lookup={}
for c in source['charts']:
 for layer in c['layers']:
  for k,rep in enumerate(layer.get('equivalence',{}).get('representative_sets',[])):lookup[(c['chart'][0],len(rep['vectors']),k)]=(c['B'],rep['vectors'])
records=[];start=time.monotonic()
for key in KEYS:
 BB,S=lookup[key];B=s.Matrix(BB);inv=B.inv();X=np.array(S);pair=X@np.array(BB)@X.T;n=len(S)
 def objective(w):
  a=np.sqrt(np.maximum(w,0));return -np.abs(np.linalg.eigvalsh(pair*a[:,None]*a[None,:])).sum()
 opt=minimize(objective,np.ones(n)/n,bounds=[(1e-10,1)]*n,constraints={'type':'eq','fun':lambda w:w.sum()-1},method='SLSQP',options={'ftol':1e-13,'maxiter':300})
 E=X.T@np.diag(opt.x)@X;e,U=np.linalg.eigh(E);assert min(e)>0;T=(U*np.sqrt(e))@U.T;Ti=(U/np.sqrt(e))@U.T;d,V=np.linalg.eigh(T@np.array(BB)@T);approx=Ti@(V*np.abs(d))@V.T@Ti/(-opt.fun)
 radical=key in RADICAL;R=s.sqrt(3);rho=4-2*R if radical else s.Rational(1,2);t0=(1+R)/2 if radical else s.sqrt(2)
 assert s.simplify(rho*t0*t0)==1
 def recover(x):
  if not radical:
   z=s.Rational(round(float(x)*8),8);assert abs(float(z)-x)<1e-4;return z
  choices=[]
  for den in[1,2,4,8]:
   for b in range(-24,25):
    a=round(den*x-b*3**.5);err=abs((a+b*3**.5)/den-x)
    if err<1e-5:choices.append((abs(a)+abs(b)+den,err,(a+b*R)/den))
  assert choices;return min(choices,key=lambda z:z[:2])[2]
 H=s.Matrix([[recover((approx[i,j]+approx[j,i])/2)for j in range(6)]for i in range(6)])
 assert all(s.expand(x)==0 for x in H*inv*H-rho*B)
 principal=[s.simplify(H[:i,:i].det())for i in range(1,7)];assert all(x>0 for x in principal)
 vectors=[s.Matrix(v)for v in S];assert all(s.expand((v.T*H*v)[0]-1)==0 for v in vectors)
 cols=[]
 for v in vectors:
  A=H*v*v.T*H-rho*B*v*v.T*B;cols.append(s.Matrix([s.expand(A[i,j])for i in range(6)for j in range(i,6)]))
 M=s.Matrix.hstack(*cols).col_join(s.ones(1,n));target=s.Matrix([0]*21+[1]);eq=np.array(M,dtype=float);rhs=np.array(target,dtype=float).ravel();lp=linprog(np.zeros(n),A_eq=eq,b_eq=rhs,bounds=[(0,None)]*n,method='highs');assert lp.success
 support=[i for i,x in enumerate(lp.x)if x>1e-8];z=s.symbols('z:'+str(len(support)));sol=list(s.linsolve((M[:,support],target),z));assert len(sol)==1;params=set().union(*(x.free_symbols for x in sol[0]));sub={p:s.Rational(str(lp.x[support[z.index(p)]]))for p in params};ws=[s.simplify(x.subs(sub))for x in sol[0]];assert all(x>=0 for x in ws)
 weights=[s.Integer(0)]*n
 for i,w in zip(support,ws):weights[i]=w
 assert all(s.simplify(x)==0 for x in M*s.Matrix(weights)-target)
 support_rank=s.Matrix.hstack(*(v for w,v in zip(weights,vectors)if w>0)).rank();assert support_rank==6
 units=[];extras=[]
 for bb in product((-1,0,1),repeat=6):
  v=inv*s.Matrix(bb)
  if not any(v)or next(x for x in v if x)<0 or(v.T*B*v)[0]:continue
  assert all(x.q==1 for x in v)
  if s.expand((v.T*H*v)[0]-1)==0:
   vv=list(map(int,v));units.append(vv)
   if vv not in S and[-x for x in vv]not in S:extras.append(vv)
 assert extras
 records.append({'chart':key[0],'size':key[1],'representative':key[2],'H_area_one':[[str(s.expand(x))for x in row]for row in H.tolist()],'rho':str(rho),'t0':str(t0),'positive_principal_minors':[str(x)for x in principal],'weights':[str(x)for x in weights],'support_rank':support_rank,'unit_null_directions':units,'additional_minimum_witness':extras[0],'conclusion':'Reference-metric trace equality forces this H at positive eutaxy; extra unit null direction contradicts specified full minimum set.'})
 print(key,'CERTIFIED reference; unit',len(units),'support_rank',support_rank,'elapsed',round(time.monotonic()-start,3),flush=True)
(ROOT/'canonical-residual-reference-output.json').write_text(json.dumps({'scope':'Twenty-three full-set branch exclusions by exact reference metrics and additional simple minimum directions; no cached numeric witness input.','cases':records},indent=2)+'\n')
print('ALL23 reference certificates completed',time.monotonic()-start,flush=True)
