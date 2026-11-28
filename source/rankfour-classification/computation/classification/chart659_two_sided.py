"""Exact two-sided trace certificates for selected chart659 full ten-sets.
Numerical routines propose witnesses only; all accepted inequalities are rational.
"""
from pathlib import Path
from itertools import product,combinations
from functools import reduce
from math import gcd
import json,time
import numpy as np,sympy as s
from scipy.optimize import minimize,linprog
ROOT=Path(__file__).resolve().parent
B0=next(e['B']for e in json.loads((ROOT/'six-basis-output.json').read_text())['bases']if[e['graph_mask'],e['negative_mask']]==[659,0]);B=s.Matrix(B0);Bn=np.array(B0);inv=B.inv();c=next(e for e in json.loads((ROOT/'canonical-pair-exchange-output.json').read_text())['charts']if e['chart']==[659,0]);sets=[[c['vectors'][i]for i in c['fixed']+q]for q in c['selected_ten_refinement']['kept']]
assert all(x.q==1 for x in inv)
assert all(S[:6]==s.eye(6).tolist() for S in sets)
pairs=list(combinations(range(6),2))
def row(v):return [sum(x*x for x in v)]+[2*v[i]*v[j]for i,j in pairs]
def H(x):
 M=np.eye(6)*x[0]
 for z,(i,j)in zip(x[1:],pairs):M[i,j]=M[j,i]=z
 return M
results=[];start=time.monotonic()
for key in [0,3,7,8,28,32,35,36,37,40]:
 S=sets[key];X=np.array(S);pair=X@Bn@X.T
 def objective(w):
  z=np.sqrt(np.maximum(w,0));return -np.abs(np.linalg.eigvalsh(pair*z[:,None]*z[None,:])).sum()
 opt=minimize(objective,np.ones(10)/10,bounds=[(1e-9,1)]*10,constraints={'type':'eq','fun':lambda w:w.sum()-1},method='SLSQP',options={'ftol':1e-11,'maxiter':150})
 E=X.T@np.diag(opt.x)@X;d,U=np.linalg.eigh(E);assert min(d)>0
 T=(U*np.sqrt(d))@U.T;Ti=(U/np.sqrt(d))@U.T;l,V=np.linalg.eigh(T@Bn@T);C=Ti@(V*np.abs(l))@V.T@Ti
 Q=s.Matrix([[s.Rational(round(float(x)*10**6),10**6)for x in rr]for rr in C]);Q=(Q+Q.T)/2+s.eye(6)/1000
 minors={sign:[s.factor((Q-sign*B)[:i,:i].det())for i in range(1,7)]for sign in[-1,1]};assert all(x>0 for m in minors.values()for x in m)
 norms=[(s.Matrix(v).T*Q*s.Matrix(v))[0]for v in S];upper=max(norms)
 rows=[];rhs=[];meta=[];seen=set()
 for bb in product((-1,0,1),repeat=6):
  v=inv*s.Matrix(bb)
  if not any(v)or next(x for x in v if x)<0 or(v.T*B*v)[0]:continue
  assert all(x.q==1 for x in v);v=list(map(int,v));a=row(v);a[0]-=1
  if any(a):rows.append(a);rhs.append(0);meta.append({'kind':'null','v':v})
 def addcut(v,sign):
  v=tuple(map(int,v));g=abs(reduce(gcd,v));assert g;v=tuple(x//g for x in v)
  if next(x for x in v if x)<0:v=tuple(-x for x in v)
  if(v,sign)in seen:return
  seen.add((v,sign));rows.append(row(v));rhs.append(int(sign*(s.Matrix(v).T*B*s.Matrix(v))[0]));meta.append({'kind':'psd','v':v,'sign':sign})
 for v in product((-1,0,1),repeat=6):
  if any(v)and next(x for x in v if x)>0:
   for sign in[-1,1]:addcut(v,sign)
 eq=[[int(s.trace(inv))]+[int(2*inv[i,j])for i,j in pairs]]
 for v in S[6:]:a=row(v);a[0]-=1;eq.append(a)
 certificate=None
 for iteration in range(40):
  scales=np.maximum(1,np.maximum(np.max(np.abs(rows),axis=1),np.abs(rhs)));lp=linprog([1]+[0]*15,A_ub=-np.array(rows,dtype=float)/scales[:,None],b_ub=-np.array(rhs,dtype=float)/scales,A_eq=eq,b_eq=[0]*5,bounds=[(None,None)]*16,method='highs');assert lp.success
  if lp.fun>float(upper)+1e-7:
   supp=[i for i,w in enumerate(lp.ineqlin.marginals)if w< -1e-8];M=s.Matrix.hstack(*[s.Matrix(rows[i])for i in supp],*[s.Matrix(a)for a in eq]);sol=list(s.linsolve((M,s.Matrix([1]+[0]*15))));assert len(sol)==1;dual=sol[0];assert not any(x.free_symbols for x in dual)and all(x>=0 for x in dual[:len(supp)])
   lower=sum(dual[j]*rhs[i]for j,i in enumerate(supp));assert lower>upper
   certificate={'lower':str(lower),'alpha':[str(x)for x in dual[len(supp):]],'terms':[dict(meta[i],weight=str(dual[j]))for j,i in enumerate(supp)if dual[j]],'iteration':iteration};break
  for sign in[-1,1]:
   d,U=np.linalg.eigh(H(lp.x)-sign*Bn)
   for j,x in enumerate(d):
    if x< -1e-7:addcut(np.rint(U[:,j]*100000).astype(int),sign)
 assert certificate is not None
 # Reconstruct the exact matrix coefficient identity independently of LP rows.
 alpha=list(map(s.Rational,certificate['alpha']));Z=alpha[0]*inv;offset=sum(alpha[1:]);lower=0
 for a,v in zip(alpha[1:],S[6:]):v=s.Matrix(v);Z+=a*v*v.T
 for term in certificate['terms']:
  w=s.Rational(term['weight']);v=s.Matrix(term['v']);assert w>=0;Z+=w*v*v.T
  if term['kind']=='null':assert(v.T*B*v)[0]==0;offset+=w
  else:assert term['sign']in[-1,1];lower+=w*term['sign']*(v.T*B*v)[0]
 assert all(Z[i,j]==0 for i in range(6)for j in range(6)if i!=j)and s.trace(Z)-offset==1
 assert lower==s.Rational(certificate['lower'])and lower>upper
 results.append({'representative':key,'upper_matrix':[[str(x)for x in rr]for rr in Q.tolist()],'upper_bound':str(upper),'upper_selected_norms':[str(x)for x in norms],'upper_PSD_principal_minors':{str(sign):[str(x)for x in m]for sign,m in minors.items()},'lower_certificate':certificate,'conclusion':'Positive eutaxy gives t<=upper; actual minimum inequalities give t>=lower>upper.'})
 print(key,'EXACT upper',float(upper),'lower',float(lower),'rounds',iteration+1,'terms',len(certificate['terms']),'elapsed',time.monotonic()-start,flush=True)
(ROOT/'chart659-two-sided-v4-output.json').write_text(json.dumps({'scope':'Exact two-sided local-extremality obstruction; upper bound uses positive eutaxy on specified full-ten set, lower bound uses necessary minimum inequalities.','cases':results},indent=2)+'\n')
