#!/usr/bin/env python3
"""Check both global D4-forcing charts by the same lower dual and slack kernels."""
import sys,json,itertools,time
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certificate_core import matrix,zero,positive,nonnegative,psd,orient,member,lower_certificate
root=Path(sys.argv[1]);out=Path(sys.argv[2]);start=time.perf_counter();read=lambda n:json.loads((root/n).read_text());bases=read('six-basis-output.json')['bases'];results=[]
for rec in read('index-one-equality-output.json')['cases']:
 key=rec['chart'];Q=matrix(next(r['B'] for r in bases if [r['graph_mask'],r['negative_mask']]==key));X=s.eye(6);gamma=s.sympify(rec['dual_alpha']);Z=gamma*Q.inv();plus=[];minus=[];beta=[]
 for term in rec['dual_terms']:
  w=s.sympify(term['weight']);assert positive(w)
  if term['kind']=='null':v=s.Matrix(term['c']);beta.append((w,v))
  else:
   assert term['kind']=='psd' and term['sign'] in (-1,1);v=s.Matrix(term['v']);(plus if term['sign']==1 else minus).append((w,v))
  Z+=w*v*v.T
 assert all(Z[i,j]==0 for i in range(6) for j in range(6) if i!=j)
 lower=lower_certificate(Q,X,plus,minus,[-Z[i,i] for i in range(6)],beta,gamma,False);assert lower==s.Rational(3,2)
 pairs=list(itertools.combinations(range(6),2));h=s.symbols('h:15');H=s.eye(6)*lower
 for (i,j),a in zip(pairs,h):H[i,j]=H[j,i]=a
 eq=[s.trace(Q.inv()*H)]
 for terms,sign in [(plus,1),(minus,-1)]:
  for w,v in terms:eq.extend((H-sign*Q)*v)
 for w,v in beta:eq.append((v.T*H*v)[0]-lower)
 A,b=s.linear_eq_to_matrix(eq,h);assert A.rank()==15
 sol=s.linsolve((A,b),h);assert len(sol)==1;values=next(iter(sol));assert not any(a.free_symbols for a in values)
 U=H.subs(dict(zip(h,values)));psd(U,True);assert zero(U*Q.inv()*U-Q)
 Y=matrix(rec['starfree_eight']);assert Y.shape==(8,6) and len({orient(Y[i,:]) for i in range(8)})==8
 for i in range(8):
  v=Y[i,:].T;assert member(v,False) and (v.T*Q*v)[0]==0 and (v.T*U*v)[0]==lower
 for ids in itertools.combinations(range(8),3):
  V=Y[list(ids),:]
  if V*Q*V.T==s.zeros(3):assert V.rank()<3
 results.append({'chart':key,'lower_bound':str(lower),'kernel_system_rank':A.rank(),'starfree_eight_verified':True})
out.write_text(json.dumps({'status':'common_dual_global_equality_passed','records':results,'seconds':time.perf_counter()-start},indent=2)+'\n')
print(results)
