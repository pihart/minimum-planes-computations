#!/usr/bin/env python3
"""Convert every global analytic basis exclusion to the common exact dual schema."""
import sys,json,time
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certificate_core import matrix,zero,positive,nonnegative,psd,lower_certificate
root=Path(sys.argv[1]);out=Path(sys.argv[2]);start=time.perf_counter();read=lambda n:json.loads((root/n).read_text());bases=read('six-basis-output.json')['bases'];bykey={(r['graph_mask'],r['negative_mask']):r for r in bases};records=[]
def factors(A):
 A=A.applyfunc(s.simplify);assert A==A.T and all(z.is_real is True for z in A);pieces=[]
 for k in range(6):
  d=s.simplify(A[k,k]);assert nonnegative(d)
  if d==0:assert all(s.simplify(A[k,j])==0 for j in range(6));continue
  v=A[:,k]/d;pieces.append((d,v));A=(A-d*v*v.T).applyfunc(s.simplify)
 assert A==s.zeros(6)
 return pieces
weighted=read('weighted-basis-output.json')['certificates']
traces=[(r,dict(r['certificate'],d=[1]*6)) for r in bases if r['status']=='excluded_exact_trace_certificate']+[(bykey[tuple(r['chart'])],r) for r in weighted]
for base,r in traces:
 Q=matrix(base['B']);R=matrix(r['R']);scale=r['scale'];assert type(scale) is int and scale>0
 D=s.diag(*r['d']);weight=s.trace(D*D);assert positive(weight)
 P=D*(s.eye(6)+R/scale)*D/(2*weight);N=D*(s.eye(6)-R/scale)*D/(2*weight)
 lower=lower_certificate(Q,s.eye(6),factors(P),factors(N),[-D[i,i]**2/weight for i in range(6)],[],s.Integer(0),False)
 assert positive(lower-s.Rational(3,2));records.append({'chart':[base['graph_mask'],base['negative_mask']],'kind':'weighted_dual','lower':str(lower)})
assert len(records)==116
for r in read('index-one-relaxation-output.json')['certificates']:
 Q=matrix(bykey[tuple(r['chart'])]['B']);gamma=s.sympify(r['alpha']);Z=gamma*Q.inv();plus=[];minus=[];beta=[]
 for term in r['terms']:
  w=s.sympify(term['weight'])
  if term['kind']=='null':v=s.Matrix(term['c']);beta.append((w,v))
  else:
   assert term['kind']=='psd' and term['sign'] in (-1,1);v=s.Matrix(term['v']);(plus if term['sign']==1 else minus).append((w,v))
  Z+=w*v*v.T
 assert all(Z[i,j]==0 for i in range(6) for j in range(6) if i!=j)
 lower=lower_certificate(Q,s.eye(6),plus,minus,[-Z[i,i] for i in range(6)],beta,gamma,False)
 assert positive(lower-s.Rational(3,2));records.append({'chart':r['chart'],'kind':'null_and_psd_dual','lower':str(lower)})
assert len(records)==128
r=read('index-two-residual-output.json');base=bykey[tuple(r['excluded_chart'])];Q=matrix(base['B']);vs=[s.Matrix(v)/2 for v in r['twice_glue_vectors']];weights=[s.sympify(x) for x in r['diagonal_weights']];W=s.diag(*weights)-sum((v*v.T/2 for v in vs),s.zeros(6));c=sum(weights)-s.Rational(len(vs),2);assert c==s.Rational(7,2)
P=(W+W*Q*W/s.sqrt(7))/(2*c);N=(W-W*Q*W/s.sqrt(7))/(2*c)
lower=lower_certificate(Q,s.eye(6),factors(P),factors(N),[-w/c for w in weights],[(1/(2*c),v) for v in vs],s.Integer(0),base['glue'])
assert positive(lower-s.Rational(3,2));records.append({'chart':r['excluded_chart'],'kind':'algebraic_dual','lower':str(lower)})
assert len(records)==129 and len({tuple(r['chart']) for r in records})==129
out.write_text(json.dumps({'status':'all129_global_basis_exclusions_common_dual_passed','records':records,'seconds':time.perf_counter()-start},indent=2)+'\n');print('PASS129 global exclusions',time.perf_counter()-start)
