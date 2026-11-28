#!/usr/bin/env python3
"""The22small-chart strict gaps use the same exact factorized dual schema."""
import sys,json,time
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certificate_core import matrix,zero,positive,psd,lower_certificate
root=Path(sys.argv[1]);out=Path(sys.argv[2]);start=time.perf_counter();read=lambda n:json.loads((root/n).read_text());bases=read('six-basis-output.json')['bases'];records=[]
sets659=read('chart659-pairing-audit-output.json')['candidate_sets'];cover662=next(c for c in read('canonical-pair-exchange-output.json')['charts'] if c['chart']==[662,0])
inputs=[]
for r in read('chart659-two-sided-v4-output.json')['cases']:
 a=r['lower_certificate']['alpha'];eq=[{'kind':'trace','weight':a[0]}]+[{'kind':'equal','index':i+6,'weight':v} for i,v in enumerate(a[1:])]
 inputs.append((659,r['representative'],matrix(sets659[r['representative']]),matrix(r['upper_matrix']),eq,r['lower_certificate']['terms']))
for r in read('config-662-two-sided-output.json')['cases']:
 ids=cover662['fixed']+cover662['selected_ten_refinement']['kept'][r['representative']];X=matrix([cover662['vectors'][i] for i in ids]);den=r['upper_denominator'];assert type(den) is int and den>0
 inputs.append((662,r['representative'],X,matrix(r['upper_matrix_numerator'])/den,r['lower_certificate']['equalities'],r['lower_certificate']['terms']))
assert len(inputs)==22
for chart,rep,X,U,eq,terms in inputs:
 Q=matrix(next(b['B'] for b in bases if [b['graph_mask'],b['negative_mask']]==[chart,0]));assert X.shape==(10,6) and X.rank()==6
 psd(U-Q,True);psd(U+Q,True);upper=max((X[i,:]*U*X[i,:].T)[0] for i in range(10));alpha=[s.Integer(0)]*10;gamma=s.Integer(0);Z=s.zeros(6);plus=[];minus=[];beta=[]
 for r in eq:
  w=s.sympify(r['weight'])
  if r['kind']=='trace':gamma+=w;Z+=w*Q.inv()
  else:assert r['kind']=='equal';i=r['index'];alpha[i]+=w;Z+=w*X[i,:].T*X[i,:]
 for r in terms:
  w=s.sympify(r['weight']);v=s.Matrix([s.sympify(x) for x in r['v']]);Z+=w*v*v.T
  if r['kind']=='null':beta.append((w,v))
  else:assert r['kind']=='psd' and r['sign'] in (-1,1);(plus if r['sign']==1 else minus).append((w,v))
 assert all(Z[i,j]==0 for i in range(6) for j in range(6) if i!=j)
 for j in range(6):
  i=next(i for i in range(10) if list(X[i,:])==[int(k==j) for k in range(6)]);alpha[i]-=Z[j,j]
 lower=lower_certificate(Q,X,plus,minus,alpha,beta,gamma,False);assert positive(lower-upper)
 records.append({'chart':chart,'representative':rep,'lower':str(lower),'upper':str(upper)})
out.write_text(json.dumps({'status':'all22_small_gap_representatives_passed','records':records,'seconds':time.perf_counter()-start},indent=2)+'\n');print('PASS22small gaps',time.perf_counter()-start)
