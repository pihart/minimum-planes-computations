"""Three exact weighted-eutaxy reference metrics; explicit rational proof witnesses."""
from pathlib import Path
from itertools import product
import json,sympy as s
p=Path(__file__).resolve().parent
D=json.load(open(Path(__file__).resolve().parent/'chart659-pairing-audit-output.json'));B=s.Matrix(next(e['B'] for e in json.loads((p/'six-basis-output.json').read_text())['bases']if[e['graph_mask'],e['negative_mask']]==[659,0]));inv=B.inv()
H1=s.Matrix([[4,-1,1,1,1,0],[-1,4,2,-1,1,2],[1,2,4,-1,1,2],[1,-1,-1,4,-2,-2],[1,1,1,-2,4,2],[0,2,2,-2,2,4]])/4
H2=s.Matrix([[8,-2,2,3,3,0],[-2,8,4,-4,2,4],[2,4,8,-2,4,4],[3,-4,-2,8,-3,-2],[3,2,4,-3,8,2],[0,4,4,-2,2,8]])/8
W1=[s.Rational(z,12)for z in[2,2,2,1,1,0,1,1,0,2]];W2=[s.Rational(z,24)for z in[4,3,3,2,2,2,2,0,2,4]]
records=[]
for k,H,w in [(2,H1,W1),(5,H1,W1),(35,H2,W2)]:
 S=[s.Matrix(v)for v in D['candidate_sets'][k]]
 assert H*inv*H==B/2 and all(H[:i,:i].det()>0 for i in range(1,7))
 assert all((v.T*H*v)[0]==1 for v in S)
 E=sum((a*v*v.T for a,v in zip(w,S)),s.zeros(6));assert sum(w)==1 and all(a>=0 for a in w)
 assert H*E*H==B*E*B/2
 assert all(E[:i,:i].det()>0 for i in range(1,7))
 unit=[];short=[]
 for bb in product((-1,0,1),repeat=6):
  v=inv*s.Matrix(bb)
  if not any(v)or next(x for x in v if x)<0 or(v.T*B*v)[0]:continue
  n=(v.T*H*v)[0]
  if n==1:unit.append(list(map(int,v)))
  elif n<1:short.append({'v':list(map(int,v)),'norm':str(n)})
 assert len(unit)>10 or short
 records.append({'representative':k,'H_area_one':[[str(z)for z in row]for row in H.tolist()],'weights':[str(z)for z in w],'positive_eutaxy_covariance':False,'nonnegative_weight_covariance_positive_definite':True,'unit_null_directions':unit,'shorter_null_directions':short,'conclusion':'At any positive-eutaxy realization, normalized H must equal sqrt2 times displayed H; additional/shorter directions contradict prescribed full-ten minimum set.'})
 print(k,'unitdirections',len(unit),'shorter',short,flush=True)
(Path(__file__).resolve().parent/'chart659-reference-metric-output.json').write_text(json.dumps({'scope':'Exact reference-metric obstruction for three integral pairing types; uses proved full-ten coverage and weighted trace equality uniqueness.','cases':records},indent=2)+'\n')
