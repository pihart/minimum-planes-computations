#!/usr/bin/env python3
"""One exact reference contract for every large-cover residual.
Consumes source-regenerated output, never trusts stored outcome labels.
The companion replay.py regenerates all inputs in an empty directory.
"""
import itertools,json,time,sys
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certificate_core import matrix,zero,positive,nonnegative,psd,orient,member,lower_certificate
ROOT=Path(sys.argv[1]);OUT=Path(sys.argv[2]);started=time.perf_counter()
def read(n):return json.loads((ROOT/n).read_text())
lookup={}
for c in read('canonical-full-cover-output.json')['charts']:
 for l in c['layers']:
  for i,r in enumerate(l.get('equivalence',{}).get('representative_sets',[])):lookup[(c['chart'][0],len(r['vectors']),i)]=(matrix(c['B']),matrix(r['vectors']),False)
B=s.zeros(6)
for i,j in itertools.combinations(range(6),2):
 if i//3==j//3:B[i,j]=B[j,i]=-1 if i<3 else 1
for l in read('triangle-full-cover-output.json')['layers']:
 for i,r in enumerate(l.get('equivalence',{}).get('representative_sets',[])):lookup[(5905,len(r['twice_vectors']),i)]=(B,matrix(r['twice_vectors'])/2,True)
# Format adapters only: no outcome field is read.
references=[]
def add(key,H,rho,w,source):references.append((tuple(key),matrix(H),s.sympify(rho),[s.sympify(z) for z in w],source))
for r in read('canonical-residual-reference-output.json')['cases']:add((r['chart'],r['size'],r['representative']),r['H_area_one'],r['rho'],r['weights'],'reference')
for r in read('config-full-survivors-output.json'):add((656,10,r['representative']),r['area_one_metric'],r['delta'],r['weights'],'survivor')
for r in read('config-657-saturation-output.json'):
 w=[s.Rational(1,4) if i in r['quartet'] else 0 for i in range(r['size'])];add((657,r['size'],r['representative']),r['forced_metric'],s.Rational(4,9),w,'formerly_saturation')
for r in read('config-656-singular-six-output.json'):
 w=[s.Rational(1,4) if i in r['support'] else 0 for i in range(r['size'])];add((656,r['size'],r['representative']),r['metric'],s.Rational(1,2),w,'singular')
for r in read('triangle-residual-reference-output.json')['records']:add((5905,r['size'],r['rep']),r['H'],r['delta'],r['reference_weights'],'triangle')
assert len(references)==61 and len({r[0] for r in references})==61
# Additional small-chart equality cases use exactly the same acceptance path.
small=next(c for c in read('canonical-small-charts-output.json')['charts'] if c['chart']==[691,0])
Q691=matrix(next(c['B'] for c in read('six-basis-output.json')['bases'] if [c['graph_mask'],c['negative_mask']]==[691,0]))
sat691=read('config-691-output.json')
for i,r in enumerate(sat691['records']):
 ids=small['fixed']+r['quad'];X=matrix([small['vectors'][j] for j in ids]);key=(691,10,i);lookup[key]=(Q691,X,False)
 w=[s.Rational(1,4) if j in r['saturating_quartet'] else 0 for j in ids]
 add(key,sat691['forced_H'],s.Rational(4,9),w,'small_formerly_saturation')
sets659=read('chart659-pairing-audit-output.json')['candidate_sets']
Q659=matrix(next(c['B'] for c in read('six-basis-output.json')['bases'] if [c['graph_mask'],c['negative_mask']]==[659,0]))
for r in read('chart659-reference-metric-output.json')['cases']:
 if r['representative'] not in (2,5):continue
 key=(659,10,r['representative']);lookup[key]=(Q659,matrix(sets659[r['representative']]),False)
 add(key,r['H_area_one'],s.Rational(1,2),r['weights'],'small_reference')
assert len(references)==75


# The rational gap cases are converted to the same factored lower-certificate schema.
gap_records=[]
for r in read('full-cover-two-sided-output.json')['cases']:
    if r['status']!='exact_excluded':continue
    key=(r['chart'],r['size'],r['representative']);Q,X,triangle=lookup[key]
    den=r['upper_denominator'];assert type(den) is int and den>0
    U=matrix(r['upper_matrix_numerator'])/den;psd(U-Q,True);psd(U+Q,True)
    u=max((X[i,:]*U*X[i,:].T)[0] for i in range(X.rows))
    alpha=[s.Integer(0)]*X.rows;plus=[];minus=[];beta=[];gamma=s.Integer(0);Z=s.zeros(6)
    for eq in r['lower_certificate']['equalities']:
        a=s.sympify(eq['weight'])
        if eq['kind']=='trace':gamma+=a;Z+=a*Q.inv()
        else:
            assert eq['kind']=='equal';i=eq['index'];alpha[i]+=a;Z+=a*X[i,:].T*X[i,:]
    for term in r['lower_certificate']['terms']:
        w=s.sympify(term['weight']);v=s.Matrix([s.sympify(x) for x in term['v']]);Z+=w*v*v.T
        if term['kind']=='null':beta.append((w,v))
        else:
            assert term['kind']=='psd' and term['sign'] in (-1,1)
            (plus if term['sign']==1 else minus).append((w,v))
    assert all(Z[i,j]==0 for i in range(6) for j in range(6) if i!=j)
    for j in range(6):
        i=next(i for i in range(X.rows) if list(X[i,:])==[int(k==j) for k in range(6)])
        alpha[i]-=Z[j,j]
    lower=lower_certificate(Q,X,plus,minus,alpha,beta,gamma,triangle)
    assert positive(lower-u)
    gap_records.append({'key':key,'outcome':'strict_gap','lower':str(lower),'upper':str(u)})
assert len(gap_records)==408
nullcache={};records=[]
for key,H,rho,w,source in references:
 Q,X,triangle=lookup[key];n=X.rows;assert X.cols==6 and X.rank()==6 and len(w)==n
 assert positive(rho) and all(nonnegative(z) for z in w) and s.simplify(sum(w)-1)==0
 psd(H,True);E=X.T*s.diag(*w)*X
 norms=[s.simplify((X[i,:]*H*X[i,:].T)[0]) for i in range(n)]
 assert all(nonnegative(1-z) for z in norms) and all(z==1 for z,a in zip(norms,w) if a!=0)
 compatible=zero(H*Q.inv()*H-rho*Q)
 if not compatible:
  psd(H-s.sqrt(rho)*Q);psd(H+s.sqrt(rho)*Q)
 U=H/s.sqrt(rho);u=1/s.sqrt(rho);J=Q.inv()*U
 plus=[(a,(s.eye(6)+J)*X[i,:].T/2) for i,a in enumerate(w) if a!=0]
 minus=[(a,(s.eye(6)-J)*X[i,:].T/2) for i,a in enumerate(w) if a!=0]
 lower=lower_certificate(Q,X,plus,minus,[-a for a in w],[],s.Integer(0),triangle)
 assert s.simplify(lower-u)==0
 rec={'key':key,'source':source,'covariance_rank':E.rank(),'lower':str(lower),'upper':str(u)}
 if any(positive(1-z) for z in norms):rec['outcome']='strict_selected_norm'
 else:
  assert all(z==1 for z in norms) and compatible and positive(rho-s.Rational(1,4))
  if key[0] not in nullcache:
   inv=Q.inv();vs=[]
   for b in itertools.product((-1,0,1),repeat=6):
    if not any(b):continue
    v=inv*s.Matrix(b)
    if orient(v)!=tuple(v) or not member(v,triangle) or (v.T*Q*v)[0]!=0:continue
    vs.append(v)
   nullcache[key[0]]=vs
  selected={orient(X[i,:]) for i in range(n)};extra=None;units=[]
  for v in nullcache[key[0]]:
   z=s.simplify((v.T*H*v)[0])
   if nonnegative(1-z):
    if positive(1-z) or orient(v) not in selected:extra=(v,z);break
    units.append(orient(v))
   else:assert positive(z-1), 'Unresolved algebraic norm sign'
  if extra:
   rec.update(outcome='omitted_or_shorter_null',witness=[str(z) for z in extra[0]],norm=str(extra[1]))
  else:
   assert set(units)==selected
   # Work directly at fixed-volume H: scaling H by sqrt(rho) does not change tangent rank.
   pairs=list(itertools.combinations_with_replacement(range(6),2));hs=s.symbols('h:21');D=s.zeros(6)
   for (i,j),z in zip(pairs,hs):D[i,j]=D[j,i]=z
   tangent=s.linear_eq_to_matrix(list(D*Q.inv()*H+H*Q.inv()*D),hs)[0];basis=tangent.nullspace();assert len(basis)==9
   cov=s.zeros(n,len(basis))
   for j,b in enumerate(basis):
    A=D.subs(dict(zip(hs,b)))
    for i in range(n):cov[i,j]=s.simplify((X[i,:]*A*X[i,:].T)[0])
   rank=cov.rank();rec['tangent_derivative_rank']=rank
   if rank<9:rec['outcome']='not_perfect'
   else:
    # Strict positive balance is infeasible iff some coordinate is zero in every
    # nonnegative normalized solution. For the one obstruction in this cover,
    # a nonnegative vector in the rowspace witnesses this directly.
    M=cov.T; obstruction=None
    for size in range(1,min(n,4)+1):
     for support in itertools.combinations(range(n),size):
      row=s.Matrix([[int(i in support) for i in range(n)]])
      if M.col_join(row).rank()==M.rank():obstruction=list(support);break
     if obstruction:break
    if obstruction:rec.update(outcome='no_positive_balance',zero_sum_indices=obstruction)
    else:
     # Positive reference weights certify balance, but only here if all positive.
     assert all(positive(z) for z in w);assert zero(M*s.Matrix(w));rec['outcome']='passes_local_criterion'
 records.append(rec);print(key,rec['outcome'],flush=True)
from collections import Counter
counts=dict(Counter(r['outcome'] for r in records));assert counts=={'omitted_or_shorter_null':64,'not_perfect':3,'passes_local_criterion':1,'strict_selected_norm':6,'no_positive_balance':1},counts
assert len({tuple(r['key']) for r in gap_records+records if r['key'][0] in (656,657,5905)})==469
OUT.write_text(json.dumps({'status':'uniform_exact_certificates_passed','large_cover_total':469,'rational_gap_count':408,'reference_counts_including_14_small_representatives':counts,'gap_records':gap_records,'records':records,'seconds':time.perf_counter()-started},indent=2)+'\n')
print(counts,time.perf_counter()-started)
