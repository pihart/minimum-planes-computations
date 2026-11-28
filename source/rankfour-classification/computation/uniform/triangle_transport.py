#!/usr/bin/env python3
"""Checked glue-preserving transport of every uniform triangle record to a metric reference key."""
from pathlib import Path
from itertools import permutations,product,combinations
import json,gzip,time
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parent;start=time.perf_counter()
a=json.load(gzip.open(ROOT/'run24/chart-5905-256.json.gz','rt'));b=json.loads((ROOT/'source/triangle-full-cover-output.json').read_text());B=a['B'];C=[[0]*6 for _ in range(6)]
for i,j in combinations(range(6),2):
 if i//3==j//3:C[i][j]=C[j][i]=-1 if i<3 else 1
vs=b['twice_coordinates'];look={tuple(v):i for i,v in enumerate(vs)}
def orient(v):
 v=tuple(v);return v if next(x for x in v if x)>0 else tuple(-x for x in v)
def mm(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def tr(A):return list(map(list,zip(*A)))
def det(A):
 A=[row[:] for row in A];old=1;sign=1
 for i in range(len(A)-1):
  if not A[i][i]:
   j=next((j for j in range(i+1,len(A)) if A[j][i]),None)
   if j is None:return 0
   A[i],A[j]=A[j],A[i];sign=-sign
  p=A[i][i]
  for j in range(i+1,len(A)):
   for k in range(i+1,len(A)):
    x=A[j][k]*p-A[j][i]*A[i][k];assert x%old==0;A[j][k]=x//old
   A[j][i]=0
  old=p
 return sign*A[-1][-1]
normal=None
for p in permutations(range(6)):
 if any(bool(B[p[i]][p[j]])!=bool(C[i][j]) for i,j in combinations(range(6),2)):continue
 for signs in product((-1,1),repeat=6):
  for flip in (-1,1):
   if all(signs[i]*signs[j]*B[p[i]][p[j]]==flip*C[i][j] for i,j in combinations(range(6),2)):
    normal=(p,signs,flip);break
  if normal:break
 if normal:break
assert normal;p,signs,flip=normal
U=[[int(r==p[j])*signs[j] for j in range(6)] for r in range(6)]
assert abs(det(U))==1 and mm(tr(U),mm(B,U))==[[flip*x for x in row] for row in C]
assert all(sum(row)%2==1 for row in U) # actual half-glue is preserved
mapping={i:look.get(orient([signs[j]*v[p[j]] for j in range(6)])) for i,v in enumerate(a['twice_vectors'])}
actions=set()
for rows,cols,sgn,swap in product(permutations(range(3)),permutations(range(3)),(-1,1),(False,True)):
 S=[[0]*6 for _ in range(6)]
 for i in range(3):S[(3 if swap else 0)+rows[i]][i]=1;S[(0 if swap else 3)+cols[i]][3+i]=sgn
 assert abs(det(S))==1 and all(sum(row)%2 for row in S)
 assert mm(tr(S),mm(C,S))==[[(-1 if swap else 1)*x for x in row] for row in C]
 action=tuple(look[orient([sum(row[k]*v[k] for k in range(6)) for row in S])] for v in vs);actions.add(action)
assert len(actions)==144
fixed=tuple(b['fixed']);report=[];allcount=0;witnesses=0
for l in a['layers']:
 size=l['extra_count']+6;old=next(x for x in b['layers'] if x['full_set_size']==size)
 if not l['sets']:assert old['retained_full_sets']==0;continue
 eq=old['equivalence'];reps=eq['fixed_orbit_representatives'];owners={}
 for i,q in enumerate(reps):
  for act in actions:
   new=tuple(sorted(act[j] for j in fixed+tuple(q)));assert set(fixed)<=set(new)
   new=tuple(j for j in new if j not in fixed)
   assert new not in owners or owners[new]==i;owners[new]=i
 assert len(owners)==old['retained_full_sets']
 parent=list(range(len(reps)))
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 for w in eq['union_witnesses']:
  V=w['twice_normalized_basis'];I=w['four_times_inverse'];assert abs(det(V))==64
  assert mm(tr(V),mm(C,V))==[[4*x for x in row] for row in C]
  glue=[sum(row)%4 for row in V];assert glue in [[0]*6,[2]*6]
  assert mm(I,V)==[[8*int(i==j) for j in range(6)] for i in range(6)]
  src=fixed+tuple(reps[w['from_fixed_orbit']]);transformed=[]
  for j in src:
   numerator=[sum(row[k]*vs[j][k] for k in range(6)) for row in I];assert all(x%4==0 for x in numerator)
   transformed.append(look[orient([x//4 for x in numerator])])
  target=tuple(sorted(set(transformed)-set(fixed)));assert target==tuple(w['target_extra_indices']) and owners[target]==w['to_fixed_orbit']
  parent[find(w['to_fixed_orbit'])]=find(w['from_fixed_orbit']);witnesses+=1
 groups=eq['groups'];assert len(set(find(g[0]) for g in groups))==len(groups)
 assigned={}
 for ri,g in enumerate(groups):
  assert all(find(j)==find(g[0]) for j in g)
  assert eq['representative_sets'][ri]['extra_indices']==reps[g[0]]
  for j in g:assert j not in assigned;assigned[j]=ri
 assert set(assigned)==set(range(len(reps)))
 mapped=[];hit=set()
 for q in l['sets']:
  indices=[mapping[i] for i in a['fixed']+q];assert None not in indices and len(set(indices))==size
  extra=tuple(sorted(set(indices)-set(fixed)));assert len(extra)==size-6
  oi=owners[extra];ri=assigned[oi];hit.add(extra);mapped.append(ri)
 assert hit==set(owners)
 allcount+=len(mapped);report.append({'size':size,'fullsets':len(mapped),'fixed_orbits':len(reps),'metric_references':len(groups),'metric_representative_for_each_uniform_set':mapped})
result={'status':'complete','normalizing_integral_U':U,'normalization_flip':flip,'coordinate_lattice':'Z^6 + Z*(1,1,1,1,1,1)/2','raw_sets_mapped':allcount,'checked_basis_union_witnesses':witnesses,'layers':report,'seconds':time.perf_counter()-start}
(ROOT/'triangle-transport-results.json').write_text(json.dumps(result,indent=2)+'\n');print('complete triangle',allcount,'seconds',result['seconds'])
