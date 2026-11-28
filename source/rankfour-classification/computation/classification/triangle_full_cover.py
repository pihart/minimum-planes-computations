"""Bounded exact necessary full-set cover in the triangle root-only chart.
Fresh root candidates; no lexicographic/maximal-index-one cuts. Standard library.
"""
from pathlib import Path
from itertools import combinations,product,permutations
from collections import Counter,defaultdict
import json,time,hashlib
ROOT=Path(__file__).resolve().parent
start=time.monotonic()
ns={'__file__':str(ROOT/'canonical_basis_check.py')}
code=(ROOT/'canonical_basis_check.py').read_text();exec(code[:code.index('reports=[]')],ns)
canon=ns['canon'];allowed1=set(ns['remaining'])-{(759,0),(5919,256)}
assert len(allowed1)==24
B=[[0]*6 for _ in range(6)]
for i,j in combinations(range(6),2):
 if i//3==j//3:B[i][j]=B[j][i]=-1 if i<3 else 1
assert canon(B)==(5905,256)
def orient(v):return tuple(v) if next(x for x in v if x)>0 else tuple(-x for x in v)
vs=[tuple(2*int(i==j)for i in range(6))for j in range(6)]
for i,j,sign in product(range(3),range(3),(-1,1)):
 vs.append(orient([1-2*int(k==i) if k<3 else sign*(1-2*int(k==3+j)) for k in range(6)]))
assert len(set(vs))==len(vs)==24
fixed=tuple(range(6));extras=tuple(range(6,24))
pair=[]
for u in vs:
 row=[]
 for v in vs:
  value=sum(u[i]*B[i][j]*v[j] for i in range(6)for j in range(6));assert value%4==0;row.append(value//4)
 pair.append(row)
assert all(pair[i][i]==0 for i in range(24))
def determinant(A):
 if not A:return 1
 A=[list(row)for row in A];prev=1;sign=1
 for k in range(len(A)-1):
  if not A[k][k]:
   p=next((i for i in range(k+1,len(A))if A[i][k]),None)
   if p is None:return 0
   A[k],A[p]=A[p],A[k];sign=-sign
  pivot=A[k][k]
  for i in range(k+1,len(A)):
   for j in range(k+1,len(A)):
    value=A[i][j]*pivot-A[i][k]*A[k][j];assert value%prev==0;A[i][j]=value//prev
   A[i][k]=0
  prev=pivot
 return sign*A[-1][-1]
def rank3(ids):
 u,v,w=[vs[i]for i in ids]
 r,s=next((r,s)for r,s in combinations(range(6),2)if u[r]*v[s]!=u[s]*v[r])
 return any(determinant([[z[r],z[s],z[k]]for z in (u,v,w)]) for k in range(6))
stars={ids for ids in combinations(range(24),3)if all(pair[i][j]==0 for i,j in combinations(ids,2)) and rank3(ids)}
basis_cache={};reasons=Counter()
def basis_ok(ids):
 ids=tuple(sorted(ids))
 if ids in basis_cache:return basis_cache[ids]
 used=set(i for i in ids if i<6);new=[i for i in ids if i>=6];rows=[r for r in range(6)if r not in used]
 scaled=abs(determinant([[vs[i][r]for i in new]for r in rows]))*2**len(used)
 assert scaled%32==0
 index=scaled//32
 if len(basis_cache)<1000:assert scaled==abs(determinant([[vs[i][r]for i in ids]for r in range(6)]))
 if not index:answer=(True,'dependent')
 elif index>2:answer=(False,'index_greater_than_two')
 else:
  key=canon([[pair[i][j]for j in ids]for i in ids])
  allowed=(key in allowed1)if index==1 else key==(5905,256)
  answer=(allowed,'allowed_index_'+str(index) if allowed else 'excluded_index_'+str(index)+'_chart_'+str(key))
 basis_cache[ids]=answer
 return answer
starfree_cache={}
def starfree8(ids):
 ids=tuple(sorted(ids))
 if ids not in starfree_cache:starfree_cache[ids]=not any(tri in stars for tri in combinations(ids,3))
 return starfree_cache[ids]
counts=Counter();kept=set()
for q in combinations(extras,4):
 counts['all_four_extra_sets']+=1;ids=fixed+q
 if any(abs(pair[i][j])>1 for i,j in combinations(ids,2)):
  counts['pair_reject']+=1;continue
 bad=False
 for selected in combinations(ids,6):
  ok,reason=basis_ok(selected)
  if not ok:counts['basis_reject']+=1;reasons[reason]+=1;bad=True;break
 if bad:continue
 counts['all_basis_tests_passed']+=1
 if any(starfree8(selected)for selected in combinations(ids,8)):
  counts['starfree_eight_reject']+=1;continue
 kept.add(q)
counts['retained']=len(kept)
layers=[{'extra_count':4,'full_set_size':10,'counts':dict(counts),'sets':[list(q)for q in sorted(kept)]}]
print('layer4',dict(counts),'basis_cache',len(basis_cache),'seconds',time.monotonic()-start,flush=True)
prev=kept
for k in range(5,20):
 groups=defaultdict(list)
 for q in sorted(prev):groups[q[:-1]].append(q[-1])
 kept=set();counts=Counter()
 for prefix,last in groups.items():
  for a,b in combinations(last,2):
   q=prefix+(a,b)
   if not all(tuple(sub)in prev for sub in combinations(q,k-1)):continue
   counts['all_previous_subsets']+=1;bad=False
   if k<=6:
    for f in combinations(fixed,6-k):
     ok,reason=basis_ok(q+f)
     if not ok:counts['new_basis_reject']+=1;reasons[reason]+=1;bad=True;break
   if bad:continue
   if k<=8 and any(starfree8(q+f)for f in combinations(fixed,8-k)):
    counts['new_starfree_eight_reject']+=1;continue
   kept.add(q)
 counts['retained']=len(kept)
 layers.append({'extra_count':k,'full_set_size':6+k,'counts':dict(counts),'sets':[list(q)for q in sorted(kept)]})
 print('layer',k,dict(counts),'basis_cache',len(basis_cache),'seconds',time.monotonic()-start,flush=True)
 if not kept:break
 prev=kept
assert not layers[-1]['sets']
# Fixed triangle symmetries: row/column permutations, sign reversal, transpose.
actions=set()
vector_lookup={v:i for i,v in enumerate(vs)}
for rows,cols,flip,swap in product(permutations(range(3)),permutations(range(3)),(-1,1),(False,True)):
 S=[[0]*6 for _ in range(6)]
 for i in range(3):
  S[(3 if swap else 0)+rows[i]][i]=1
  S[(0 if swap else 3)+cols[i]][3+i]=flip
 assert [[sum(S[a][i]*B[a][b]*S[b][j]for a in range(6)for b in range(6))for j in range(6)]for i in range(6)]==[[(-1 if swap else 1)*B[i][j]for j in range(6)]for i in range(6)]
 assert all(sum(row)%2==1 for row in S)
 action=[]
 for i,j,sign in product(range(3),range(3),(-1,1)):
  a,b=rows[i],cols[j]
  if swap:a,b=b,a
  action.append(6+2*(3*a+b)+(0 if flip*sign==-1 else 1))
 for old,new in zip(range(6,24),action):
  transformed=orient([sum(row[k]*vs[old][k]for k in range(6))for row in S])
  assert vector_lookup[transformed]==new
 actions.add(tuple(action))
assert len(actions)==144
lookup={v:i for i,v in enumerate(vs)}
# K=2B^-1 in the canonical triangle coordinates.
K=[[0]*6 for _ in range(6)]
for i in range(6):
 for j in range(6):
  if i//3==j//3:K[i][j]=(2*int(i==j)-1)*(1 if i<3 else -1)
assert [[sum(K[i][k]*B[k][j]for k in range(6))for j in range(6)]for i in range(6)]==[[2*int(i==j)for j in range(6)]for i in range(6)]
normal_cache={}
def normalized_inverse(inds):
 if inds in normal_cache:return normal_cache[inds]
 G=[[pair[i][j]for j in inds]for i in inds]
 unseen=set(range(6));components=[]
 while unseen:
  component={min(unseen)};todo=list(component)
  while todo:
   i=todo.pop()
   for j in range(6):
    if G[i][j] and j not in component:component.add(j);todo.append(j)
  unseen-=component;components.append(sorted(component))
 assert sorted(map(len,components))==[3,3]
 bysign={G[c[0]][c[1]]*G[c[0]][c[2]]*G[c[1]][c[2]]:c for c in components}
 assert set(bysign)=={-1,1}
 order=bysign[-1]+bysign[1];signs=[1]*6
 for start,wanted in ((0,-1),(3,1)):
  for j in (start+1,start+2):signs[j]=wanted*G[order[start]][order[j]]
 U2=[[vs[inds[order[j]]][i]*signs[j]for j in range(6)]for i in range(6)]
 assert [[sum(U2[a][i]*B[a][b]*U2[b][j]for a in range(6)for b in range(6))for j in range(6)]for i in range(6)]==[[4*B[i][j]for j in range(6)]for i in range(6)]
 assert abs(determinant(U2))==64
 # The image of the all-ones half glue lies in old K: U2*1/4 is integer or all-half-integer.
 glue=[sum(row)%4 for row in U2];assert glue==[0]*6 or glue==[2]*6
 # inv4=4U^-1=K U2^t B, an integer matrix; U=U2/2.
 inv4=[[sum(K[i][a]*U2[b][a]*B[b][j]for a in range(6)for b in range(6))for j in range(6)]for i in range(6)]
 assert [[sum(inv4[i][a]*U2[a][j]for a in range(6))for j in range(6)]for i in range(6)]==[[8*int(i==j)for j in range(6)]for i in range(6)]
 normal_cache[inds]=(inv4,U2)
 return inv4,U2
for layer in layers:
 qs={tuple(q)for q in layer['sets']}
 if not qs:continue
 unseen=set(qs);reps=[];owner={}
 while unseen:
  q=min(unseen);orbit={tuple(sorted(a[i-6]for i in q))for a in actions}
  assert orbit<=qs
  ri=len(reps);reps.append(q);owner.update({r:ri for r in orbit});unseen-=orbit
 parent=list(range(len(reps)))
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 witnesses=[];examined=0;outside=0
 for ri,q in enumerate(reps):
  ids=fixed+q
  for inds in combinations(ids,6):
   ok,reason=basis_ok(inds);assert ok
   if reason!='allowed_index_2':continue
   examined+=1;inv4,U2=normalized_inverse(inds);transformed=[]
   for i in ids:
    numerator=[sum(row[j]*vs[i][j]for j in range(6))for row in inv4]
    assert all(x%4==0 for x in numerator)
    v=orient([x//4 for x in numerator])
    if v not in lookup:outside+=1;break
    transformed.append(lookup[v])
   else:
    assert len(set(transformed))==len(ids) and set(fixed)<=set(transformed)
    newq=tuple(sorted(set(transformed)-set(fixed)));assert newq in qs
    rj=owner[newq]
    if find(ri)!=find(rj):
     witnesses.append({'from_fixed_orbit':ri,'to_fixed_orbit':rj,'basis_indices':inds,'twice_normalized_basis':U2,'four_times_inverse':inv4,'target_extra_indices':newq})
     parent[find(rj)]=find(ri)
 groups={}
 for i in range(len(reps)):groups.setdefault(find(i),[]).append(i)
 layer['sets_sha256']=hashlib.sha256(json.dumps(sorted(qs),separators=(',',':')).encode()).hexdigest()
 layer['equivalence']={'fixed_basis_symmetries':len(actions),'fixed_basis_orbits':len(reps),'basis_equivalence_orbits':len(groups),'index_two_bases_examined':examined,'transformed_sets_outside_root_list':outside,
  'fixed_orbit_representatives':reps,'groups':list(groups.values()),'union_witnesses':witnesses,
  'representative_sets':[{'extra_indices':reps[g[0]],'twice_vectors':[vs[i]for i in fixed+reps[g[0]]]}for g in groups.values()]}
 print('compression size',layer['full_set_size'],'fixedorbits',len(reps),'basisorbits',len(groups),'outside',outside,'seconds',time.monotonic()-start,flush=True)
for layer in layers:
 layer['retained_full_sets']=len(layer.pop('sets'))
report={'scope':'Exact necessary cover of all possible full minimum sets outsideD4 in triangle root-only chart. Every retained set is a potential FULL set; no maximal-clique equalities are assumed. No metrics solved.',
 'chart':[5905,256],'twice_coordinates':vs,'fixed':fixed,'index_one_globally_allowed_outside_D4':sorted(allowed1),
 'index_two_allowed':[[5905,256]],'star_test':'Pairwise wedge zero plus real rank3 using exact integer minors; no binary/TU shortcut.',
 'layers':layers,'basis_cache_entries':len(basis_cache),'starfree_eight_cache_entries':len(starfree_cache),'basis_rejection_reasons':dict(reasons),
 'source_sha256':{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()for name in['six-basis-output.json','index-one-relaxation-output.json','canonical_basis_check.py']}}
(ROOT/'triangle-full-cover-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('completed seconds',time.monotonic()-start,'retained fullsets',sum(x['retained_full_sets']for x in layers),flush=True)
