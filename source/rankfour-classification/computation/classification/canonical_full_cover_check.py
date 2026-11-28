"""Regenerate all possible full minimum-set covers for the two remaining large index-one charts. Standard library only. Input JSONs are previous source-generated stage outputs, never solver caches."""
from pathlib import Path
from itertools import combinations,product,permutations
from fractions import Fraction as F
import argparse,hashlib
from collections import Counter,defaultdict
import json,time
ROOT=Path(__file__).resolve().parent
ns={'__file__':str(ROOT/'canonical_basis_check.py')};code=(ROOT/'canonical_basis_check.py').read_text();exec(code[:code.index('reports=[]')],ns)
canon=ns['canon'];global_allowed=ns['remaining'];source=ns['src']
def determinant(a):
 a=[list(row) for row in a];prev=1;sgn=1
 for k in range(len(a)-1):
  if not a[k][k]:
   p=next((i for i in range(k+1,len(a)) if a[i][k]),None)
   if p is None:return 0
   a[k],a[p]=a[p],a[k];sgn=-sgn
  pivot=a[k][k]
  for i in range(k+1,len(a)):
   for j in range(k+1,len(a)):
    v=a[i][j]*pivot-a[i][k]*a[k][j];assert v%prev==0;a[i][j]=v//prev
   a[i][k]=0
  prev=pivot
 return sgn*a[-1][-1]
charts=[e for e in json.loads((ROOT/'canonical-pair-exchange-output.json').read_text())['charts'] if tuple(e['chart']) in [(656,0),(657,0)]]
def compress(record,B,qs,ns):
 start=time.monotonic();key=tuple(record['chart']);pairs=ns['pairs'];supportmap=ns['supportmap'];tree=ns['graphdata'][key[0]][1]
 vs=[tuple(v) for v in record['vectors']];fixed=record['fixed'];lookup={v:i for i,v in enumerate(vs)}
 def orient(w):return tuple(w if next(x for x in w if x)>0 else [-x for x in w])
 actions=set()
 for p in permutations(range(6)):
  if any(bool(B[i][j])!=bool(B[p[i]][p[j]]) for i,j in pairs):continue
  for signs in product((-1,1),repeat=6):
   if not any(all(signs[i]*signs[j]*B[p[i]][p[j]]==flip*B[i][j] for i,j in pairs) for flip in (-1,1)):continue
   a=[]
   for v in vs:
    w=[0]*6
    for i in range(6):w[p[i]]=signs[i]*v[i]
    a.append(lookup[orient(w)])
   actions.add(tuple(a))
 unseen=set(qs);reps=[];owner={}
 while unseen:
  q=min(unseen);orb={tuple(sorted(a[i] for i in q)) for a in actions};assert orb<=qs
  k=len(reps);reps.append(q);owner.update({r:k for r in orb});unseen-=orb
 parent=list(range(len(reps)))
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 def union(i,j):parent[find(j)]=find(i)
 pair=[[sum(u[i]*B[i][j]*v[j] for i in range(6) for j in range(6)) for v in vs] for u in vs]
 cache={};witness=[];samebases=0
 for ri,q in enumerate(reps):
  ids=sorted(fixed+list(q))
  for inds in combinations(ids,6):
   if inds not in cache:
    G=[[pair[i][j] for j in inds] for i in inds];mask=sum(1<<k for k,(i,j) in enumerate(pairs) if G[i][j]);rep,act=supportmap[mask]
    if rep!=key[0]:cache[inds]=None;continue
    # The support is a forest; its signs always switch to the all-positive representative.
    p=[next(iter(set.intersection(*(set(pairs[act[k]]) for k,(a,b) in enumerate(pairs) if i in (a,b))))) for i in range(6)]
    pinv=[p.index(i) for i in range(6)];sign=[1]*6
    for _,i,j in tree:sign[j]=sign[i]*G[pinv[i]][pinv[j]]
    U=[[vs[inds[pinv[j]]][i]*sign[j] for j in range(6)] for i in range(6)]
    assert [[sum(U[a][i]*B[a][b]*U[b][j] for a in range(6) for b in range(6)) for j in range(6)] for i in range(6)]==B
    aug=[[F(x) for x in row]+[F(i==j) for j in range(6)] for i,row in enumerate(U)]
    for j in range(6):
     k=next(k for k in range(j,6) if aug[k][j]);aug[k],aug[j]=aug[j],aug[k];x=aug[j][j];aug[j]=[a/x for a in aug[j]]
     for k in range(6):
      if k!=j:
       x=aug[k][j];aug[k]=[a-x*b for a,b in zip(aug[k],aug[j])]
    inv=[row[6:] for row in aug];assert all(x.denominator==1 for row in inv for x in row)
    cache[inds]=[[int(x) for x in row] for row in inv]
   inv=cache[inds]
   if inv is None:continue
   samebases+=1
   transformed={lookup[orient([sum(row[j]*vs[i][j] for j in range(6)) for row in inv])] for i in ids}
   assert len(transformed)==6+len(q) and set(fixed)<=transformed
   newq=tuple(sorted(transformed-set(fixed)));assert newq in qs
   rj=owner[newq]
   if find(ri)!=find(rj):witness.append({'from':ri,'to':rj,'basis':inds,'inverse_normalized_basis':inv,'target_quad':newq});union(ri,rj)
 groups={}
 for i in range(len(reps)):groups.setdefault(find(i),[]).append(i)
 out={'representative_sets':[{'extra_indices':reps[g[0]],'vectors':[vs[i] for i in sorted(fixed+list(reps[g[0]]))]} for g in groups.values()],'scope':'Exact basis-equivalence compression of necessary full-set candidates; metric decisions occur in subsequent stages','retained_sets':len(qs),'fixed_basis_actions':len(actions),'fixed_basis_orbits':len(reps),'all_basis_orbits':len(groups),'same_key_bases_examined':samebases,'cached_six_subsets':len(cache),'fixed_basis_orbit_representatives':reps,'groups':list(groups.values()),'union_witnesses':witness}
 return out

def extend(record,B,prev,pair,stars):
 vs=record['vectors'];fixed=record['fixed'];key=tuple(record['chart'])
 layers=[{'extra_count':4,'retained':len(prev),'sets':prev}]
 for k in range(5,len(vs)-5):
  groups=defaultdict(list)
  for q in sorted(prev):groups[q[:-1]].append(q[-1])
  kept=set();counts=Counter()
  for prefix,lasts in groups.items():
   for a,b in combinations(lasts,2):
    q=prefix+(a,b)
    if not all(tuple(t) in prev for t in combinations(q,k-1)):continue
    counts['all_previous_subsets']+=1;bad=False
    if k<=6:
     for fix in combinations(fixed,6-k):
      inds=tuple(sorted(q+fix));d=abs(determinant([[vs[i][r] for i in inds] for r in range(6)]))
      if d>1:counts['new_TU_reject']+=1;bad=True;break
      if d:
       kk=canon([[pair[i][j] for j in inds] for i in inds])
       if kk<key or kk not in global_allowed:counts['new_basis_key_reject']+=1;bad=True;break
    if bad:continue
    if k<=8:
     for fix in combinations(fixed,8-k):
      ids=sorted(q+fix)
      if not any(t in stars for t in combinations(ids,3)):counts['new_starfree8_reject']+=1;bad=True;break
    if not bad:kept.add(q)
  layers.append({'extra_count':k,**dict(counts),'retained':len(kept),'sets':kept})
  if not kept:break
  prev=kept
 assert not layers[-1]['sets'], 'Enumeration must end with an empty layer'
 return layers

start=time.monotonic();results=[]
for record in charts:
 key=tuple(record['chart']);B=next(e['B'] for e in source if (e['graph_mask'],e['negative_mask'])==key);vs=record['vectors'];fixed=record['fixed'];extras=[i for i in range(len(vs)) if i not in fixed];A=dict(record['adjacency']);pair=[[sum(u[i]*B[i][j]*v[j] for i in range(6) for j in range(6)) for v in vs] for u in vs];mods=[sum((v[i]%2)<<i for i in range(6)) for v in vs]
 stars=[set(ids) for ids in combinations(range(len(vs)),3) if mods[ids[0]]^mods[ids[1]]^mods[ids[2]] and all(pair[i][j]==0 for i,j in combinations(ids,2))]
 star_lookup={tuple(sorted(st)) for st in stars}
 assert all(vs[index]==[int(j==r) for j in range(6)] for r,index in enumerate(fixed))
 fixed_positions={index:r for r,index in enumerate(fixed)}
 def reduced_basis_det(inds):
  used_rows={fixed_positions[i] for i in inds if i in fixed_positions}
  cols=[i for i in inds if i not in fixed_positions]
  rs=[r for r in range(6) if r not in used_rows]
  assert len(cols)==len(rs) and len(cols)<=4
  return 1 if not cols else abs(determinant([[vs[i][r] for i in cols] for r in rs]))

 def gen4(P,R=()):
  if len(R)==4:yield R;return
  while P.bit_count()>=4-len(R):
   bit=P&-P;P^=bit;i=bit.bit_length()-1
   yield from gen4(P&A[i],R+(i,))
 cache={};counts=Counter();kept=[];reject=[]
 for extra in gen4(sum(1<<i for i in extras)):
  counts['pair_exchange_cliques']+=1
  if counts['pair_exchange_cliques']%10000==0:print('progress',counts['pair_exchange_cliques'],'cache',len(cache),'seconds',time.monotonic()-start,flush=True)
  ids=sorted(fixed+list(extra));bad=None
  for inds in combinations(ids,6):
   if inds not in cache:
    det=reduced_basis_det(inds)
    if len(cache)<1000:assert det==abs(determinant([[vs[i][r] for i in inds] for r in range(6)]))
    cache[inds]=(det,canon([[pair[i][j] for j in inds] for i in inds]) if abs(det)==1 else None)
   det,kk=cache[inds]
   if abs(det)>1:bad={'basis':inds,'det':det,'reason':'not_TU'};break
   if det and (kk<key or kk not in global_allowed):bad={'basis':inds,'new_key':kk,'reason':'smaller_key' if kk<key else 'globally_excluded'};break
  if bad:continue
  counts['TU_and_all_basis_keys']+=1
  st=[set(triple) for triple in combinations(ids,3) if triple in star_lookup]
  if any(all(i in s or j in s for s in st) for i,j in combinations(ids,2)):
   counts['starfree8_reject']+=1;continue
  counts['retained']+=1;kept.append(extra)
 all_layers=extend(record,B,{tuple(q) for q in kept},pair,star_lookup)
 compact=[]
 for layer in all_layers:
  retained=layer.pop('sets')
  layer['retained_sets_sha256']=hashlib.sha256(json.dumps(sorted(retained),separators=(',',':')).encode()).hexdigest()
  if retained:layer['equivalence']=compress(record,B,retained,ns)
  compact.append(layer)
 results.append({'chart':key,'B':B,'candidate_vectors':vs,'fixed':fixed,'selected_ten_counts':dict(counts),'basis_cache_entries':len(cache),'layers':compact})
 print(key,dict(counts),'classcounts',[x.get('equivalence',{}).get('all_basis_orbits',0) for x in compact],'seconds',time.monotonic()-start,flush=True)
json.dump({'scope':'Exhaustive necessary cover for all full minimum sets in the two large least-basis charts; metric decisions occur in subsequent stages','charts':results},(ROOT/'canonical-full-cover-output.json').open('w'),indent=2)
