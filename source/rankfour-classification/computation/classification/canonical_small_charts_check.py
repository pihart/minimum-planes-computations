"""Complete small-chart selected-ten filters and all-six-basis canonical tests. Standard library only."""
from pathlib import Path
from itertools import combinations,product,permutations
from collections import Counter
import json,time
ROOT=Path(__file__).resolve().parent
source=json.loads((ROOT/'six-basis-output.json').read_text())['bases'];charts=[e for e in json.loads((ROOT/'canonical-basis-output.json').read_text())['charts'] if 10<=len(e['kept'])<=19]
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
reports=[];start=time.monotonic()
for e in charts:
 key=tuple(e['chart']);B=next(s['B'] for s in source if (s['graph_mask'],s['negative_mask'])==key);vs=[tuple(c) for c in e['kept']]
 n=len(vs);fixed=[vs.index(tuple(int(i==j) for i in range(6))) for j in range(6)];extras=[i for i in range(n) if i not in fixed]
 mods=[sum((v[i]%2)<<i for i in range(6)) for v in vs]
 pair=[[sum(u[i]*B[i][j]*v[j] for i in range(6) for j in range(6)) for v in vs] for u in vs]
 def lift(ids):return any(all(vs[ids[0]][k]+sum(sign*vs[i][k] for sign,i in zip(signs,ids[1:]))==0 for k in range(6)) for signs in product((-1,1),repeat=len(ids)-1))
 def xor(ids):
  z=0
  for i in ids:z^=mods[i]
  return z
 stars=[sum(1<<i for i in ids) for ids in combinations(range(n),3) if xor(ids)!=0 and all(pair[i][j]==0 for i,j in combinations(ids,2))]
 badcircuits=[sum(1<<i for i in ids) for size in (3,4) for ids in combinations(range(n),size) if xor(ids)==0 and not lift(ids)]
 badtu=[]
 for size in (2,3,4):
  for ids in combinations(extras,size):
   if any(abs(determinant([[vs[i][r] for i in ids] for r in rows]))>1 for rows in combinations(range(6),size)):
    badtu.append(sum(1<<i for i in ids))
 counts=Counter();survivors=[]
 for extra in combinations(extras,4):
  counts['selected_tens']+=1;ids=fixed+list(extra);mask=sum(1<<i for i in ids)
  if any(mods[i]==mods[j] or abs(pair[i][j])>1 for i,j in combinations(ids,2)):continue
  counts['pairwise']+=1
  if any(mask&z==z for z in badcircuits):continue
  counts['short_relations']+=1
  if any(mask&z==z for z in badtu):continue
  counts['totally_unimodular']+=1
  # An eight-subset is star-free iff the deleted pair meets every star.
  st=[z for z in stars if mask&z==z]
  if any(all(z&((1<<i)|(1<<j)) for z in st) for i,j in combinations(ids,2)):continue
  counts['no_starfree_eight']+=1;survivors.append(list(extra))
 reports.append({'chart':key,'candidate_count':n,'vectors':vs,'fixed':fixed,'counts':dict(counts),'surviving_extra_quadruples':survivors})
 print(key,n,dict(counts),'elapsed',time.monotonic()-start,flush=True)

def make_canonicalizer():
 pairs=list(combinations(range(6),2));pairidx={p:i for i,p in enumerate(pairs)}
 actions=[[pairidx[tuple(sorted((p[i],p[j])))] for i,j in pairs] for p in permutations(range(6))]
 inverses=[[a.index(i) for i in range(15)] for a in actions]
 def transform(mask,act):
  return sum(1<<act[i] for i in range(15) if mask>>i&1)
 start=time.monotonic();unseen=set(range(1<<15));supportmap={};graphdata={}
 while unseen:
  rep=min(unseen);autos=[]
  for a,ia in zip(actions,inverses):
   m=transform(rep,a)
   if m not in supportmap:supportmap[m]=(rep,ia)
   if m==rep:autos.append(a)
   unseen.discard(m)
  edges=[i for i in range(15) if rep>>i&1];tree=[];seen=set()
  for root in range(6):
   if root in seen:continue
   seen.add(root)
   while True:
    found=False
    for k in edges:
     i,j=pairs[k]
     if (i in seen)!=(j in seen):
      if j in seen:i,j=j,i
      seen.add(j);tree.append((k,i,j));found=True;break
    if not found:break
  graphdata[rep]=(edges,tree,autos)
 cache={}
 def canon(B):
  mask=sum(1<<k for k,(i,j) in enumerate(pairs) if B[i][j]);neg=sum(1<<k for k,(i,j) in enumerate(pairs) if B[i][j]<0)
  if (mask,neg) in cache:return cache[mask,neg]
  rep,act=supportmap[mask];neg=transform(neg,act);edges,tree,autos=graphdata[rep]
  def normalize(signs):
   vertex=[0]*6
   for k,i,j in tree:vertex[j]=vertex[i]^((signs>>k)&1)
   return sum(1<<k for k in edges if ((signs>>k)&1)^vertex[pairs[k][0]]^vertex[pairs[k][1]])
  out=(rep,min(normalize(transform(neg,a)^flip) for a in autos for flip in (0,rep)))
  cache[mask,sum(1<<k for k,(i,j) in enumerate(pairs) if B[i][j]<0)]=out
  return out
 return canon

canon=make_canonicalizer()
global_allowed={tuple(e['chart']) for e in json.loads((ROOT/'index-one-relaxation-output.json').read_text())['unexcluded_charts']}
index_one_keys={(e['graph_mask'],e['negative_mask']) for e in source if e['det']==-1}
for e in source:assert canon(e['B'])==(e['graph_mask'],e['negative_mask'])
for record in reports:
 key=tuple(record['chart']);B=next(e['B'] for e in source if (e['graph_mask'],e['negative_mask'])==key)
 vs=record['vectors'];pair=[[sum(u[i]*B[i][j]*v[j] for i in range(6) for j in range(6)) for v in vs] for u in vs]
 basis_cache={};kept=[];rejected=[]
 for extra in record['surviving_extra_quadruples']:
  ids=sorted(record['fixed']+extra);bad=None
  for inds in combinations(ids,6):
   if inds not in basis_cache:
    det=determinant([[vs[i][r] for i in inds] for r in range(6)])
    assert abs(det)<=1
    basis_cache[inds]=None if det==0 else canon([[pair[i][j] for j in inds] for i in inds])
   newkey=basis_cache[inds]
   if newkey is not None:assert newkey in index_one_keys
   if newkey is not None and (newkey<key or newkey not in global_allowed):
    bad={'basis':inds,'new_key':newkey,'reason':'smaller_canonical_key' if newkey<key else 'globally_excluded_chart'};break
  if bad:rejected.append({'extra':extra,'witness':bad})
  else:kept.append(extra)
 record['all_basis_test']={'kept_extra_quadruples':kept,'rejected':rejected,'basis_cache_entries':len(basis_cache)}
 if kept:
  used=sorted(set().union(*map(set,kept)));allowed={tuple(q) for q in kept}
  extensions=[q for q in combinations(used,5) if all(tuple(v) in allowed for v in combinations(q,4))]
  basis_counts=[]
  for q in kept:
   ids=record['fixed']+q
   count=sum(determinant([[vs[i][r] for i in inds] for r in range(6)])!=0 for inds in combinations(ids,6))
   basis_counts.append({'extra':q,'matroid_bases':count})
  record['full_set_extension_check']={'used_extra_indices':used,'five_extra_extensions':extensions,'matroid_basis_counts':basis_counts}

 print('All-basis test',key,'input',len(record['surviving_extra_quadruples']),'retained',len(kept),flush=True)
report={'scope':'Complete necessary selected-ten census for the six small canonical charts; no metric-feasibility assertion. Conditional canonical removals are not promoted to global exclusions.',
 'charts':reports}
(ROOT/'canonical-small-charts-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('Completed in',time.monotonic()-start,'seconds')
