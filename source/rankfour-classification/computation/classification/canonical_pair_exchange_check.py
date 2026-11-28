"""Exact pair-exchange graph and bounded selected-ten refinements. Standard library only.
The two graphs with more than1000 four-cliques are counted but not refined here.
"""
from pathlib import Path
from itertools import combinations,product,permutations
from collections import Counter
import json,time
ROOT=Path(__file__).resolve().parent
source=json.loads((ROOT/'six-basis-output.json').read_text())['bases']
global_allowed={tuple(e['chart']) for e in json.loads((ROOT/'index-one-relaxation-output.json').read_text())['unexcluded_charts']}
small_removed={tuple(e['chart']) for e in json.loads((ROOT/'canonical-small-charts-output.json').read_text())['charts'] if not e['all_basis_test']['kept_extra_quadruples']}
charts=[e for e in json.loads((ROOT/'canonical-basis-output.json').read_text())['charts'] if len(e['kept'])>=10 and tuple(e['chart']) not in small_removed]
assert len(charts)==7
rows=list(combinations(range(6),2))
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
for e in source:assert canon(e["B"])==(e["graph_mask"],e["negative_mask"])
results=[];start=time.monotonic()
for e in charts:
 key=tuple(e['chart']);B=next(s['B'] for s in source if (s['graph_mask'],s['negative_mask'])==key);vs=[tuple(v) for v in e['kept']];fixed=[vs.index(tuple(int(i==j) for i in range(6))) for j in range(6)];extras=[i for i in range(len(vs)) if i not in fixed]
 mods=[sum((z%2)<<i for i,z in enumerate(v)) for v in vs];bs=[[sum(B[i][j]*v[j] for j in range(6)) for i in range(6)] for v in vs]
 A={i:0 for i in extras};counts=Counter();cuts=[]
 for u,v in combinations(extras,2):
  counts['pairs']+=1;c,d=vs[u],vs[v];wedge=sum(c[i]*bs[v][i] for i in range(6))
  if mods[u]==mods[v] or abs(wedge)>1:counts['pair_bound_reject']+=1;continue
  dets=[c[i]*d[j]-c[j]*d[i] for i,j in rows]
  if any(abs(z)>1 for z in dets):counts['TU_two_minor_reject']+=1;continue
  bad=None
  for (i,j),det in zip(rows,dets):
   if det==0:continue
   new=[r[:] for r in B]
   for k in range(6):
    if k in (i,j):continue
    new[i][k]=new[k][i]=bs[u][k];new[j][k]=new[k][j]=bs[v][k]
   new[i][i]=new[j][j]=0;new[i][j]=new[j][i]=wedge
   kk=canon(new)
   if kk<key or kk not in global_allowed:
    bad={'pair':[u,v],'replacement_positions':[i,j],'new_key':kk,'reason':'smaller_key' if kk<key else 'globally_excluded'};break
  if bad:counts['two_exchange_reject']+=1;cuts.append(bad);continue
  A[u]|=1<<v;A[v]|=1<<u;counts['edges']+=1
 nodes=0
 def count4(depth,P):
  global nodes
  nodes+=1
  if P.bit_count()<4-depth:return 0
  if depth==3:return P.bit_count()
  total=0
  while P:
   bit=P&-P;P^=bit;i=bit.bit_length()-1;total+=count4(depth+1,P&A[i])
  return total
 four=count4(0,sum(1<<i for i in extras))
 item={'chart':key,'candidate_count':len(vs),'fixed':fixed,'vectors':vs,'pair_counts':dict(counts),'four_extra_cliques':four,'counting_nodes':nodes,'adjacency':[[i,A[i]] for i in extras],'exchange_cuts':cuts}
 results.append(item);print(key,dict(counts),'4cliques',four,'seconds',time.monotonic()-start,flush=True)

for record in results:
 if record['four_extra_cliques']>1000:
  record['selected_ten_refinement']={'completed':False,'reason':'four-clique count exceeds the declared1000-set bound'};continue
 key=tuple(record['chart']);B=next(e['B'] for e in source if (e['graph_mask'],e['negative_mask'])==key);vs=record['vectors'];fixed=record['fixed'];extras=[i for i in range(len(vs)) if i not in fixed];A=dict(record['adjacency']);pair=[[sum(u[i]*B[i][j]*v[j] for i in range(6) for j in range(6)) for v in vs] for u in vs];mods=[sum((v[i]%2)<<i for i in range(6)) for v in vs]
 stars=[set(ids) for ids in combinations(range(len(vs)),3) if mods[ids[0]]^mods[ids[1]]^mods[ids[2]] and all(pair[i][j]==0 for i,j in combinations(ids,2))]
 def gen4(P,R=()):
  if len(R)==4:yield R;return
  while P.bit_count()>=4-len(R):
   bit=P&-P;P^=bit;i=bit.bit_length()-1
   yield from gen4(P&A[i],R+(i,))
 cache={};counts=Counter();kept=[];reject=[]
 for extra in gen4(sum(1<<i for i in extras)):
  counts['pair_exchange_cliques']+=1;ids=sorted(fixed+list(extra));bad=None
  for inds in combinations(ids,6):
   if inds not in cache:
    det=determinant([[vs[i][r] for i in inds] for r in range(6)])
    cache[inds]=(det,canon([[pair[i][j] for j in inds] for i in inds]) if abs(det)==1 else None)
   det,kk=cache[inds]
   if abs(det)>1:bad={'basis':inds,'det':det,'reason':'not_TU'};break
   if det and (kk<key or kk not in global_allowed):bad={'basis':inds,'new_key':kk,'reason':'smaller_key' if kk<key else 'globally_excluded'};break
  if bad:reject.append({'extra':extra,'witness':bad});continue
  counts['TU_and_all_basis_keys']+=1
  st=[s for s in stars if s.issubset(ids)]
  if any(all(i in s or j in s for s in st) for i,j in combinations(ids,2)):
   counts['starfree8_reject']+=1;continue
  counts['retained']+=1;kept.append(extra)
 record['selected_ten_refinement']={'completed':True,'counts':dict(counts),'kept':kept,'rejected':reject,'basis_cache_entries':len(cache)}
 if kept:
  allowed={tuple(q) for q in kept};used=sorted(set().union(*map(set,allowed)))
  five=[q for q in combinations(used,5) if all(z in allowed for z in combinations(q,4))]
  record['full_set_extension_check']={'used_extra_indices':used,'five_extra_extensions':five}
 print(key,dict(counts),'bases',len(cache),'seconds',time.monotonic()-start,flush=True)

report={'scope':'Necessary pair-exchange cover and completed selected-ten refinements only for graphs with at most1000 four-cliques; larger graphs are explicitly not refined. No metric-feasibility assertion.', 'charts':results}
(ROOT/'canonical-pair-exchange-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('Complete bounded pair-exchange check in',time.monotonic()-start,'seconds')
