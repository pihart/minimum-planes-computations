"""Exact single-exchange reduction for lexicographically least minimum bases. Standard library only."""
from itertools import combinations,permutations
from pathlib import Path
from collections import Counter
import json,time
ROOT=Path(__file__).resolve().parent
src=json.loads((ROOT/'six-basis-output.json').read_text())['bases'];remaining={tuple(e['chart']) for e in json.loads((ROOT/'index-one-relaxation-output.json').read_text())['unexcluded_charts']}
charts=[e for e in src if (e['graph_mask'],e['negative_mask']) in remaining]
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
for e in src:assert canon(e['B'])==(e['graph_mask'],e['negative_mask'])
print('canonicalizer matches all181 source keys',time.monotonic()-start,flush=True)
index_one_keys={(e['graph_mask'],e['negative_mask']) for e in src if e['det']==-1}
reports=[]
for e in charts:
 B=e['B'];key=(e['graph_mask'],e['negative_mask']);kept=[];removed=[]
 for vv in e['twice_coordinates']:
  assert all(x%2==0 for x in vv);c=[x//2 for x in vv]
  b=[sum(x*y for x,y in zip(row,c)) for row in B]
  witnesses=[]
  for i,x in enumerate(c):
   if x==0:continue
   assert abs(x)==1
   new=[row[:] for row in B]
   for j in range(6):new[i][j]=new[j][i]=b[j] if j!=i else 0
   newkey=canon(new)
   assert newkey in index_one_keys
   if newkey<key or newkey not in remaining:witnesses.append({'replace':i,'new_key':newkey,'reason':'smaller_canonical_key' if newkey<key else 'globally_excluded_chart'})
  if witnesses:removed.append({'c':c,'witness':witnesses[0]})
  else:kept.append(c)
 assert all([int(j==i) for j in range(6)] in kept for i in range(6))
 reports.append({'chart':key,'before':len(e['twice_coordinates']),'kept':kept,'removed':removed})
 print(key,'before',len(e['twice_coordinates']),'kept',len(kept),flush=True)
report={'scope':'Necessary candidates at lexicographically minimal maximal-index-one minimum basis; not metric classification. Lex-only eliminations are never promoted to globally excluded charts.','input_chart_count':len(charts),'chart_count_with_at_least_ten_candidates':sum(len(e['kept'])>=10 for e in reports),'charts':reports}
(ROOT/'canonical-basis-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('remaining at least10',sum(len(e['kept'])>=10 for e in reports),'elapsed',time.monotonic()-start,'cache',len(cache),flush=True)
