#!/usr/bin/env python3
"""Map every uniform d1 record to the fresh proposed reference list by checked basis exchanges.
This is an exact combinatorial/integral mapping check, not a metric certificate checker.
"""
from pathlib import Path
from itertools import permutations,product,combinations
from collections import deque,Counter
import json,gzip,time,hashlib
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parent;src=ROOT/'source';INPUT=ROOT/'run24';start=time.perf_counter()
ns={'__file__':str(src/'canonical_basis_check.py')};c=(src/'canonical_basis_check.py').read_text();exec(c[:c.index('reports=[]')],ns);canon=ns['canon']
allowed=set(ns['remaining'])-{(759,0),(5919,256)}
cover=json.loads((INPUT/'uniform-cover-results.json').read_text())
expected=allowed|{(5905,256)}
assert cover['status']=='complete' and not cover['omitted_charts']
assert {tuple(k) for k in cover['selected_charts']}==expected
assert {tuple(e['chart']) for e in cover['charts']}==expected and len(cover['charts'])==len(expected)
charts={};loaded=set();basis_source={(e['graph_mask'],e['negative_mask']):e for e in ns['src']}
for rec in cover['charts']:
 assert rec['status']=='complete' and all(l['complete'] for l in rec['layers'])
 assert rec['layers'][-1]['counts']['retained']==0 and all(l['counts']['retained']>0 for l in rec['layers'][:-1])
 assert [l['extra_count'] for l in rec['layers']]==list(range(1,len(rec['layers'])+1))
 p=INPUT/rec['data_file'];e=json.load(gzip.open(p,'rt'));key=tuple(e['chart'])
 assert key==tuple(rec['chart']) and key not in loaded and e['status']=='complete';loaded.add(key)
 original=basis_source[key]
 assert e['B']==original['B'] and e['index']==original['index'] and e['glue']==original['glue'] and e['twice_vectors']==original['twice_coordinates']
 assert e['fixed']==[e['twice_vectors'].index([2*int(i==j) for i in range(6)]) for j in range(6)]
 assert [l['extra_count'] for l in e['layers']]==[l['extra_count'] for l in rec['layers'] if l['extra_count']>=4]
 assert e['layers'][-1]['sets']==[]
 for l in e['layers']:
  rr=next(x for x in rec['layers'] if x['extra_count']==l['extra_count'])
  assert len(l['sets'])==rr['counts']['retained']
  assert hashlib.sha256(json.dumps(sorted(l['sets']),separators=(',',':')).encode()).hexdigest()==rr['sha256']
 if e['index']==1:charts[key]=e
assert loaded==expected and set(charts)==allowed

def orient(v):
 v=tuple(v)
 return v if next(x for x in v if x)>0 else tuple(-x for x in v)

def matmul(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def trans(A):return list(map(list,zip(*A)))
def compose(a,b):return tuple(a[i] for i in b)

def fixed_group(e):
 B=e['B'];vs=e['twice_vectors'];lookup={tuple(v):i for i,v in enumerate(vs)};n=len(vs);acts={}
 for p in permutations(range(6)):
  if any(bool(B[i][j])!=bool(B[p[i]][p[j]]) for i,j in combinations(range(6),2)):continue
  for signs in product((-1,1),repeat=6):
   flip=next((f for f in (-1,1) if all(signs[i]*signs[j]*B[p[i]][p[j]]==f*B[i][j] for i,j in combinations(range(6),2))),None)
   if flip is None:continue
   a=tuple(lookup[orient([signs[i]*v[p[i]] for i in range(6)])] for v in vs)
   U=[[int(r==p[j])*signs[j] for j in range(6)] for r in range(6)]
   assert matmul(trans(U),matmul(B,U))==[[flip*x for x in row] for row in B]
   acts[a]={'permutation':p,'signs':signs,'U':U,'flip':flip}
 ident=tuple(range(n));group={ident};generators=[]
 for a in acts:
  if a in group:continue
  generators.append(a);todo=list(group)
  while todo:
   b=todo.pop()
   for g in generators:
    h=compose(g,b)
    if h not in group:group.add(h);todo.append(h)
 assert group==set(acts)
 return [(a,acts[a]) for a in generators],len(acts)

owners={};nodes=[];fixed_reports=[]
for key,e in sorted(charts.items()):
 gen,order=fixed_group(e);fixed=set(e['fixed']);reps=[];count=0
 for l in e['layers']:
  size=l['extra_count']+6;states={tuple(sorted(fixed|set(q))) for q in l['sets']};unseen=set(states);owner={};edges=[]
  while unseen:
   q=min(unseen);index=len(nodes);nodes.append((key,size,q));reps.append(index);owner[q]=index;unseen.remove(q);todo=deque([q])
   while todo:
    u=todo.popleft()
    for gi,(a,_) in enumerate(gen):
     v=tuple(sorted(a[i] for i in u));assert v in states
     if v not in owner:
      owner[v]=index;unseen.remove(v);todo.append(v);edges.append((u,v,gi))
  owners[key,size]=owner;count+=len(states)
  with gzip.open(ROOT/f'fixed-map-{key[0]}-{key[1]}-{size}.json.gz','wt') as f:json.dump({'chart':key,'size':size,'generators':[data for _,data in gen],'orbit_edges':edges,'orbit_roots':[nodes[i][2] for i in reps if nodes[i][1]==size]},f,separators=(',',':'))
 fixed_reports.append({'chart':key,'states':count,'fixed_basis_group_order':order,'generator_count':len(gen),'orbits':len(reps)})
 print('fixed',key,'states',count,'orbits',len(reps),'seconds',time.perf_counter()-start,flush=True)

# Build a cache of every admissible single-column exchange, normalized to an atlas chart.
exchange={};p6=list(permutations(range(6)));normalcache={}
def normalize(G):
 signature=tuple(x for row in G for x in row)
 if signature in normalcache:return normalcache[signature]
 key=canon(G)
 if key not in charts:return None
 B=charts[key]['B']
 for p in p6:
  if any(bool(G[p[i]][p[j]])!=bool(B[i][j]) for i,j in combinations(range(6),2)):continue
  for flip in (-1,1):
   signs=[None]*6
   for root in range(6):
    if signs[root] is not None:continue
    signs[root]=1;todo=[root]
    while todo:
     i=todo.pop()
     for j in range(6):
      if B[i][j] and signs[j] is None:signs[j]=signs[i]*G[p[i]][p[j]]*flip*B[i][j];todo.append(j)
   if all(signs[i]*signs[j]*G[p[i]][p[j]]==flip*B[i][j] for i,j in combinations(range(6),2)):
    result=(key,p,signs,flip);normalcache[signature]=result;return result
 raise AssertionError('normalizer failed')

for key,e in charts.items():
 B=e['B'];vs=e['twice_vectors'];fixed=e['fixed'];lookup_fixed={j:i for i,j in enumerate(fixed)}
 for vj,v in enumerate(vs):
  if vj in fixed:continue
  b=[sum(B[i][j]*v[j] for j in range(6))//2 for i in range(6)]
  for i in range(6):
   if abs(v[i])!=2:continue
   G=[row[:] for row in B]
   for j in range(6):G[i][j]=G[j][i]=b[j] if j!=i else 0
   norm=normalize(G)
   if norm is None:continue
   target,p,signs,flip=norm;targetlookup={tuple(w):j for j,w in enumerate(charts[target]['twice_vectors'])}
   U=[[int(r==j) if j!=i else v[r]//2 for j in range(6)] for r in range(6)]
   U=[[U[r][p[j]]*signs[j] for j in range(6)] for r in range(6)]
   assert matmul(trans(U),matmul(B,U))==[[flip*x for x in row] for row in charts[target]['B']]
   action=[]
   for w in vs:
    new=[w[r]-v[r]*w[i]//v[i] if r!=i else 2*w[i]//v[i] for r in range(6)]
    new=orient([signs[j]*new[p[j]] for j in range(6)])
    action.append(targetlookup.get(new))
   exchange[key,vj,i]={'target':target,'action':action,'U':U,'flip':flip}
print('exchange cache',len(exchange),'seconds',time.perf_counter()-start,flush=True)

# All reference-list records are arbitrary certificate proposals; no old-cover completeness is assumed.
seeds=[]
large=json.loads((src/'canonical-full-cover-output.json').read_text())['charts']
for e in large:
 key=tuple(e['chart']);look={tuple(v):i for i,v in enumerate(charts[key]['twice_vectors'])}
 for l in e['layers']:
  for j,s in enumerate(l.get('equivalence',{}).get('representative_sets',[])):
   full=tuple(sorted(look[tuple(2*x for x in v)] for v in s['vectors']));oi=owners[key,len(full)].get(full)
   if oi is not None:seeds.append((oi,{'chart':key,'size':len(full),'representative':j}))
small=json.loads((src/'canonical-pair-exchange-output.json').read_text())['charts']
small691=next(e for e in json.loads((src/'canonical-small-charts-output.json').read_text())['charts'] if e['chart']==[691,0])
closed691={tuple(sorted(tuple(small691['vectors'][i]) for i in small691['fixed']+list(q))) for q in small691['all_basis_test']['kept_extra_quadruples']}
for e in small:
 key=tuple(e['chart'])
 if key not in [(659,0),(662,0),(691,0)]:continue
 look={tuple(v):i for i,v in enumerate(charts[key]['twice_vectors'])}
 for j,q in enumerate(e['selected_ten_refinement']['kept']):
  if key==(691,0):assert tuple(sorted(tuple(e['vectors'][i]) for i in e['fixed']+list(q))) in closed691
  full=tuple(sorted(look[tuple(2*x for x in e['vectors'][i])] for i in e['fixed']+list(q)));oi=owners[key,len(full)].get(full)
  if oi is not None:seeds.append((oi,{'chart':key,'size':len(full),'configuration':j}))
seen={};todo=deque()
for ni,label in seeds:
 if ni not in seen:seen[ni]={'seed':label};todo.append(ni)
links=[]
while todo:
 ni=todo.popleft();key,size,q=nodes[ni];e=charts[key]
 for vj in q:
  if vj in e['fixed']:continue
  for i in range(6):
   w=exchange.get((key,vj,i))
   if w is None:continue
   full=tuple(sorted(w['action'][j] for j in q));assert None not in full
   nj=owners[w['target'],size][full]
   if nj not in seen:
    seen[nj]={'parent':ni,'replacement_candidate':vj,'replacement_column':i,'target_full_set':full};todo.append(nj);links.append((ni,nj,vj,i))
print('reached',len(seen),'of',len(nodes),'seconds',time.perf_counter()-start,flush=True)
report={'status':'complete' if len(seen)==len(nodes) else 'unresolved','scope':'Exact integral mapping of uniform d1 configurations to fresh reference-list records. Metrics not checked here.','fixed_orbits':fixed_reports,'nodes':[{'chart':k,'size':s,'full_indices':q} for k,s,q in nodes],'reached':seen,'unresolved':[i for i in range(len(nodes)) if i not in seen],'exchange_cache_count':len(exchange),'seconds':time.perf_counter()-start,'seed_count':len(seeds)}
with gzip.open(ROOT/'transport-cover-results.json.gz','wt') as f:json.dump(report,f,separators=(',',':'))
with gzip.open(ROOT/'exchange-witnesses.json.gz','wt') as f:json.dump([{'chart':key,'candidate':v,'column':i,**e} for (key,v,i),e in exchange.items()],f,separators=(',',':'))
(ROOT/'transport-summary.json').write_text(json.dumps({k:v for k,v in report.items() if k not in ['nodes','reached']},indent=2)+'\n')

if report["status"]!="complete":raise RuntimeError("Unmapped uniform configurations remain")
