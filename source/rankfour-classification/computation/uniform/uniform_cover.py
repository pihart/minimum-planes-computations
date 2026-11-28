#!/usr/bin/env python3
"""Uniform hereditary full-set cover. No least-key restriction or chart-specific vector rule.
Inputs are fresh source-generated globally admissible charts. Uses only stdlib.
This exploration enumerates configurations; it does not certify their metrics.
"""
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
import json,time,hashlib,gzip,argparse
if not __debug__: raise RuntimeError('Do not use -O: exact checks require assertions')
ROOT=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--max-seconds',type=float,default=300);ap.add_argument('--charts',nargs='*',type=int);ap.add_argument('--include-d4-forcing',action='store_true');ap.add_argument('--output',default='run24');args=ap.parse_args();OUT=ROOT/args.output;OUT.mkdir(exist_ok=False)
start=time.perf_counter();src=ROOT/'source'
ns={'__file__':str(src/'canonical_basis_check.py')};code=(src/'canonical_basis_check.py').read_text();exec(code[:code.index('reports=[]')],ns)
canon=ns['canon'];allcharts=ns['src'];allow1=set(ns['remaining'])- (set() if args.include_d4_forcing else {(759,0),(5919,256)});allow2={(5905,256)}
assert len(allow1)==(26 if args.include_d4_forcing else 24)

def det(a):
 if not a:return 1
 a=[list(row) for row in a];prev=1;sgn=1
 for k in range(len(a)-1):
  if not a[k][k]:
   p=next((i for i in range(k+1,len(a)) if a[i][k]),None)
   if p is None:return 0
   a[k],a[p]=a[p],a[k];sgn=-sgn
  pivot=a[k][k]
  for i in range(k+1,len(a)):
   for j in range(k+1,len(a)):
    x=a[i][j]*pivot-a[i][k]*a[k][j];assert x%prev==0;a[i][j]=x//prev
   a[i][k]=0
  prev=pivot
 return sgn*a[-1][-1]

def one(e):
 started=time.perf_counter();B=e['B'];d=e['index'];key=(e['graph_mask'],e['negative_mask']);vs=[tuple(v) for v in e['twice_coordinates']]
 fixed=tuple(vs.index(tuple(2*int(i==j) for i in range(6))) for j in range(6));pos={v:i for i,v in enumerate(fixed)};extras=tuple(i for i in range(len(vs)) if i not in fixed)
 pair=[[sum(u[i]*B[i][j]*v[j] for i in range(6) for j in range(6))//4 for v in vs] for u in vs]
 assert all(sum(u[i]*B[i][j]*v[j] for i in range(6) for j in range(6))%4==0 for u in vs for v in vs)
 def rank3(ids):
  u,v,w=[vs[i] for i in ids]
  rs=next(((r,s) for r,s in combinations(range(6),2) if u[r]*v[s]!=u[s]*v[r]),None)
  if rs is None:return False
  r,s=rs
  return any(det([[z[r],z[s],z[k]] for z in (u,v,w)]) for k in range(6))
 stars={ids for ids in combinations(range(len(vs)),3) if all(pair[i][j]==0 for i,j in combinations(ids,2)) and rank3(ids)}
 basis_cache={};star_cache={};reasons=Counter()
 def basis_ok(ids):
  ids=tuple(sorted(ids))
  if ids in basis_cache:return basis_cache[ids]
  used={pos[i] for i in ids if i in pos};new=[i for i in ids if i not in pos];rows=[i for i in range(6) if i not in used]
  num=abs(det([[vs[i][r] for i in new] for r in rows]))*d
  den=2**len(new);assert num%den==0
  idx=num//den
  if not idx:ok=True
  elif idx>d:ok=False;reasons['excess_index']+=1
  else:
   kk=canon([[pair[i][j] for j in ids] for i in ids]);ok=kk in (allow1 if idx==1 else allow2)
   if not ok:reasons['global_chart']+=1
  basis_cache[ids]=ok;return ok
 def starfree8(ids):
  ids=tuple(sorted(ids))
  if ids not in star_cache:star_cache[ids]=not any(t in stars for t in combinations(ids,3))
  return star_cache[ids]
 prev={()};layers=[];full=[];status='complete'
 for k in range(1,len(extras)+1):
  kept=set();cnt=Counter()
  if k==1:candidates=((i,) for i in extras)
  else:
   groups=defaultdict(list)
   for q in sorted(prev):groups[q[:-1]].append(q[-1])
   candidates=(p+(a,b) for p,lasts in groups.items() for a,b in combinations(lasts,2))
  for q in candidates:
   cnt['joins']+=1
   if cnt['joins']%4096==0 and time.perf_counter()-start>args.max_seconds:status='resource_limit';break
   if k>1 and not all(tuple(t) in prev for t in combinations(q,k-1)):continue
   cnt['hereditary_pass']+=1
   if k<=2 and any(abs(pair[i][j])>1 for i,j in combinations(fixed+q,2)):cnt['pair']+=1;continue
   if k<=6 and not all(basis_ok(q+f) for f in combinations(fixed,6-k)):cnt['basis']+=1;continue
   if 2<=k<=8 and any(starfree8(q+f) for f in combinations(fixed,8-k)):cnt['starfree8']+=1;continue
   kept.add(q)
  cnt['retained']=len(kept);layers.append({'extra_count':k,'counts':dict(cnt),'complete':status=='complete','sha256':hashlib.sha256(json.dumps(sorted(kept),separators=(',',':')).encode()).hexdigest()})
  print('chart',key,'layer',k,dict(cnt),'seconds',time.perf_counter()-started,flush=True)
  if k>=4:full.append({'extra_count':k,'sets':sorted(kept)})
  if status!='complete' or not kept:break
  prev=kept
 name=f'chart-{key[0]}-{key[1]}.json.gz'
 with gzip.open(OUT/name,'wt') as f:json.dump({'chart':key,'B':B,'index':d,'glue':e['glue'],'twice_vectors':vs,'fixed':fixed,'layers':full,'status':status},f,separators=(',',':'))
 return {'chart':key,'index':d,'candidate_count':len(vs),'status':status,'layers':layers,'basis_cache':len(basis_cache),'star_cache':len(star_cache),'basis_reasons':dict(reasons),'seconds':time.perf_counter()-started,'data_file':name}

charts=[e for e in allcharts if (e['graph_mask'],e['negative_mask']) in allow1|allow2]
all_requested_keys=[(e['graph_mask'],e['negative_mask']) for e in charts]
if args.charts:charts=[e for e in charts if e['graph_mask'] in args.charts]
report={'scope':'No least-key or chart-specific direction restrictions; global exclusions retained. Configuration enumeration only, not metric classification.','globally_allowed_index_one':sorted(allow1),'globally_allowed_index_two':sorted(allow2),'charts':[],'status':'running','selected_charts':[(e['graph_mask'],e['negative_mask']) for e in charts],'omitted_charts':[k for k in all_requested_keys if k not in [(e['graph_mask'],e['negative_mask']) for e in charts]]}
for e in charts:
 report['charts'].append(one(e));report['seconds']=time.perf_counter()-start
 (OUT/'uniform-cover-results.json').write_text(json.dumps(report,indent=2)+'\n')
 if report['charts'][-1]['status']!='complete':report['status']='resource_limit';break
else:report['status']='complete'
report['seconds']=time.perf_counter()-start;(OUT/'uniform-cover-results.json').write_text(json.dumps(report,indent=2)+'\n')
print('FINAL',report['status'],report['seconds'],flush=True)
