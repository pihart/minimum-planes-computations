from itertools import combinations, permutations, product
from collections import Counter
from pathlib import Path
import json
import argparse
import importlib.util
if not __debug__: raise RuntimeError("Exact classification requires assertions enabled")
parser=argparse.ArgumentParser()
parser.add_argument("--masks", required=True, type=Path)
parser.add_argument("--output", required=True, type=Path)
args=parser.parse_args()
edges=list(combinations(range(5),2)); triples=list(combinations(range(5),3))
rows=[]
for T in triples:
 for s,t in product((-1,1),repeat=2):
  rows.append(dict(zip(combinations(T,2),(1,s,t))))
def key(r):
 a=r[min(r)]
 return tuple(sorted((e,c*a) for e,c in r.items()))
lookup={key(r):i for i,r in enumerate(rows)}
group=[]
for p in permutations(range(5)):
 for tail in product((-1,1),repeat=4):
  signs=(1,*tail); images=[]
  for row in rows:
   r={}
   for (i,j),a in row.items():
    u,v=p[i],p[j]
    r[min(u,v),max(u,v)]=a*signs[i]*signs[j]*(1 if u<v else -1)
   images.append(lookup[key(r)])
  group.append(tuple(images))
assert len(set(group))==1920
tokens=args.masks.read_text().split()
if any(not t.isdigit() for t in tokens): raise ValueError('Malformed mask')
raw=list(map(int,tokens));allsets=set(raw)
if len(raw)!=21312 or len(allsets)!=len(raw): raise ValueError('Incomplete or duplicated equality enumeration')
if any(m<=0 or m>=1<<40 or bin(m).count('1')!=10 for m in raw): raise ValueError('Invalid ten-row mask')
todo=allsets.copy()
fixed=[0]*len(group); orbits=[]
while todo:
 m=min(todo); ids=[i for i in range(40) if m>>i&1]
 orbit={sum(1<<p[i] for i in ids) for p in group}
 assert orbit<=todo
 todo-=orbit
 stab=[j for j,p in enumerate(group) if {p[i] for i in ids}==set(ids)]
 assert len(stab)*len(orbit)==1920
 supports=Counter(i//4 for i in ids)
 seed=[v+1 for v in range(5) if sum(count for idx,count in supports.items() if v not in triples[idx])==6]
 orbits.append(dict(rows=ids,size=len(orbit),stabilizer=len(stab),omitted_seed_coordinates=seed,support_multiplicities=sorted(supports.values(),reverse=True)))
args.output.write_text(json.dumps(orbits,indent=2)+'\n')
print('total',len(allsets),'orbits',len(orbits),'orbit size histogram',Counter(o['size'] for o in orbits),'seed count histogram',Counter(len(o['omitted_seed_coordinates']) for o in orbits))
print('by type',Counter((tuple(o['support_multiplicities']),len(o['omitted_seed_coordinates'])) for o in orbits))
for i,o in enumerate(orbits):print(i+1,o['size'],o['stabilizer'],o['omitted_seed_coordinates'],o['rows'])
# Seed centred at coordinate 4, then append the two opposite-signed
# edge choices on 12 and 34 using x(a,b,5;-1,1) and x(a,b,5;1,1).
example=[]
for i,j in combinations(range(3),2):
 for sign in (-1,1):
  example.append(lookup[key({(i,j):sign,(i,3):1,(j,3):1})])
for i,j in ((0,1),(2,3)):
 for s in (-1,1):
  example.append(lookup[key({(i,j):-s,(i,4):1,(j,4):s})])
canonical=min(sum(1<<p[i] for i in example) for p in group)
assert canonical in allsets
which=next(i+1 for i,o in enumerate(orbits) if canonical==sum(1<<j for j in o['rows']))
print('displayed construction orbit',which,'rows',sorted(example))
seed_types=set()
for record in orbits:
 for v in record['omitted_seed_coordinates']:
  selected=[i for i in record['rows'] if v-1 not in triples[i//4]]
  seed_types.add(min(tuple(sorted(p[i] for i in selected)) for p in group))
assert seed_types=={(0,1,4,5,14,15)}
print('canonical six-row seed', sorted(seed_types))

assert len(orbits)==18 and Counter(o['size'] for o in orbits)=={1920:5,960:12,192:1}
assert Counter(len(o['omitted_seed_coordinates']) for o in orbits)=={0:15,1:3}
spec=importlib.util.spec_from_file_location('d5_verify',Path(__file__).resolve().parent/'witness.py')
witness=importlib.util.module_from_spec(spec);spec.loader.exec_module(witness)
for o in orbits:
 assert abs(witness.determinant([witness.ROWS[i] for i in o['rows']]))==64
print('independent cofactor checks of all18 representatives passed')
assert sum(o['size'] for o in orbits if o['omitted_seed_coordinates'])==3840
assert sum(o['size'] for o in orbits if not o['omitted_seed_coordinates'])==17472
assert which==4 and orbits[which-1]['size']==960
pentagon=orbits[-1]
assert pentagon['size']==192 and not pentagon['omitted_seed_coordinates']
supports={tuple(triples[i//4]) for i in pentagon['rows']}
assert len(supports)==5
assert all(n==2 for n in Counter(triples[i//4] for i in pentagon['rows']).values())
complements={tuple(v for v in range(5) if v not in T) for T in supports}
cycle=(0,3,2,1,4,0)
assert complements=={tuple(sorted((cycle[i],cycle[i+1]))) for i in range(5)}
print('seeded3840 unseeded17472; displayed extension orbit4 size960; pentagon orbit18 size192')

for o in orbits:
 for omitted in o['omitted_seed_coordinates']:
  seed_rows=[i for i in o['rows'] if omitted-1 not in triples[i//4]]
  cols=[j for j,e in enumerate(edges) if omitted-1 not in e]
  assert abs(witness.determinant([[witness.ROWS[i][j] for j in cols] for i in seed_rows]))==16
print('all three six-row seeds have ambient determinant16 and exterior index2')
