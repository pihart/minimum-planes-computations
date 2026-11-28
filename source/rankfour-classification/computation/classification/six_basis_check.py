"""Exact necessary pairing-basis census. Requires numpy only to propose certificates."""
from itertools import combinations,permutations,product
from collections import Counter
from pathlib import Path
import numpy as np,json
ROOT=Path(__file__).resolve().parent
# Numpy proposes separating matrices only. All exclusion inequalities are exact.
def determinant(a):
 a=[list(row) for row in a];sign=1;previous=1
 for k in range(len(a)-1):
  if a[k][k]==0:
   pivot=next((i for i in range(k+1,len(a)) if a[i][k]),None)
   if pivot is None:return 0
   a[k],a[pivot]=a[pivot],a[k];sign=-sign
  pivot=a[k][k]
  for i in range(k+1,len(a)):
   for j in range(k+1,len(a)):
    numerator=a[i][j]*pivot-a[i][k]*a[k][j]
    assert numerator%previous==0
    a[i][j]=numerator//previous
   a[i][k]=0
  previous=pivot
 return sign*a[-1][-1]
def mv(B,c):return tuple(sum(x*y for x,y in zip(row,c)) for row in B)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def binary_coordinates(c,glue):
 if glue is None:return tuple((x//2)%2 for x in c)
 pivot=glue.index(1)
 return tuple((c[pivot] if i==pivot else (c[i]-c[pivot]*glue[i])//2)%2 for i in range(6))
def lifts(vs):
 return any(all(sum(sign*v[k] for sign,v in zip(signs,vs))==0 for k in range(6)) for signs in product((-1,1),repeat=len(vs)))
pairs=list(combinations(range(6),2));perms=list(permutations(range(6)));pairidx={p:i for i,p in enumerate(pairs)}
actions=[[pairidx[tuple(sorted((p[i],p[j])))] for i,j in pairs] for p in perms]
def transform(mask,act):
 return sum(1<<act[i] for i in range(15) if mask>>i&1)
unseen=set(range(1<<15));graphs=[]
while unseen:
 mask=min(unseen);orbit={transform(mask,a) for a in actions};unseen.difference_update(orbit)
 if all(any(mask>>k&1 for k,(i,j) in enumerate(pairs) if v in (i,j)) for v in range(6)):
  graphs.append((mask,[a for a in actions if transform(mask,a)==mask]))
print('graphs without isolated vertices',len(graphs),flush=True)
counts=Counter();out=[]
for mask,autos in graphs:
 edges=[i for i in range(15) if mask>>i&1];tree=[];seen=set();roots=[]
 for root in range(6):
  if root in seen:continue
  roots.append(root);seen.add(root)
  while True:
   found=False
   for k in edges:
    i,j=pairs[k]
    if (i in seen)!=(j in seen):
     if j in seen:i,j=j,i
     seen.add(j);tree.append((k,i,j));found=True;break
   if not found:break
 free=[k for k in edges if k not in [x[0] for x in tree]]
 def normalize(signs):
  vertex=[0]*6
  for k,i,j in tree:vertex[j]=vertex[i]^((signs>>k)&1)
  return sum(1<<k for k in edges if ((signs>>k)&1)^vertex[pairs[k][0]]^vertex[pairs[k][1]])
 done=set()
 for bits in range(1<<len(free)):
  signs=sum(1<<k for n,k in enumerate(free) if bits>>n&1)
  if signs in done:continue
  orbit={normalize(transform(signs,a)^flip) for a in autos for flip in (0,mask)}
  done.update(orbit);counts['signed_switching_classes']+=1
  B=[[0]*6 for _ in range(6)]
  for k in edges:
   i,j=pairs[k];B[i][j]=B[j][i]=-1 if signs>>k&1 else 1
  det=determinant(B)
  if det not in (-1,-4):continue
  counts['det_minus_one_or_four']+=1
  entry={'graph_mask':mask,'negative_mask':signs,'det':det,'B':B}
  eig,Q=np.linalg.eigh(np.array(B,dtype=float))
  if sum(abs(eig))>9+1e-8:
   # Integer symmetric R with ||R||op <= scale and tr(RB)>9 scale.
   R=np.rint((Q@np.diag(np.sign(eig))@Q.T)*1000000).astype(int).tolist()
   assert R==[list(x) for x in zip(*R)]
   scale=1000100
   square=[[sum(R[i][k]*R[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
   row_bound=max(sum(abs(x) for x in row) for row in square)
   trace=sum(R[i][j]*B[j][i] for i in range(6) for j in range(6))
   assert row_bound<=scale*scale and trace>9*scale
   entry.update(status='excluded_exact_trace_certificate',certificate={'R':R,'scale':scale,'square_row_bound':row_bound,'trace_RB':trace})
   counts['excluded_exact_trace_certificate']+=1
  else:
   d=1 if det==-1 else 2
   glues=[None] if d==1 else [list(s) for s in product((0,1),repeat=6) if sum(s)>=5 and all(x%2==0 for x in mv(B,s)) and dot(s,mv(B,s))%8==0]
   assert len(glues)<=1
   if not glues:
    entry.update(status='excluded_no_long_even_glue')
    counts['excluded_no_long_even_glue']+=1
   else:
    glue=glues[0];vectors=[]
    families=[product((-2,0,2),repeat=6)]
    if glue is not None:families.append(product(*[(-1,1) if x else (-2,0,2) for x in glue]))
    fixed=[tuple(2 if i==j else 0 for i in range(6)) for j in range(6)]
    fixedmods=[binary_coordinates(c,glue) for c in fixed]
    raw=0
    for family in families:
     for c in family:
      if not any(c) or next(x for x in c if x)<0:continue
      b=mv(B,c)
      if dot(c,b) or max(abs(x) for x in b)>2:continue
      raw+=1;mod=binary_coordinates(c,glue)
      if not any(mod):continue
      if c not in fixed and mod in fixedmods:continue
      if c not in fixed:
       valid=True
       for size in (2,3):
        for ids in combinations(range(6),size):
         if all((mod[k]+sum(fixedmods[i][k] for i in ids))%2==0 for k in range(6)) and not lifts([c]+[fixed[i] for i in ids]):
          valid=False;break
        if not valid:break
       if not valid:continue
      vectors.append(c)
    assert all(c in vectors for c in fixed)
    entry.update(status='candidate_basis',index=d,glue=glue,raw_candidate_count=raw,twice_coordinates=vectors)
    counts['candidate_bases']+=1
  out.append(entry)
report={'scope':'Exact necessary six-basis census and candidate coverage, NOT full metric classification. Numerical eigendecomposition only proposes exact trace certificates.','graph_count_no_isolated_vertices':len(graphs),'counts':dict(counts),'bases':out}
(ROOT/'six-basis-output.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'counts':dict(counts),'candidate_size_histogram':dict(sorted(Counter(len(e['twice_coordinates']) for e in out if e['status']=='candidate_basis').items()))},indent=2))
