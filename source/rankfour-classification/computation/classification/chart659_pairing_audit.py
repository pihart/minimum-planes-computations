"""Fresh bounded incidence and integral-pairing audit of chart659 ten-sets."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import json
ROOT=Path(__file__).resolve().parent
source=json.loads((ROOT/'six-basis-output.json').read_text())['bases']
c=next(x for x in json.loads((ROOT/'canonical-pair-exchange-output.json').read_text())['charts'] if x['chart']==[659,0])
B=next(e['B'] for e in source if[e['graph_mask'],e['negative_mask']]==[659,0])
pairs=list(combinations(range(4),2))
J=[[0]*6 for _ in range(6)]
for i,j,s in [(0,5,1),(1,4,-1),(2,3,1)]:J[i][j]=J[j][i]=s
def pairing(x,B,y):return sum(x[i]*B[i][j]*y[j] for i in range(6) for j in range(6))
def gram(v,B):return [[pairing(x,B,y) for y in v] for x in v]
def degrees(M):return tuple(sorted(sum(z!=0 for z in row) for row in M))
verts=[[0]*4]+[[int(i==j) for i in range(4)] for j in range(4)]
A=[]
for i,j,k in combinations(range(5),3):
 u=[x-y for x,y in zip(verts[j],verts[i])];v=[x-y for x,y in zip(verts[k],verts[i])]
 A.append([u[a]*v[b]-u[b]*v[a] for a,b in pairs])
assert degrees(gram(A,J))==(3,)*10
# Duality x->Jx preserves J, so the A4* minimum configuration has same graph.
Ad=[[sum(J[i][j]*v[j] for j in range(6)) for i in range(6)] for v in A]
assert gram(A,J)==gram(Ad,J)
sets=[[c['vectors'][i] for i in c['fixed']+q] for q in c['selected_ten_refinement']['kept']]
assert len(sets)==64
assert all(S[:6]==[[int(i==j) for i in range(6)] for j in range(6)] for S in sets)
matrices=[gram(S,B) for S in sets]
assert all(degrees(M)!=(3,)*10 for M in matrices)

def signed_isomorphism(M,N):
 degM=[sum(x!=0 for x in row) for row in M];degN=[sum(x!=0 for x in row) for row in N]
 if sorted(degM)!=sorted(degN):return None
 mapping={};used=set()
 def signs_for_mapping():
  for flip in (1,-1):
   signs=[None]*10;ok=True
   for root in range(10):
    if signs[root] is not None:continue
    signs[root]=1;queue=[root]
    while queue:
     i=queue.pop()
     for j in range(10):
      if M[i][j]:
       want=flip*M[i][j]*N[mapping[i]][mapping[j]]*signs[i]
       if signs[j] is None:signs[j]=want;queue.append(j)
       elif signs[j]!=want:ok=False;break
     if not ok:break
    if not ok:break
   if ok:return {'permutation':[mapping[i] for i in range(10)],'signs':signs,'orientation':flip}
  return None
 def dfs():
  if len(mapping)==10:return signs_for_mapping()
  i=max((i for i in range(10) if i not in mapping),key=lambda i:(sum(M[i][j]!=0 for j in mapping),degM[i],-i))
  for k in range(10):
   if k in used or degM[i]!=degN[k] or any(bool(M[i][j])!=bool(N[k][l]) for j,l in mapping.items()):continue
   mapping[i]=k;used.add(k);res=dfs()
   if res is not None:return res
   del mapping[i];used.remove(k)
  return None
 return dfs()

def determinant(a):
 from fractions import Fraction as Q
 a=[list(map(Q,row)) for row in a];ans=Q(1)
 for i in range(6):
  j=next((j for j in range(i,6) if a[j][i]),None)
  if j is None:return 0
  if j!=i:a[i],a[j]=a[j],a[i];ans=-ans
  pivot=a[i][i];ans*=pivot
  for j in range(i+1,6):
   q=a[j][i]/pivot
   for k in range(i+1,6):a[j][k]-=q*a[i][k]
 return ans
classes=[]
for index,(S,M) in enumerate(zip(sets,matrices)):
 for cls in classes:
  rep=cls['representative'];T=sets[rep];iso=signed_isomorphism(M,matrices[rep])
  if iso is None:continue
  perm,sgn,flip=iso['permutation'],iso['signs'],iso['orientation']
  U=[[sgn[j]*T[perm[j]][i] for j in range(6)] for i in range(6)]
  assert abs(determinant(U))==1
  assert [[sum(U[k][i]*B[k][l]*U[l][j] for k in range(6) for l in range(6)) for j in range(6)] for i in range(6)]==[[flip*x for x in row] for row in B]
  for i in range(10):assert [sum(U[j][k]*S[i][k] for k in range(6)) for j in range(6)]==[sgn[i]*x for x in T[perm[i]]]
  cls['members'].append({'index':index,'integral_map':U,**iso});break
 else:classes.append({'representative':index,'degree_profile':degrees(M),'members':[{'index':index,'integral_map':[[int(i==j) for j in range(6)]for i in range(6)],'permutation':list(range(10)),'signs':[1]*10,'orientation':1}]})
report={'scope':'All64 chart659 full-ten candidates tested against necessary A4/A4* incidence invariant, and partitioned by exact integral B-isometry or B-anti-isometry. No metric realizability assertion.', 'A4_nonzero_wedge_degrees':[3]*10,'A4_or_dual_matches':0,'chart659_degree_profiles':[{'profile':k,'count':v} for k,v in sorted(Counter(degrees(M) for M in matrices).items())],'signed_pairing_classes':classes,'candidate_sets':sets}
(Path(__file__).resolve().parent/'chart659-pairing-audit-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('A4/dual matches0 of64; signed integral pairing classes',len(classes))
print('Class sizes',[(x['representative'],len(x['members']))for x in classes])
