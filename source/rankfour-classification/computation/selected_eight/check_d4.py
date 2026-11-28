"""Exact D4 grid identities, with the original census as regression.

The manuscript proves the matching-cover implication. This program checks its
finite root-list inputs and explicit witness; the older full subset census is
retained independently and the JSON output contract is unchanged.
"""
import sys
if not __debug__:
    raise RuntimeError("Run without -O: exact acceptance assertions are required")
from itertools import combinations, product
from fractions import Fraction
import json
from pathlib import Path

def rank(rows):
    a=[list(map(Fraction,r)) for r in rows]; k=0
    for j in range(len(a[0]) if a else 0):
        pivot=next((i for i in range(k,len(a)) if a[i][j]),None)
        if pivot is None: continue
        a[k],a[pivot]=a[pivot],a[k]; x=a[k][j]
        a[k]=[v/x for v in a[k]]
        for i in range(k+1,len(a)):
            x=a[i][j]
            if x: a[i]=[u-x*v for u,v in zip(a[i],a[k])]
        k+=1
        if k==len(a): break
    return k
pairs=list(combinations(range(4),2))
def wedge(u,v): return tuple(u[i]*v[j]-u[j]*v[i] for i,j in pairs)
def canon(p): return tuple(-x for x in p) if next(x for x in p if x)<0 else p

def pairing(p,q):
    return p[0]*q[5]+p[5]*q[0]-p[1]*q[4]-p[4]*q[1]+p[2]*q[3]+p[3]*q[2]
roots=[]
for i,j in pairs:
    for s,t in product((-1,1),repeat=2):
        u=[0]*4;u[i]=s;u[j]=t;roots.append(tuple(u))
planes=sorted({canon(wedge(u,v)) for u,v in combinations(roots,2) if abs(sum(x*y for x,y in zip(u,v)))==1})
assert len(planes)==16
assert all(sum(x*x for x in p)==3 and pairing(p,p)==0 for p in planes)
# The 4-by-4 grid is indexed by the lexicographic oriented root wedges above.
# Every one of its 120 distinct pairs has the claimed rook adjacency.
grid=((0,6,11,8),(7,1,15,12),(10,14,2,5),(9,13,4,3))
positions={grid[r][c]:(r,c) for r in range(4) for c in range(4)}
assert set(positions)==set(range(16))
for i,j in combinations(range(16),2):
    r,c=positions[i]; s,t=positions[j]
    assert bool(pairing(planes[i],planes[j])) == (r==s or c==t)
# Odd support rules out a signed three-term shortest-vector relation modulo 2.
assert all(sum(x!=0 for x in p)==3 and set(p)<= {-1,0,1}
           and sum(p)%2==1 for p in planes)
matching_triples={sum(1<<i for i in t) for t in combinations(range(16),3)
                  if len({positions[i][0] for i in t})==3
                  and len({positions[i][1] for i in t})==3}
assert len(matching_triples)==96
# The proof's covers: same-side pairs cover eight cells; mixed pairs cover seven.
vertex_covers=[]
for a,b in combinations(range(8),2):
    cells={grid[r][c] for r in range(4) for c in range(4)
           if r in (a,b) or c+4 in (a,b)}
    assert len(cells)==(8 if (a<4)==(b<4) else 7)
    vertex_covers.append(cells)
cover_eights={tuple(sorted(cells)) for cells in vertex_covers if len(cells)==8}
assert len(cover_eights)==12
# Preserve the displayed order: its first six rows have determinant -8.
seven=((0,0,0,1,-1,-1),(0,0,0,1,-1,1),(0,1,1,0,0,-1),
       (1,-1,0,-1,0,0),(1,0,-1,0,1,0),(1,0,1,0,1,0),(1,1,0,-1,0,0))
def determinant(rows):
    a=[list(map(Fraction,row)) for row in rows]; d=Fraction(1)
    for j in range(len(a)):
        pivot=next((i for i in range(j,len(a)) if a[i][j]),None)
        if pivot is None: return Fraction(0)
        if pivot!=j: a[j],a[pivot]=a[pivot],a[j]; d=-d
        v=a[j][j]; d*=v
        for i in range(j+1,len(a)):
            factor=a[i][j]/v
            a[i]=[x-factor*y for x,y in zip(a[i],a[j])]
    return d
seven_indices={planes.index(p) for p in seven}
assert seven_indices==set(grid[0])|{grid[r][1] for r in range(4)}
assert determinant(seven[:6])==-8
# Independent regression: enumerate triples and all eight/nine subsets without
# using the grid identity or matching-cover theorem to prune the search.
stars=[]
for t in combinations(range(16),3):
    if all(pairing(planes[i],planes[j])==0 for i,j in combinations(t,2)) and rank([planes[i] for i in t])==3:
        stars.append(sum(1<<i for i in t))
assert set(stars)==matching_triples
def starfree(t):
    mask=sum(1<<i for i in t)
    return not any(mask&s==s for s in stars)
free8=[t for t in combinations(range(16),8) if starfree(t)]
assert set(free8)==cover_eights
assert starfree(seven_indices)
rank8={str(r):sum(rank([planes[i] for i in t])==r for t in free8) for r in (4,5,6)}
free9=[t for t in combinations(range(16),9) if starfree(t)]
free7full=next((t for t in combinations(range(16),7) if starfree(t) and rank([planes[i] for i in t])==6),None)
assert free8 and all(rank([planes[i] for i in t])==5 for t in free8)
assert not free9
assert free7full is not None
out={'coordinate_order':pairs,'planes':planes,'star_triples':len(stars),'starfree_eight_count':len(free8),'starfree_eight_ranks':rank8,'starfree_eight_selections':free8,'starfree_nine_count':len(free9),'starfree_seven_full_rank_example':free7full,'scope':'D4 only; does not prove arbitrary-lattice classification'}
print(json.dumps(out,indent=2))
Path(__file__).with_name('d4-output.json').write_text(json.dumps(out,indent=2)+'\n')
