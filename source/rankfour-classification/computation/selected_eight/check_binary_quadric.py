from itertools import combinations
from functools import reduce
from collections import Counter

P = [x for x in range(1, 64)
     if sum(((x >> i) & 1) * ((x >> (5-i)) & 1)
            for i in range(3)) % 2 == 0]
def b(x, y):
    return sum(((x >> i) & 1) * ((y >> (5-i)) & 1)
               for i in range(6)) % 2
bad = {}
for i, j in combinations(range(35), 2):
    bad[i, j] = sum(1 << k for k in range(j+1, 35)
        if not b(P[i],P[j]) and not b(P[i],P[k])
        and not b(P[j],P[k]) and P[i] ^ P[j] ^ P[k])
fam = []
def visit(S, avail):
    if len(S) == 8:
        fam.append(tuple(P[i] for i in S)); return
    if avail.bit_count() < 8-len(S): return
    while avail:
        q = avail & -avail
        avail -= q
        j = q.bit_length()-1
        nxt = avail
        for i in S: nxt &= ~bad[i,j]
        visit(S+[j], nxt)
visit([], (1 << 35)-1)
print('isotropic', len(P), 'families', len(fam))
pairs = list(combinations(range(4), 2))
def wedge(a, c):
    return sum(((((a>>i)&1)*((c>>j)&1)) ^
                (((a>>j)&1)*((c>>i)&1))) << k
               for k,(i,j) in enumerate(pairs))
def trans(x, i, j):
    cols = [1 << k for k in range(4)]
    cols[j] ^= 1 << i
    w = [wedge(cols[a], cols[c]) for a,c in pairs]
    return reduce(int.__xor__, (w[k] for k in range(6) if x>>k&1), 0)
perms = [{x:trans(x,i,j) for x in P}
         for i in range(4) for j in range(4) if i != j]
all_fam = set(fam)
remaining = set(fam)
orbits = []
while remaining:
    rep = min(remaining)
    orb, todo = {rep}, [rep]
    while todo:
        s = todo.pop()
        for p in perms:
            t = tuple(sorted(p[x] for x in s))
            if t not in orb:
                orb.add(t); todo.append(t)
    assert orb <= all_fam
    assert orb <= remaining
    remaining -= orb
    orbits.append(orb)
    print('orbit', len(orb), 'representative', rep)
print('orbit sizes', sorted(Counter(map(len,orbits)).items()))
assert len(P) == 35 and len(fam) == 282100
assert len(orbits) == 36 and sum(map(len,orbits)) == len(fam)