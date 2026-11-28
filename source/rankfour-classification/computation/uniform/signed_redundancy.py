"""Necessary signed wedge-pairing scan; exact arithmetic, standard library only.
No sufficiency or integral-lift conclusion is inferred from survival.
"""
from pathlib import Path
from itertools import combinations, product
from functools import reduce
from fractions import Fraction
from collections import Counter
import ast, json, re, time

if not __debug__: raise RuntimeError('Assertions required')
ROOT = Path(__file__).resolve().parent

def binary_pair(x, y):
    return sum(((x >> i) & 1) * ((y >> (5-i)) & 1) for i in range(6)) % 2

def forest_edges(edges, n):
    parent = list(range(n))
    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i
    forest = []
    for i,j in edges:
        a,b = root(i),root(j)
        if a != b:
            parent[a] = b
            forest.append((i,j))
    return forest

def binary_relations(points):
    return [c for n in range(3,9) for c in combinations(range(len(points)),n)
            if reduce(int.__xor__, (points[i] for i in c), 0) == 0]

def relation_signs(B, support):
    # Global sign does not affect the equation, so fix its first coefficient.
    for tail in product((-1,1),repeat=len(support)-1):
        signs = (1,)+tail
        if all(sum(B[j][i]*s for i,s in zip(support,signs)) == 0
               for j in range(len(B))):
            return signs
    return None

def congruences_pass(B, supports):
    return all(sum(B[i][j] for i,j in combinations(c,2)) % 4 == 0
               for c in supports)

def energy_pass(B, circuits):
    for c in circuits:
        k = len(c)
        total = 0
        can_vanish = False
        for tail in product((-1,1),repeat=k-1):
            signs = (1,)+tail
            numerator = sum(signs[i]*signs[j]*B[c[i]][c[j]]
                            for i,j in combinations(range(k),2))
            assert numerator % 4 == 0
            q = numerator//4
            total += max(3,4*abs(q))
            can_vanish |= q == 0
        # At most one of the 2^(k-1) half-sums vanishes for a minimal
        # binary circuit, since two zeros would yield a proper subrelation.
        if 4*(total-3*can_vanish) > 3*k*2**(k-1):
            return False
    return True

def inertia(B):
    """Exact symmetric congruence elimination, returning (positive,negative,zero)."""
    A = [[Fraction(x) for x in row] for row in B]
    positive = negative = 0
    while A:
        n = len(A)
        pivot = next((i for i in range(n) if A[i][i]),None)
        if pivot is not None:
            order = [pivot]+[i for i in range(n) if i != pivot]
            A = [[A[i][j] for j in order] for i in order]
            d = A[0][0]
            positive += d > 0
            negative += d < 0
            A = [[A[i][j]-A[i][0]*A[0][j]/d for j in range(1,n)]
                 for i in range(1,n)]
        else:
            pair = next(((i,j) for i,j in combinations(range(n),2) if A[i][j]),None)
            if pair is None:
                return positive,negative,n
            i,j = pair
            order = [i,j]+[k for k in range(n) if k not in pair]
            A = [[A[i][j] for j in order] for i in order]
            d = A[0][1]
            positive += 1
            negative += 1
            A = [[A[i][j]-(A[i][0]*A[1][j]+A[i][1]*A[0][j])/d
                  for j in range(2,n)] for i in range(2,n)]
    return positive,negative,0

def main():
    started = time.monotonic()
    text = (ROOT/'binary-output.txt').read_text()
    reps = [ast.literal_eval(s) for s in re.findall(r'representative (\([^\n]+\))',text)]
    assert len(reps) == 36
    output = {'scope':'Necessary conditions only, conditional on the binary reduction and signed relation lemmas.',
              'method':'Spanning-forest gauge; all codeword q congruences; minimal-circuit energy; signed support3/4 kernel relations; exact inertia.',
              'orbits':[]}
    for number,points in enumerate(reps,1):
        edges = [(i,j) for i,j in combinations(range(8),2) if binary_pair(points[i],points[j])]
        forest = forest_edges(edges,8)
        free = [e for e in edges if e not in forest]
        all_relations = binary_relations(points)
        relations = [c for c in all_relations if len(c) <= 4]
        circuits = [c for c in all_relations
                    if not any(set(d) < set(c) for d in all_relations)]
        survivors = []
        relation_pass = congruence_pass = energy_count = 0
        inertias = Counter()
        for signs in product((-1,1),repeat=len(free)):
            B = [[0]*8 for _ in range(8)]
            for i,j in forest:
                B[i][j] = B[j][i] = 1
            for (i,j),s in zip(free,signs):
                B[i][j] = B[j][i] = s
            if not congruences_pass(B,all_relations):
                continue
            congruence_pass += 1
            assert energy_pass(B,circuits), "Energy test is not redundant"
            energy_count += 1
            witnesses = []
            for support in relations:
                r = relation_signs(B,support)
                if r is None:
                    break
                witnesses.append({'support':support,'signs':r})
            else:
                relation_pass += 1
                signature = inertia(B)
                inertias[str(signature)] += 1
                if signature[0] <= 3 and signature[1] <= 3:
                    survivors.append({'matrix':B,'inertia':signature,'relation_witnesses':witnesses})
        item = {'orbit':number,'binary_representative':points,'edge_count':len(edges),
                'forest_edges':forest,'free_edges':free,'assignments':2**len(free),
                'all_binary_relation_supports':all_relations,'minimal_circuits':circuits,
                'small_relation_supports':relations,'congruence_pass':congruence_pass,
                'energy_pass':energy_count,'relation_pass':relation_pass,
                'inertia_histogram_after_relations':dict(inertias),'survivor_count':len(survivors),
                'survivors':survivors}
        output['orbits'].append(item)
        print(number, 'assignments',item['assignments'],'congruence_pass',congruence_pass,
              'energy_pass',energy_count,'relation_pass',relation_pass,
              'survivors',len(survivors),flush=True)
    output['totals'] = {key:sum(o[key] for o in output['orbits'])
                        for key in ('assignments','congruence_pass','energy_pass','relation_pass','survivor_count')}
    output['elapsed_seconds'] = time.monotonic()-started
    (ROOT/'signed-output.json').write_text(json.dumps(output,indent=2)+'\n')
    print('TOTAL',output['totals'],'seconds',output['elapsed_seconds'],flush=True)

if __name__ == '__main__':
    main()
