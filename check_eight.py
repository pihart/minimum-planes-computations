"""Reproduce Algorithm A.1, its quartet tests and the two D4 grid ranks."""
from collections import Counter
from functools import reduce
from itertools import combinations, product
from operator import xor
import json

import sympy as sp


def wedge(a,b):
    return sum(((((a>>i)&1)*((b>>j)&1)) ^ (((a>>j)&1)*((b>>i)&1))) << k
               for k,(i,j) in enumerate(combinations(range(4),2)))


def residual_orbits():
    lines = sorted({tuple(sorted((a,b,a^b))) for a,b in combinations(range(1,16),2)})
    coords = [wedge(a,b) for a,b,_ in lines]
    assert len(set(coords)) == 35
    crosses = {(i,j): set(lines[i]).isdisjoint(lines[j]) for i,j in combinations(range(35),2)}
    bad3 = {(i,j,k) for i,j,k in combinations(range(35),3)
            if coords[i]^coords[j]^coords[k] and not any(crosses[e] for e in combinations((i,j,k),2))}
    cliques = {s for s in combinations(range(35),4) if all(crosses[e] for e in combinations(s,2))}
    extensions = {}
    for forbidden in bad3 | cliques:
        prefix = forbidden[:-1]
        extensions[prefix] = extensions.get(prefix,0) | (1<<forbidden[-1])
    families = set()
    def extend(rows,available):
        if len(rows)==8:
            families.add(tuple(sorted(coords[i] for i in rows)))
            return
        while available.bit_count() >= 8-len(rows):
            bit = available & -available
            available ^= bit
            j = bit.bit_length()-1
            possible = available
            for k in (1,2):
                for prefix in combinations(rows,k):
                    possible &= ~extensions.get((*prefix,j),0)
            extend((*rows,j),possible)
    extend((),(1<<35)-1)
    changes = (lambda a: ((a<<1)&15)|(a>>3),lambda a: a^((a&1)<<1))
    maps = [{coords[i]:wedge(g(a),g(b)) for i,(a,b,_) in enumerate(lines)} for g in changes]
    orbits = {}
    while families:
        rep = min(families)
        pending = [rep]
        families.remove(rep)
        count = 1
        while pending:
            row = pending.pop()
            for m in maps:
                image = tuple(sorted(m[i] for i in row))
                if image in families:
                    families.remove(image)
                    pending.append(image)
                    count += 1
        orbits[rep] = count
    return orbits


def pairing(x, y):
    return sum(((x >> i) & 1) * ((y >> (5-i)) & 1) for i in range(6)) % 2


def forest(edges):
    components = [{i} for i in range(8)]
    tree = []
    for i, j in edges:
        left = next(c for c in components if i in c)
        right = next(c for c in components if j in c)
        if left != right:
            left.update(right)
            components.remove(right)
            tree.append((i, j))
    return tree


def signed_relation(matrix, support):
    for tail in product((-1, 1), repeat=len(support)-1):
        signs = (1, *tail)
        if all(sum(row[i]*s for i, s in zip(support, signs)) == 0 for row in matrix):
            return True
    return False



def check():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    orbits = residual_orbits()
    assert list(orbits.values()) == [5040,5040,2520,10080,5040]
    census = []
    for number, (points, size) in enumerate(sorted(orbits.items()),1):
        edges = [e for e in combinations(range(8), 2) if pairing(*(points[i] for i in e))]
        if any(all(e in edges for e in combinations(s, 2)) for s in combinations(range(8), 4)):
            raise AssertionError("Unexpected transverse quartet")
        tree = forest(edges)
        free = [e for e in edges if e not in tree]
        relations = [s for k in (3, 4) for s in combinations(range(8), k)
                     if reduce(xor, (points[i] for i in s)) == 0]
        retained = []
        for signs in product((-1, 1), repeat=len(free)):
            matrix = [[0]*8 for _ in range(8)]
            for (i, j), sign in zip(tree + free, (1,)*len(tree) + signs):
                matrix[i][j] = matrix[j][i] = sign
            if not all(signed_relation(matrix, s) for s in relations):
                continue
            record = {"free_signs": list(signs)}
            retained.append(record)
            if number in (1, 4):
                s = (1, 3, 5, 7) if number == 1 else (2, 4, 5, 7)
                record["quartet"] = s
                assert list(sp.Matrix(matrix).extract(s, s).charpoly().all_coeffs()) == [1, 0, -5, 0, 4]
            elif number in (2, 3):
                record["pairing_in_lemma_A3"] = number - 1
                # Reconstruct the two matrices of Lemma A.3
                # and test orientation switches, with the paper's row ordering.
                if number == 2:
                    a,b,c,d,e = sp.eye(5).columnspace()
                    rows = [a,b,b-a,c,a+c,d,e,d+e]
                    form = sp.zeros(5)
                    for i,j,sgn in [(0,4,1),(1,2,1),(1,3,1),(2,3,-1)]:
                        form[i,j] = form[j,i] = sgn
                else:
                    a,b,c,d = sp.eye(4).columnspace()
                    rows = [a,b,b-a,-c,a-c,d,d-b,d-c]
                    form = sp.zeros(4)
                    form[0,3] = form[3,0] = 1
                    form[1,2] = form[2,1] = -1
                X = sp.Matrix.hstack(*rows)
                target = X.T * form * X
                assert any(all(matrix[i][j] == volume * flips[i]*flips[j]*target[i,j]
                               for i,j in combinations(range(8),2))
                           for volume in (-1,1) for rest in product((-1,1),repeat=7)
                           for flips in [(1,*rest)])
        census.append(dict(representative=points, orbit_size=size, forest=tree,
                           free_edges=free, assignments=2**len(free), retained=retained))
    assert [(r['assignments'],len(r['retained'])) for r in census] == [(256,2),(128,2),(128,2),(128,2),(128,0)]
    x = sp.Symbol('x')
    polys = Counter()
    for signs in product((-1,1), repeat=3):
        C = sp.ones(4)-sp.eye(4)
        for (i,j),sgn in zip(combinations((1,2,3),2),signs):
            C[i,j] = C[j,i] = sgn
        polys[sp.factor(C.charpoly(x).as_expr())] += 1
    assert polys == {(x-3)*(x+1)**3:1,(x+3)*(x-1)**3:1,(x-1)*(x+1)*(x**2-5):6}
    triangles = []
    edges = list(combinations(range(4),2))
    for triple in combinations(range(4),3):
        for a,b in product((-1,1),repeat=2):
            coeff = dict(zip(combinations(triple,2), (1,a,b)))
            triangles.append([coeff.get(e,0) for e in edges])
    rows = sp.Matrix(sorted(triangles))
    eight = rows[[0,6,11,8,7,1,15,12],:]
    seven = rows[[0,6,11,8,1,14,13],:]
    assert eight.rank() == 5 and seven.rank() == 6
    normal = [0,-1,1,1,1,0]
    minor = eight.extract([0,1,2,3,4],[0,1,2,3,5]).det()
    assert eight * sp.Matrix(normal) == sp.zeros(8,1) and minor == 4
    assert rows[[0,1,6,8,11,13],:].det() == -8
    return dict(binary_sets=sum(orbits.values()), orbits=census, eight_annihilator=normal,
                eight_minor=int(minor), seven_minor=-8)


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
