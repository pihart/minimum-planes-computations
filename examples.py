"""Extract three exact worked examples from the r11 replay."""
import argparse
from itertools import combinations
import json
from pathlib import Path

from sympy import Matrix, Rational, eye, ones, sqrt, zeros


def examples(rankfour):
    def read(branch, name):
        return json.loads((rankfour / "reference-results" / branch / name).read_text())

    charts = read("classification", "canonical-full-cover-output.json")["charts"]
    chart = next(c for c in charts if c["chart"] == [656, 0])
    basis = Matrix(chart["B"])
    sets = next(l for l in chart["layers"] if l["extra_count"] == 4)["equivalence"]["representative_sets"]
    singular = read("classification", "config-656-singular-six-output.json")[0]
    X = Matrix(sets[singular["representative"]]["vectors"])
    H = Matrix(singular["metric"])
    support = singular["support"]
    Y = X[support, :]
    E = Y.T * Y / 4
    assert E.rank() == 4 and H * E * H == basis * E * basis / 2
    norms = (X * H * X.T).diagonal()
    assert all(z == (1 if i in support else Rational(7, 8)) for i,z in enumerate(norms))
    psd = []
    for sign in (-1, 1):
        matrix = H + sign * basis / sqrt(2)
        assert matrix.is_positive_semidefinite is True
        psd.append(matrix.rank())

    U = Matrix(read("classification", "config-656-a4-identification-output.json")["chart_to_standard_exterior"])
    vectors = Matrix(sets[117]["vectors"])
    pairs = list(combinations(range(4), 2))
    vertices = [zeros(4,1), *[eye(4)[:,i] for i in range(4)]]
    triangles = {}
    for i,j,k in combinations(range(5),3):
        a,b = vertices[j]-vertices[i], vertices[k]-vertices[i]
        v = tuple(int(a[s]*b[t]-a[t]*b[s]) for s,t in pairs)
        for sign in (1,-1):
            triangles[tuple(sign*z for z in v)] = ([i,j,k],sign)
    mapping = []
    for v in vectors.tolist():
        dest = list(map(int,U*Matrix(v)))
        triangle,sign = triangles[tuple(dest)]
        mapping.append(dict(chart_row=v, exterior_row=dest, triangle=triangle, sign=sign))
    J = zeros(6)
    J[0,5] = J[5,0] = J[2,3] = J[3,2] = 1
    J[1,4] = J[4,1] = -1
    G = eye(4)+ones(4)
    C = Matrix([[G[i,k]*G[j,l]-G[i,l]*G[j,k] for k,l in pairs] for i,j in pairs])
    Hsurv = basis*vectors.T*vectors*basis/3
    assert U.det() == -1 and U.T*J*U == basis and U.T*C*U == 3*Hsurv
    assert len({tuple(row["triangle"]) for row in mapping}) == 10

    cert = read("selected_eight","nuclear-certificates.json")["certificates"][0]
    orbit = next(o for o in read("selected_eight","signed-output.json")["orbits"] if o["orbit"] == cert["orbit"])
    Q = Matrix(orbit["survivors"][cert["index"]]["matrix"])
    S,d = Matrix(cert["numerator"]),cert["denominator"]
    assert S == S.T and (S*Q).trace() == cert["trace_numerator"] > 12*d
    minors = [[int((d*eye(8)+sign*S)[:k,:k].det()) for k in range(1,9)] for sign in (-1,1)]
    assert all(z>0 for row in minors for z in row)
    return {"trace":dict(cert, pairing=Q.tolist(),leading_minors_minus_plus=minors),
            "singular":dict(singular, key=[656,10,6], directions=X.tolist(), pairing=basis.tolist(),
                            psd_ranks_minus_plus=psd, rho="1/2"),
            "survivor":dict(key=[656,10,117], U=U.tolist(), determinant=-1, directions=mapping)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rankfour", type=Path)
    args = parser.parse_args()
    print(json.dumps(examples(args.rankfour), indent=2, default=int))
