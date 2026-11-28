"""Check the four-direction Rankin equality test on the regenerated references.

Run with the r11 Python environment after verify_bindings.py to reproduce the paper's exclusion order.
"""

import argparse
from collections import Counter
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
import json
from pathlib import Path

import sympy as sp


@lru_cache(None)
def has_trace_six(coefficients):
    variable = sp.Symbol("z")
    polynomial = sp.Poly.from_list(coefficients, gens=variable)
    lower = upper = 0
    for (a, b), multiplicity in polynomial.intervals(eps=sp.Rational(1, 1000)):
        lower += multiplicity * (0 if a <= 0 <= b else min(abs(a), abs(b)))
        upper += multiplicity * max(abs(a), abs(b))
    if lower == upper == 6:
        return True
    if upper < 6 or lower > 6:
        return False
    raise ValueError(f"Root intervals did not decide the trace for {polynomial}")


@lru_cache(None)
def sharp_quartet(entries):
    gram = sp.zeros(4)
    for (i, j), value in zip(combinations(range(4), 2), entries):
        gram[i, j] = gram[j, i] = value
    return has_trace_six(tuple(gram.charpoly().all_coeffs()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bindings", type=Path, default=Path(__file__).with_name("bindings.json"))
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("rankfour", type=Path)
    args = parser.parse_args()
    spec = spec_from_file_location("bindings", Path(__file__).with_name("verify_bindings.py"))
    bindings = module_from_spec(spec)
    spec.loader.exec_module(bindings)
    work = args.rankfour.resolve() / "work"

    def source(name):
        return bindings.read(bindings.classification_results(args.rankfour) / f"{name}-output.json")

    expected = {}
    bindings.triangle(work, source, expected)
    bindings.index_one(work, source, expected)
    large = bindings.read(args.rankfour / "uniform_reference.json")
    small = bindings.read(args.rankfour / "small_gaps.json")
    gaps = {tuple(row["key"]) for row in large["gap_records"]}
    gaps.update((row["chart"], 10, row["representative"]) for row in small["records"])
    remaining = {tuple(row["key"]): row["outcome"] for row in large["records"]}
    if len(gaps) != 430 or gaps & remaining.keys() or gaps | remaining.keys() != expected.keys():
        raise ValueError("The strict and remaining references do not partition the cover")
    fingerprints = {tuple(row["key"]): row["QKS_sha256"] for row in bindings.read(args.bindings)}
    upper = {tuple(row["key"]): row["upper"] for row in large["gap_records"] + large["records"]}
    upper.update({(row["chart"], 10, row["representative"]): row["upper"] for row in small["records"]})
    if len(expected) != 505 or fingerprints.keys() != expected.keys() or upper.keys() != expected.keys():
        raise ValueError("Incomplete reference cover")
    receipt = []
    totals = Counter()
    for key, (pairing, glue, twice) in sorted(expected.items()):
        if bindings.fingerprint(pairing, glue, twice) != fingerprints[key]:
            raise ValueError(f"Unbound reference {key}")
        row = dict(key=key, upper=upper[key])
        if key in gaps:
            result = "strict_gap"
        else:
            vectors = sp.Matrix(twice) / 2
            gram = vectors * sp.Matrix(pairing) * vectors.T
            if any(gram.diagonal()) or any(x not in (-1, 0, 1) for x in gram):
                raise ValueError(f"Unexpected pairing in reference {key}")
            for subset in combinations(range(gram.rows), 4):
                if sharp_quartet(tuple(gram[i, j] for i, j in combinations(subset, 2))):
                    row["quartet"] = subset
                    row["charpoly"] = list(map(int, gram.extract(subset, subset).charpoly().all_coeffs()))
                    result = "trace_equality"
                    break
            else:
                if remaining[key] == "passes_local_criterion":
                    result = "survivor"
                elif remaining[key] in {"strict_selected_norm", "no_positive_balance", "omitted_or_shorter_null", "not_perfect"}:
                    result = "metric_exclusion"
                else:
                    raise ValueError(f"Unknown metric verdict for {key}")
        comparison = sp.sign(sp.simplify(sp.sympify(upper[key]) - sp.Rational(3, 2)))
        if comparison != (0 if result == "trace_equality" else -1):
            raise ValueError(f"Unexpected feasible upper value for {key}")
        if (result == "survivor") != (key == (656, 10, 117)):
            raise ValueError(f"Wrong survivor at {key}")
        row["outcome"] = result
        receipt.append(row)
        totals[result] += 1
    if totals != dict(strict_gap=430, trace_equality=20, metric_exclusion=54, survivor=1):
        raise ValueError(totals)
    args.receipt.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    main()
