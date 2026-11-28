"""Exact algebraic identity check for the selected-eight proof."""
import ast
from pathlib import Path

def rank2(xs):
    pivots = {}
    for x in xs:
        while x:
            k = x.bit_length()-1
            if k in pivots:
                x ^= pivots[k]
            else:
                pivots[k] = x
                break
    return len(pivots)

lines = Path('binary-output.txt').read_text().splitlines()
reps = [ast.literal_eval(line.split('representative ')[1])
        for line in lines if 'representative ' in line]
exceptions = []
for label, xs in enumerate(reps, 1):
    relations = []
    for mask in range(1, 256):
        value = 0
        for i, x in enumerate(xs):
            if mask >> i & 1:
                value ^= x
        if value == 0:
            relations.append(mask)
    r = rank2(xs)
    small_rank = rank2([x for x in relations if x.bit_count() <= 4])
    if r < 6 and small_rank < 8-r:
        exceptions.append((label, r, small_rank))
assert len(reps) == 36
assert exceptions == [(3,5,2), (8,5,2), (27,5,2), (35,5,2)]
print(exceptions)
