"""Independent cofactor checks of emitted witnesses and the search output contract.

The upper bound comes from search.cpp and its coverage proof, not this parser.
"""
from itertools import combinations, product
from pathlib import Path
import argparse
import json
import re

EDGES = list(combinations(range(5), 2))
ROWS = []
for triple in combinations(range(5), 3):
    support = list(combinations(triple, 2))
    for s, t in product((-1, 1), repeat=2):
        word = dict(zip(support, (1, s, t)))
        ROWS.append(tuple(word.get(edge, 0) for edge in EDGES))


def determinant(matrix):
    if not matrix:
        return 1
    head, *rest = matrix
    return sum((-1)**j * x * determinant([r[:j] + r[j+1:] for r in rest])
               for j, x in enumerate(head) if x)


def verify(text):
    lines = text.strip().splitlines()
    if not lines:
        raise ValueError('Missing search output')
    match = re.fullmatch(r'maximum (\d+) index (\d+) nodes (\d+) leaves (\d+)', lines[-1])
    if match is None:
        raise ValueError('Missing terminal exhaustive-search summary')
    maximum, index, nodes, leaves = map(int, match.groups())
    if (maximum, index, nodes, leaves) != (64, 4, 5925544, 14120):
        raise ValueError('Unexpected complete-search census; investigate rather than accept')
    previous, witnesses = 0, []
    for line in lines[:-1]:
        match = re.fullmatch(r'det (\d+) rows((?: \d+){10})', line)
        if match is None:
            raise ValueError('Malformed witness record')
        value = int(match.group(1))
        indices = tuple(map(int, match.group(2).split()))
        if tuple(sorted(set(indices))) != indices or any(i >= len(ROWS) for i in indices):
            raise ValueError('Invalid witness row indices')
        actual = abs(determinant([ROWS[i] for i in indices]))
        if value != actual or value <= previous or value % 16:
            raise ValueError('Incorrect or unordered determinant witness')
        previous = value
        witnesses.append(list(indices))
    if previous != maximum:
        raise ValueError('No independently verified maximizing witness')
    return {'status': 'search_output_and_lower_witnesses_verified',
            'maximum_ambient_determinant': maximum, 'maximum_index': index,
            'prefixes': nodes, 'leaves': leaves, 'witnesses': witnesses,
            'upper_bound_dependency': 'Complete search.cpp execution and PROOF.md coverage argument'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--search-output', required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.search_output.read_text()), indent=2))
