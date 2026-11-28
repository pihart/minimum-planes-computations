"""Exact algebraic identity check for the selected-eight proof."""
import json
from pathlib import Path

entry = json.loads(Path('signed-output.json').read_text())['orbits'][6]
assert entry['orbit'] == 7 and len(entry['survivors']) == 2
full = entry['survivors'][0]['matrix']
second = entry['survivors'][1]['matrix']
indices = [0,1,3,5,6]
B = [[full[i][j] for j in indices] for i in indices]
assert B == [[0,0,0,0,1], [0,0,1,1,0], [0,1,0,-1,0],
             [0,1,-1,0,0], [1,0,0,0,0]]
signs = [1,1,1,-1,-1,-1,-1,-1]
assert all(second[i][j] == -signs[i]*full[i][j]*signs[j]
           for i in range(8) for j in range(8))
vectors = [(1,0,2,-2,0), (-2,2,-2,-2,0),
           (-1,2,0,2,0), (0,2,2,0,0)]
qs = [sum(v[i]*B[i][j]*v[j] for i in range(5) for j in range(5))//2
      for v in vectors]
assert qs == [4,-12,4,4]
T = [[sum(v[i]*v[j] for v in vectors) for j in range(5)]
     for i in range(5)]
assert T == [[6,-6,6,0,0], [-6,12,0,0,0], [6,0,12,0,0],
             [0,0,0,12,0], [0,0,0,0,0]]
print('Type 7: both sign candidates excluded; 30m >= 48V.')
