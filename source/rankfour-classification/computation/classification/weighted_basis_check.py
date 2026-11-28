"""Regenerate weighted pairing-basis exclusions from a fixed finite grid.
Input: freshly generated six-basis-output.json beside this script.
Numpy proposes matrices only; all accepted exclusions use integer arithmetic.
"""
from itertools import product
from pathlib import Path
import json,time
import numpy as np
ROOT=Path(__file__).resolve().parent
start=time.monotonic()
data=json.loads((ROOT/'six-basis-output.json').read_text())
charts=[a for a in data['bases'] if a.get('status')=='candidate_basis']
assert len(charts)==74
certificates=[];survivors=[]
for a in charts:
    B=a['B'];certificate=None;tested=0
    for d in product(range(1,6),repeat=6):
        tested+=1
        A=[[d[i]*B[i][j]*d[j] for j in range(6)] for i in range(6)]
        eig,Q=np.linalg.eigh(np.array(A,dtype=float))
        weight=sum(x*x for x in d)
        if sum(abs(eig))<=1.5*weight:continue
        R=np.rint((Q@np.diag(np.sign(eig))@Q.T)*100000).astype(int).tolist()
        assert R==[list(row) for row in zip(*R)]
        scale=100010
        row_bound=max(sum(abs(sum(R[i][k]*R[k][j] for k in range(6))) for j in range(6)) for i in range(6))
        trace=sum(R[i][j]*A[j][i] for i in range(6) for j in range(6))
        # Failure of a numerical proposal never excludes a chart.
        if row_bound>scale*scale or 2*trace<=3*scale*weight:continue
        certificate={'chart':[a['graph_mask'],a['negative_mask']],'grid_points_tested':tested,'d':d,'R':R,'scale':scale,'square_row_bound':row_bound,'trace_RA':trace,'sum_d_squared':weight,'strict_integer_margin':2*trace-3*scale*weight}
        break
    if certificate is None:survivors.append({'chart':[a['graph_mask'],a['negative_mask']],'grid_points_tested':tested})
    else:certificates.append(certificate)
assert len(certificates)==34
assert len(survivors)==40
result={'scope':'Necessary weighted trace exclusions for all 74 basis charts; not local-maxima classification. Fixed grid generation, no optimizer or cached certificate inputs.','grid':'Lexicographic d in {1,2,3,4,5}^6; stop at first exact witness per chart.','certificates':certificates,'remaining_charts':survivors}
(ROOT/'weighted-basis-output.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'excluded_count':len(certificates),'remaining_count':len(survivors),'elapsed_seconds':time.monotonic()-start},indent=2))
