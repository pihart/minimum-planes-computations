"""Exact five-vector exclusion of the residual index-two chart (5911,256).
Requires Sympy; consumes the freshly generated six-basis-output.json.
This proves one necessary-basis exclusion, not full classification.
"""
from pathlib import Path
from itertools import product,combinations
import json
import sympy as s
ROOT=Path(__file__).resolve().parent
source=json.loads((ROOT/'six-basis-output.json').read_text())
entry=next(x for x in source['bases'] if (x.get('graph_mask'),x.get('negative_mask'))==(5911,256))
assert entry['index']==2 and entry['glue']==[1,1,1,1,0,1]
B=s.Matrix(entry['B']);glue=s.Matrix(entry['glue'])
# Regenerate the witness from ten null half-glue directions, not a stored tuple.
# Fixed search parameters: five vectors, coefficient 1/2, diagonal glue+e1.
weights=[2,1,1,1,0,1]
possible=[]
for row in product(*[(-1,1) if z else (0,) for z in entry['glue']]):
    if next(z for z in row if z)<0:continue
    c=s.Matrix(row)
    if (c.T*B*c)[0]==0:possible.append(row)
assert len(possible)==10
x=s.Symbol('x')
for subsets_tested,rows in enumerate(combinations(possible,5),1):
    trial=s.diag(*weights)-sum((s.Matrix(c)*s.Matrix(c).T/8 for c in rows),s.zeros(6))
    if (B*trial).charpoly(x).as_expr()!=x**6-7*x**4:continue
    if all(trial.extract(ids,ids).det()>=0 for k in range(1,7) for ids in combinations(range(6),k)):
        break
else:raise AssertionError('No exact residual witness regenerated')
vs=[s.Matrix(v)/2 for v in rows]
for v in vs:
    assert all(x.is_integer for x in v-glue/2)
    assert (v.T*B*v)[0]==0
    assert v!=s.zeros(6,1)
weights=[2,1,1,1,0,1]
W=s.diag(*weights)-sum((v*v.T/2 for v in vs),s.zeros(6))
U=s.zeros(6,3);U[0,0]=1;U[1,1]=U[5,1]=1;U[2,2]=U[3,2]=1
A=s.Matrix([[11,-1,1],[-1,3,1],[1,1,3]])
assert W==U*A*U.T/8 and U.rank()==3
leading=[A[:k,:k].det() for k in range(1,4)]
assert leading==[11,32,80] # Sylvester: A positive, hence W positive semidefinite.
Q=U.T*B*U
assert Q==s.Matrix([[0,2,2],[2,-2,0],[2,0,2]])
x=s.Symbol('x')
char_small=s.factor((A*Q/8).charpoly(x).as_expr())
char_full=s.factor((B*W).charpoly(x).as_expr())
assert char_small==x*(x*x-7)
assert char_full==x**4*(x*x-7)
# Nonzero eigenvalues of sqrt(W) B sqrt(W) equal those of B W.
# Thus its trace norm is 2 sqrt(7). The lattice minimum constraints give
# trace(W H) <= (sum(weights)-5/2)t = 7t/2.
coefficient=s.Rational(sum(weights))-s.Rational(len(vs),2)
assert coefficient==s.Rational(7,2)
assert s.Rational(16,7)>s.Rational(9,4) # (4/sqrt(7))^2 > (3/2)^2.
report={'scope':'Exact necessary-basis exclusion only; the remaining index-two chart is not classified.',
        'excluded_chart':[5911,256],'generation':{'null_half_glue_directions':len(possible),'five_subsets_tested':subsets_tested,'supplied_search_parameters':'five vectors; multiplier 1/2; diagonal weights glue+e1; target BW characteristic polynomial x^6-7*x^4'},'twice_glue_vectors':rows,'diagonal_weights':weights,
        'constraint_multipliers':['1/2']*5,'eight_W':[[int(z) for z in row] for row in (8*W).tolist()],
        'positive_factor_A':A.tolist(),'positive_leading_minors':leading,
        'small_characteristic_polynomial':str(char_small),'full_characteristic_polynomial':str(char_full),
        'trace_upper_coefficient':'7/2','trace_lower_bound':'2*sqrt(7)',
        'forced_h2_lower_bound':'4/sqrt(7) > 3/2','remaining_index_two_chart':[5905,256]}
# Convert Sympy integer atoms without making numeric approximations.
report=json.loads(json.dumps(report,default=lambda z:int(z)))
(ROOT/'index-two-residual-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('Exact residual index-two exclusion passed: 4/sqrt(7) > 3/2; chart (5905,256) remains.')
