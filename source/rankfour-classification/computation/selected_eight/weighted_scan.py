"""Exploratory floating point weighted trace norm optimization, NOT a proof.
Usage: python weighted_scan.py [input.json] [output.json]
Requires numpy/scipy. All candidates are indexed by orbit and zero-based survivor.
"""
from pathlib import Path
import json, sys
import numpy as np
from scipy.optimize import minimize
root=Path(__file__).resolve().parent
source=Path(sys.argv[1]) if len(sys.argv)>1 else root/'signed-output.json'
target=Path(sys.argv[2]) if len(sys.argv)>2 else root/'weighted-output.json'
data=json.loads(source.read_text()); results=[]

def evaluate(w,B):
    d=np.sqrt(np.maximum(w,1e-14))
    M=d[:,None]*B*d[None,:]
    lam,U=np.linalg.eigh(M)
    absolute_diag=(U*U)@np.abs(lam)
    return np.abs(lam).sum(),absolute_diag/np.maximum(w,1e-14)

for orbit in data['orbits']:
    for idx,candidate in enumerate(orbit['survivors']):
        B=np.array(candidate['matrix'],dtype=float)
        unweighted=float(np.abs(np.linalg.eigvalsh(B)).sum())
        row={'orbit':orbit['orbit'],'survivor':idx,'unweighted_trace_norm':unweighted}
        if unweighted>12+1e-8:
            row.update(status='unweighted_numerical_exclusion',weighted_trace_norm=unweighted,weights=[1.0]*8)
        else:
            def objective(w):
                val,grad=evaluate(w,B)
                return -val,-grad
            starts=[np.ones(8)]
            rng=np.random.default_rng(1811+100*orbit['orbit']+idx)
            starts += [rng.dirichlet(np.ones(8))*8 for k in range(3)]
            best=None
            for start in starts:
                sol=minimize(objective,start,jac=True,method='SLSQP',bounds=[(1e-10,8)]*8,
                    constraints=[{'type':'eq','fun':lambda w:w.sum()-8,'jac':lambda w:np.ones(8)}],
                    options={'ftol':1e-12,'maxiter':1000})
                value,_=evaluate(sol.x,B)
                if best is None or value>best[0]:best=(float(value),sol)
            value,sol=best
            row.update(status='weighted_numerical_exclusion' if value>12+1e-7 else 'not_excluded',
                       weighted_trace_norm=value,weights=sol.x.tolist(),optimizer_success=bool(sol.success),optimizer_message=str(sol.message))
        results.append(row)
        if unweighted<=12+1e-8:print(row['orbit'],idx,unweighted,row['weighted_trace_norm'],row['status'],flush=True)
summary={}
for r in results:summary[r['status']]=summary.get(r['status'],0)+1
out={'scope':'Floating point discovery only; no exact rejection or global-optimality claim. Weights sum to eight.',
     'input':source.name,'summary':summary,'results':results}
target.write_text(json.dumps(out,indent=2)+'\n')
print(summary,flush=True)
