"""Propose weighted trace certificates with numpy; verify using integers only.
Run --generate with numpy, or run without flags using standard Python only.
Uses the exact Bareiss determinant helper in nuclear_certificates.py.
"""
import json
from pathlib import Path
from nuclear_certificates import determinant
ROOT=Path(__file__).resolve().parent

def verify(B,c):
    den=c['denominator'];S=c['numerator'];D=c['diagonal'];n=len(B)
    assert isinstance(den,int) and den>0
    assert len(D)==n and all(isinstance(d,int) and d>=0 for d in D)
    assert len(S)==n and all(len(row)==n for row in S)
    assert all(isinstance(S[i][j],int) and S[i][j]==S[j][i] for i in range(n) for j in range(n))
    for sign in (-1,1):
        M=[[int(i==j)*den+sign*S[i][j] for j in range(n)] for i in range(n)]
        assert all(determinant([r[:k] for r in M[:k]])>0 for k in range(1,n+1))
    trace=sum(S[i][j]*D[i]*B[j][i]*D[j] for i in range(n) for j in range(n))
    square_sum=sum(d*d for d in D)
    assert square_sum>0
    assert 2*trace>3*den*square_sum
    assert trace==c['trace_numerator'] and square_sum==c['diagonal_square_sum']

if __name__=='__main__':
    import sys
    source=json.loads((ROOT/'signed-output.json').read_text())
    matrices={(o['orbit'],i):s['matrix'] for o in source['orbits'] for i,s in enumerate(o['survivors'])}
    prior=json.loads((ROOT/'nuclear-certificates.json').read_text())
    eligible={tuple(k) for k in prior['remaining']}
    output=ROOT/'weighted-certificates.json'
    if '--generate' in sys.argv:
        import numpy as np
        exploratory=json.loads((ROOT/'weighted-output.json').read_text())
        proposals={(r['orbit'],r['survivor']):r for r in exploratory['results']}
        certificates=[];remaining=[]
        for key in sorted(eligible):
            prop=proposals[key];B=matrices[key]
            if prop['status']!='weighted_numerical_exclusion':
                remaining.append(list(key));continue
            D=np.rint(np.sqrt(np.maximum(prop['weights'],0))*10000).astype(int)
            M=D[:,None]*np.array(B,dtype=float)*D[None,:]
            eig,U=np.linalg.eigh(M)
            den=1000000
            S=np.rint(den*.999*(U@np.diag(np.sign(eig))@U.T)).astype(int).tolist()
            D=D.tolist()
            c={'orbit':key[0],'index':key[1],'diagonal':D,'denominator':den,'numerator':S,
               'trace_numerator':sum(S[i][j]*D[i]*B[j][i]*D[j] for i in range(8) for j in range(8)),
               'diagonal_square_sum':sum(d*d for d in D)}
            verify(B,c);certificates.append(c)
        output.write_text(json.dumps({'certificates':certificates,'remaining':remaining},indent=2)+'\n')
    data=json.loads(output.read_text());done=set()
    for c in data['certificates']:
        key=c['orbit'],c['index'];assert key in eligible and key not in done
        verify(matrices[key],c);done.add(key)
    remaining={tuple(k) for k in data['remaining']}
    assert len(remaining)==len(data['remaining']) and not(done&remaining)
    assert done|remaining==eligible
    print(json.dumps({'exact_weighted_exclusions':len(done),'remaining':len(remaining),
                      'remaining_keys':sorted(remaining)},sort_keys=True))
