"""Generate rational contraction certificates; verify with exact arithmetic.
Generation uses numpy only to propose matrices; verification uses integers only.
"""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def determinant(a):
    a=[list(r) for r in a]; n=len(a); sign=1; previous=1
    for k in range(n-1):
        if a[k][k]==0:
            i=next((i for i in range(k+1,n) if a[i][k]),None)
            if i is None:return 0
            a[k],a[i]=a[i],a[k];sign=-sign
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                value=a[i][j]*pivot-a[i][k]*a[k][j]
                assert value%previous==0
                a[i][j]=value//previous
            a[i][k]=0
        previous=pivot
    return sign*a[-1][-1] if n else 1

def verify(B,certificate):
    den=certificate['denominator'];S=certificate['numerator'];n=len(B)
    assert den>0 and len(S)==n and all(len(r)==n for r in S)
    assert all(S[i][j]==S[j][i] for i in range(n) for j in range(n))
    for sign in (-1,1):
        M=[[int(i==j)*den+sign*S[i][j] for j in range(n)] for i in range(n)]
        assert all(determinant([r[:k] for r in M[:k]])>0 for k in range(1,n+1))
    trace=sum(S[i][j]*B[j][i] for i in range(n) for j in range(n))
    assert trace>12*den
    assert certificate['trace_numerator']==trace

if __name__=='__main__':
    import sys
    source=json.loads((ROOT/'signed-output.json').read_text())
    matrices={(o['orbit'],i):s['matrix'] for o in source['orbits'] for i,s in enumerate(o['survivors'])}
    output=ROOT/'nuclear-certificates.json'
    if '--generate' in sys.argv:
        import numpy as np
        certificates=[];remaining=[]
        for key,B in matrices.items():
            eig,U=np.linalg.eigh(B)
            if sum(abs(eig))<=12+1e-7:
                remaining.append(list(key));continue
            den=1000000
            S=np.rint(den*.999*(U@np.diag(np.sign(eig))@U.T)).astype(int).tolist()
            c={'orbit':key[0],'index':key[1],'denominator':den,'numerator':S,'trace_numerator':sum(S[i][j]*B[j][i] for i in range(8) for j in range(8))}
            verify(B,c);certificates.append(c)
        output.write_text(json.dumps({'certificates':certificates,'remaining':remaining},indent=2)+'\n')
    data=json.loads(output.read_text())
    done=set()
    for c in data['certificates']:
        key=c['orbit'],c['index'];assert key in matrices and key not in done
        verify(matrices[key],c);done.add(key)
    remaining={tuple(k) for k in data['remaining']}
    assert len(remaining)==len(data['remaining']) and not (done&remaining)
    assert done|remaining==matrices.keys()
    print(json.dumps({'exactly_excluded':len(done),'remaining':len(remaining),'remaining_orbits':sorted({k[0] for k in remaining})},sort_keys=True))
