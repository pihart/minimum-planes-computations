"""Exact checks of explicit Narain-transport identities, not classification.
Standard library only; all rational inputs are defined below.
"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent

def transpose(A): return [list(row) for row in zip(*A)]
def multiply(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def identity(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def inverse(A):
    n=len(A);a=[list(map(F,row))+extra for row,extra in zip(A,identity(n))]
    for k in range(n):
        i=next(i for i in range(k,n) if a[i][k])
        a[k],a[i]=a[i],a[k];pivot=a[k][k]
        a[k]=[x/pivot for x in a[k]]
        for i in range(n):
            if i!=k:
                c=a[i][k];a[i]=[x-c*y for x,y in zip(a[i],a[k])]
    return [row[n:] for row in a]
def determinant(A):
    a=[list(map(F,row)) for row in A];answer=F(1)
    for k in range(len(a)):
        i=next((i for i in range(k,len(a)) if a[i][k]),None)
        if i is None:return F(0)
        if i!=k:a[k],a[i]=a[i],a[k];answer=-answer
        pivot=a[k][k];answer*=pivot
        for i in range(k+1,len(a)):
            c=a[i][k]/pivot
            for j in range(k+1,len(a)):a[i][j]-=c*a[k][j]
            a[i][k]=0
    return answer
def square_root(x):
    n,d=isqrt(x.numerator),isqrt(x.denominator)
    assert n*n==x.numerator and d*d==x.denominator
    return F(n,d)
def congruence(A,G):return multiply(transpose(A),multiply(G,A))

# From (p,q) to standard exterior order (12,13,14,23,24,34).
P=[[F(0) for _ in range(6)] for _ in range(6)]
for row,col,sign in [(0,0,1),(1,1,1),(2,2,1),(5,3,1),(4,4,-1),(3,5,1)]:P[row][col]=F(sign)
pairs=list(combinations(range(4),2))
def exterior(A):
    C=[[A[i][k]*A[j][l]-A[i][l]*A[j][k] for k,l in pairs] for i,j in pairs]
    return congruence(P,C)
J=[[F(j==(i+3)%6) for j in range(6)] for i in range(6)]

def reconstruct(H):
    A=[row[:3] for row in H[:3]];C=[row[3:] for row in H[:3]]
    M=multiply(inverse(A),C)
    assert M==[[-x for x in row] for row in transpose(M)]
    t=[M[1][2],-M[0][2],M[0][1]];a=square_root(determinant(A))
    return [[a]+[a*x for x in t]]+[[a*t[i]]+[A[i][j]/a+a*t[i]*t[j] for j in range(3)] for i in range(3)]

U=[[F(x) for x in row] for row in [[1,2,-1,3],[0,1,1,-2],[0,0,1,1],[0,0,0,1]]]
D=[[F(0) for _ in range(4)] for _ in range(4)]
for i,x in enumerate([F(2),F(3),F(1,2),F(1,3)]):D[i][i]=x
examples=[identity(4),congruence(U,identity(4)),D,congruence(U,D)]
for G in examples:
    assert determinant(G)==1
    assert all(determinant([row[:k] for row in G[:k]])>0 for k in range(1,5))
    H=exterior(G)
    assert multiply(H,multiply(J,H))==J
    assert reconstruct(H)==G
    assert congruence(J,H)==exterior(inverse(G))

M=[[F(x) for x in row] for row in [[1,2,0],[0,1,3],[0,0,1]]]
g=identity(4)
for i in range(3):
    for j in range(3):g[i+1][j+1]=M[i][j]
lift=exterior(g);expected=[[F(0) for _ in range(6)] for _ in range(6)]
for i in range(3):
    for j in range(3):expected[i][j]=M[i][j];expected[i+3][j+3]=transpose(inverse(M))[i][j]
assert lift==expected

t=[F(2),F(-1),F(3)];shear=identity(4);shear[0][1:]=t
S=[[0,t[2],-t[1]],[-t[2],0,t[0]],[t[1],-t[0],0]]
expected=identity(6)
for i in range(3):
    for j in range(3):expected[i][j+3]=S[i][j]
assert exterior(shear)==expected
for g in [g,shear,multiply(g,shear),U]:
    lift=exterior(g)
    assert determinant(g)==1 and congruence(lift,J)==J
    assert congruence(J,lift)==exterior(transpose(inverse(g)))
report={'scope':'Exact rational checks of transport formulas and explicit integral generators; the general proofs are in manuscript section sec:narain-transport. No classification claim.',
        'positive_determinant_one_metrics_checked':len(examples),
        'identities':['compound compatibility','explicit inverse reconstruction','duality congruence','SL3 block lift','integral skew-shear lift','star normalizes exterior SL4'],
        'conditional_result':'If the full rank-four local-maxima classification is A4,A4*,D4, the c=3 Narain local maxima are exactly two classes.',
        'gap_values':['3/(2*sqrt(5))','3/4'],
        'full_rank_four_necessity':'not_checked_by_this_module',
        'classification_dependencies':{'finite_case_ledger':'metric-coverage-output.json',
                                       'written_classification':'manuscript theorem thm:rankfour',
                                       'general_transport_proof':'manuscript section sec:narain-transport'}}
(ROOT/'narain-transport-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('Narain transport algebraic identities passed.')
