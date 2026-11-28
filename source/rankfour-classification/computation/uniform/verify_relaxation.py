"""Exact witness that linear Hodge/minimum constraints do not exclude type11."""
from fractions import Fraction as F
from itertools import combinations,product
import json
if not __debug__:raise RuntimeError('Assertions must remain enabled')

def det(A):
    A=[list(map(F,row)) for row in A];n=len(A);ans=F(1)
    for j in range(n):
        k=next((i for i in range(j,n) if A[i][j]),None)
        if k is None:return F(0)
        if k!=j:A[j],A[k]=A[k],A[j];ans=-ans
        z=A[j][j];ans*=z
        for i in range(j+1,n):
            r=A[i][j]/z
            for k in range(j,n):A[i][k]-=r*A[j][k]
    return ans

def inverse(A):
    n=len(A);T=[list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        k=next(i for i in range(j,n) if T[i][j]);T[j],T[k]=T[k],T[j]
        z=T[j][j];T[j]=[x/z for x in T[j]]
        for i in range(n):
            if i!=j:
                z=T[i][j];T[i]=[x-z*y for x,y in zip(T[i],T[j])]
    return [row[n:] for row in T]
C=[[F(x,3) for x in row] for row in [[4,2,2,1],[2,4,1,2],[2,1,4,2],[1,2,2,4]]]
H=[[F(0) for j in range(6)]for i in range(6)]
Q=[[F(0) for j in range(6)]for i in range(6)]
for i in range(4):
    for j in range(4):H[i][j]=C[i][j]
H[4][4]=H[5][5]=F(4,3)
for i,j,v in [(0,3,1),(1,2,-1),(4,5,1)]:Q[i][j]=Q[j][i]=F(v)
assert all(det([row[:n] for row in H[:n]])>0 for n in range(1,7))
for sign in [-1,1]:
    A=[[H[i][j]+sign*Q[i][j] for j in range(6)] for i in range(6)]
    for k in range(1,7):
        for I in combinations(range(6),k):assert det([[A[i][j] for j in I] for i in I])>=0
assert sum(Q[i][j]*H[j][i] for i in range(6) for j in range(6))==0
inv=inverse(H);t=F(4,3)
# Cauchy--Schwarz then bounds every vector of H-norm<=t inside this cube.
assert all(inv[i][i]*t<4 for i in range(6))
minimum=None;short=[]
for x in product([-1,0,1],repeat=6):
    if not any(x):continue
    value=sum(x[i]*H[i][j]*x[j] for i in range(6) for j in range(6))
    if minimum is None or value<minimum:minimum=value;short=[x]
    elif value==minimum:short.append(x)
assert minimum==t
selected=[(1,0,0,0,0,0),(0,1,0,0,0,0),(-1,1,0,0,0,0),(0,0,-1,0,0,0),(1,0,-1,0,0,0),(0,0,0,1,0,0),(0,-1,0,1,0,0),(0,0,-1,1,0,0)]
assert all(sum(x[i]*H[i][j]*x[j] for i in range(6) for j in range(6))==t for x in selected)
assert det(C)==1 and det(H)==F(16,9)
assert all(sum(x[i]*Q[i][j]*x[j] for i in range(6) for j in range(6))==0 for x in short)
print(json.dumps({'status':'exact_relaxed_feasible_witness','squared_minimum':str(minimum),'shortest_sign_pairs':len(short)//2,'determinant':str(det(H)),'H':[[str(x)for x in row]for row in H],'Q':[[int(x)for x in row]for row in Q],'checks':['positive definite','H+Q and H-Q positive semidefinite by all principal minors','trace Q^-1 H zero','complete shortest shell using inverse-diagonal bound','all shortest vectors null','all eight type11 selected vectors have minimum norm','fails determinant-one compatibility']},indent=2))
