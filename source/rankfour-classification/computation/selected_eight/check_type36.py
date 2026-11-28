"""Exact standard-library verification for the type36 reconstruction."""
from itertools import combinations
from fractions import Fraction

def mul(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def transpose(A): return list(map(list,zip(*A)))
def rank(A):
    A=[list(map(Fraction,r)) for r in A]; k=0
    for j in range(len(A[0])):
        p=next((i for i in range(k,len(A)) if A[i][j]),None)
        if p is None: continue
        A[k],A[p]=A[p],A[k]; d=A[k][j]
        A[k]=[x/d for x in A[k]]
        for i in range(k+1,len(A)):
            d=A[i][j]; A[i]=[x-d*y for x,y in zip(A[i],A[k])]
        k+=1
        if k==len(A): break
    return k

def det(A):
    if len(A)==1: return A[0][0]
    return sum((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]])
               for j in range(len(A)))

B=[[0,0,0,0,1,1,1,1],[0,0,1,1,0,0,1,1],
   [0,1,0,1,0,1,0,1],[0,1,1,0,1,0,0,1],
   [1,0,0,1,0,1,1,0],[1,0,1,0,1,0,1,0],
   [1,1,0,0,1,1,0,0],[1,1,1,1,0,0,0,0]]
X=[[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,0,0,-1,0],
   [1,1,1,-1,-1,0],[0,0,0,0,0,1],[1,1,1,-1,0,1],
   [1,0,1,-1,-1,1],[0,1,1,-1,-1,1]]
Q=[[0]*6 for _ in range(6)]
for i,j,s in [(0,5,1),(1,4,-1),(2,3,1)]: Q[i][j]=Q[j][i]=s
assert mul(mul(X,Q),transpose(X))==B
assert rank(X)==rank(B)==5
R=[[-1,-1,0,0],[-1,0,-1,0],[1,0,-1,0],[0,0,1,-1]]
G=[[2,1,-1,0],[1,2,0,-1],[-1,0,2,-1],[0,-1,-1,2]]
assert mul(R,transpose(R))==G and abs(det(R))==2 and det(G)==4
pairs=list(combinations(range(4),2))
H=[[G[i][k]*G[j][l]-G[i][l]*G[j][k] for k,l in pairs] for i,j in pairs]
C=[[2*(i==j)+1-2*(j==7-i) for j in range(8)] for i in range(8)]
assert mul(mul(X,H),transpose(X))==C
assert mul(C,C)==[[4*x for x in row] for row in mul(B,B)]
assert all(C[i][i]==3 for i in range(8))
Bminus=[[0,0,0,0,1,1,1,1],[0,0,1,1,0,0,1,1],
        [0,1,0,-1,0,-1,0,-1],[0,1,-1,0,-1,0,0,-1],
        [1,0,0,-1,0,-1,-1,0],[1,0,-1,0,-1,0,-1,0],
        [1,1,0,0,-1,-1,0,0],[1,1,-1,-1,0,0,0,0]]
d=[1,1,-1,-1,-1,-1,-1,-1]
assert [[-d[i]*d[j]*Bminus[i][j] for j in range(8)] for i in range(8)]==B
T=[1,-1,-1,1]
wedgeT=[T[i]*T[j] for i,j in pairs]
Xminus=[[x if j not in (2,3) else -x for j,x in enumerate(row)] for row in X]
assert [[-x*t for x,t in zip(row,wedgeT)] for row in X]==Xminus
assert all(sum(r)%2==0 for r in R)
assert all(sum(row)==4 for row in B)
from pathlib import Path
import json
report={
 'status':'All exact identities verified; conditional reconstruction proof is in type36-reconstruction.md.',
 'coordinate_order':pairs,'pairing_matrix':B,'bivectors':X,'root_basis_rows':R,
 'gram_matrix':G,'selected_euclidean_gram':C,
 'rank_pairing':rank(B),'rank_bivectors':rank(X),
 'root_basis_determinant':det(R),'gram_determinant':det(G),
 'negative_candidate_switch':d,'epsilon_switch_diagonal':T,
 'checks':['wedge pairing','rank five','root Gram and index two',
           'compound metric','positive-square-root identity',
           'all selected areas squared three','negative candidate equivalence',
           'epsilon equivalence','even-sum roots','pairing row sum four']}
Path(__file__).with_name('type36-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('type36 identities verified')
