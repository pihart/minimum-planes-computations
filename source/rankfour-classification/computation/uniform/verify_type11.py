"""Exact, standard-library check of the type-11 complementary-minor certificate.

Optional argument: freshly generated signed-output.json. No PASS artifact is read.
Sparse polynomials have three variables delta,u=p-1,v=q-1.
"""
from fractions import Fraction as F
from itertools import permutations,product
from pathlib import Path
import json,sys
if not __debug__:raise RuntimeError('Assertions must remain enabled')

ZERO=(0,0,0)
def const(c):return {ZERO:F(c)} if c else {}
def add(a,b):
    c=a.copy()
    for k,v in b.items():c[k]=c.get(k,F(0))+v
    return {k:v for k,v in c.items() if v}
def scale(a,c):return {k:v*c for k,v in a.items() if v*c}
def neg(a):return scale(a,-1)
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    c={}
    for i,x in a.items():
        for j,y in b.items():
            k=tuple(a+b for a,b in zip(i,j));c[k]=c.get(k,F(0))+x*y
    return {k:v for k,v in c.items() if v}
def square(a):return mul(a,a)
def det(A):
    n=len(A);s={}
    for p in permutations(range(n)):
        v=const((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
        for i in range(n):v=mul(v,A[i][p[i]])
        s=add(s,v)
    return s
one=const(1);d={(1,0,0):F(1)};u={(0,1,0):F(1)};v={(0,0,1):F(1)}
t=add(one,d);p=add(one,u);q=add(one,v);z=sub(t,p);w=sub(t,q);h=scale(t,F(1,2))
C=[[t,h,h,z],[h,t,w,h],[h,w,t,h],[z,h,h,t]]
D=det(C)
assert D==mul(mul(p,q),add(sub(scale(square(t),3),scale(mul(t,add(p,q)),2)),mul(p,q)))
s=add(u,v);r=mul(u,v)
f=add(D,square(sub(p,q)))
lhs=sub(add(sub(scale(square(t),3),scale(t,4)),one),f)
rhs=add(add(scale(mul(d,square(s)),2),mul(sub(one,scale(square(d),3)),s)),mul(r,sub(add(sub(sub(const(3),scale(d,2)),scale(square(d),3)),scale(mul(d,s),2)),r)))
assert lhs==rhs
# Remaining coefficient estimates reduce to these polynomial identities on0<=d<=1/2.
assert sub(sub(one,scale(square(d),3)),const(F(1,4)))==scale(sub(const(F(1,4)),square(d)),3)
assert sub(sub(sub(const(3),scale(d,2)),scale(square(d),4)),one)==mul(sub(one,scale(d,2)),add(const(2),scale(d,2)))
assert sub(square(t),add(sub(scale(square(t),3),scale(t,4)),one))==sub(one,scale(square(d),2))

checks=['selected Gram determinant identity','determinant deficit identity','nonnegative coefficient factorizations','strict gap >= 1/2']
if len(sys.argv)>1:
    data=json.loads(Path(sys.argv[1]).read_text());entry=data['orbits'][10]
    assert entry['orbit']==11 and len(entry['survivors'])==2
    B=entry['survivors'][0]['matrix'];other=entry['survivors'][1]['matrix'];sgn=[1,1,1,-1,-1,-1,-1,-1]
    assert all(other[i][j]==-sgn[i]*B[i][j]*sgn[j] for i in range(8) for j in range(8))
    idx=[0,1,3,5];sign=[1,1,-1,1]
    Q=[[sign[i]*sign[j]*B[idx[i]][idx[j]] for j in range(4)] for i in range(4)]
    assert Q==[[0,0,0,1],[0,0,-1,0],[0,-1,0,0],[1,0,0,0]]
    assert det([[const(x) for x in row] for row in Q])==one
    rels=[{0:1,1:-1,2:1},{0:1,3:1,4:-1},{1:1,5:-1,6:1},{3:1,5:1,7:-1}]
    for rel in rels:
        support=sorted(rel);solutions=[]
        for tail in product((-1,1),repeat=2):
            cs=(1,)+tail
            if all(sum(B[i][j]*c for j,c in zip(support,cs))==0 for i in range(8)):solutions.append(cs)
        wanted=tuple(rel[j]*rel[support[0]] for j in support)
        assert solutions==[wanted],(support,solutions,wanted)
    checks+=['fresh type11 pairing matrix','unimodular selected span','unique lifted relation signs','both signing equivalence']
print(json.dumps({'status':'all_exact_type11_identities_verified','arithmetic':'standard-library Fraction sparse polynomials','saved_pass_artifacts_read':0,'checks':checks},indent=2))
