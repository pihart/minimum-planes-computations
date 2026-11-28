"""Exact common factorized semidefinite lower-certificate acceptance."""
import sympy as s
if not __debug__: raise RuntimeError("Exact certificates require assertions enabled")

def matrix(a):return s.Matrix([[s.sympify(v) for v in row] for row in a])


def zero(a):return all(s.simplify(x)==0 for x in a)


def positive(x):return s.simplify(x).is_positive is True


def nonnegative(x):return s.simplify(x).is_nonnegative is True


def psd(A,strict=False):
 A=A.applyfunc(s.simplify);assert A==A.T
 assert all(z.is_real is True for z in A)
 for k in range(A.rows):
  z=s.simplify(A[k,k]);assert positive(z) if strict else nonnegative(z)
  if z==0:
   assert all(s.simplify(A[k,j])==0 for j in range(k+1,A.rows));continue
  for i in range(k+1,A.rows):
   for j in range(k+1,A.rows):A[i,j]=s.simplify(A[i,j]-A[i,k]*A[k,j]/z)


def orient(v):
 v=tuple(v);return v if next(x for x in v if x)>0 else tuple(-x for x in v)


def member(v,triangle):
 if not all(s.sympify(x).is_Rational for x in v):return False
 if isinstance(triangle,(list,tuple)):
  if not all((2*x).q==1 for x in v):return False
  parity=tuple(int(2*x)%2 for x in v)
  return parity==(0,)*6 or parity==tuple(triangle)
 return all((2*x).q==1 for x in v) and len({int(2*x)%2 for x in v})==1 if triangle else all(x.q==1 for x in v)


def lower_certificate(Q,X,plus,minus,alpha,beta,gamma,triangle):
    assert Q.shape==(6,6) and Q==Q.T and Q.det()!=0 and X.cols==6
    assert len(alpha)==X.rows
    assert all(s.sympify(z).is_real is True for z in list(Q)+list(X)+list(alpha)+[gamma])
    # PSD factors are (nonnegative coefficient, vector); this proves PSD directly.
    for terms in [plus,minus]:
        for w,v in terms:
            assert nonnegative(w) and v.shape==(6,1)
            assert all(s.sympify(z).is_real is True for z in v)
    P=sum(((w*v*v.T).applyfunc(s.expand) for w,v in plus),s.zeros(6))
    N=sum(((w*v*v.T).applyfunc(s.expand) for w,v in minus),s.zeros(6))
    Z=P+N+gamma*Q.inv();total=sum(alpha)
    for i,a in enumerate(alpha):Z+=a*X[i,:].T*X[i,:]
    for w,v in beta:
        assert all(s.sympify(z).is_real is True for z in v)
        assert nonnegative(w) and any(v) and member(v,triangle) and (v.T*Q*v)[0]==0
        Z+=w*v*v.T;total+=w
    assert zero(Z) and s.simplify(total+1)==0
    return s.simplify(s.trace(Q*(P-N)))

