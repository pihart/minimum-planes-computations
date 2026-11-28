"""Exact reference certificates for22 residual triangle full sets.
Numerical proposals are regenerated; acceptance is exact algebraic arithmetic.
Input only the fresh triangle-full-cover-output.json; no cached roots/metrics.
"""
import json,itertools,math,sys,time
import sympy as s
import numpy as np
from scipy.optimize import minimize,linprog
from pathlib import Path
ROOT=Path(__file__).resolve().parent
D=json.load(open(ROOT/'triangle-full-cover-output.json'));output=ROOT/'triangle-residual-reference-output.json';start=time.monotonic();B=s.zeros(6)
for i,j in itertools.combinations(range(6),2):
 if i//3==j//3:B[i,j]=B[j,i]=-1 if i<3 else 1
W=s.Matrix([[0,0,0,1,0,1],[1,0,1,0,0,0],[0,0,1,0,0,1],[0,0,1,0,0,-1],[0,1,1,0,0,0],[0,0,0,0,1,1]]);J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
assert W.T*J*W==B and abs(W.det())==2
assert all(x.q==1 for x in W*s.ones(6,1)/2)
Bi=B.inv();Bn=np.array(B,float);nulls=[]
for b in itertools.product([-1,0,1],repeat=6):
 if not any(b) or next(x for x in b if x)<0:continue
 x=Bi*s.Matrix(b);z=W*x
 if (x.T*B*x)[0] or any(v.q!=1 for v in z) or math.gcd(*[int(v) for v in z])!=1:continue
 nulls.append(x)
assert len(nulls)==80
cases={10:[6,16,17,19,20],11:[2,5,17,25],12:[2,4,6,7,19,22],13:[1,2,4,5],14:[0,1],15:[0]}
r=s.sqrt(3);choices=[s.Rational(a,4)+s.Rational(b,4)*r for a in range(-12,13) for b in range(-8,9)];numeric_choices=np.array([float(x) for x in choices]);h=s.symbols('h:21');d=s.symbols('dd');dH=s.zeros(6)
for (i,j),z in zip(itertools.combinations_with_replacement(range(6),2),h):dH[i,j]=dH[j,i]=z
records=[]
def positive(A):
 A=A.applyfunc(s.simplify)
 for k in range(A.rows):
  pivot=s.simplify(A[k,k]);assert s.ask(s.Q.positive(pivot))
  for i in range(k+1,A.rows):
   for j in range(k+1,A.rows):A[i,j]=s.simplify(A[i,j]-A[i,k]*A[k,j]/pivot)
for size,indices in cases.items():
 reps=next(l for l in D['layers'] if l['full_set_size']==size)['equivalence']['representative_sets']
 for rep in indices:
  X=s.Matrix(reps[rep]['twice_vectors'])/2;assert all(v.q==1 for v in X*W.T);Xn=np.array(X,float);C=Xn@Bn@Xn.T
  def obj(w):
   rr=np.sqrt(w);ev,U=np.linalg.eigh(C*rr[:,None]*rr[None,:]);ab=np.abs(ev);return -ab.sum(),-((U*U)@ab)/w
  prop=minimize(obj,np.ones(size)/size,jac=True,method='SLSQP',bounds=[(1e-9,1)]*size,constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(size)},options={'ftol':1e-12,'maxiter':200})
  w=prop.x;F=-prop.fun;M0=Xn.T@np.diag(w)@Xn;ev,U=np.linalg.eigh(M0);assert min(ev)>1e-7;Ms=(U*np.sqrt(ev))@U.T;Mi=(U/np.sqrt(ev))@U.T;ev,U=np.linalg.eigh(Ms@Bn@Ms);Hn=Mi@(U*np.abs(ev))@U.T@Mi/F
  if (size,rep)==(10,16):
   H=s.Matrix([[s.Rational(round(48*x),48) for x in row] for row in Hn]);delta=s.Rational(13,24);typ='rho13/24'
  elif abs(F-float((1+r)/2))<1e-5:
   H=s.Matrix([[choices[int(np.argmin(abs(numeric_choices-x)))] for x in row] for row in Hn]);delta=4-2*r;typ='new twelve-plane reference'
  else:
   H=s.Matrix([[s.Rational(round(4*x),4) for x in row] for row in Hn]);delta=s.Rational(1,2);typ='fifteen-plane reference'
  assert H==H.T;positive(H);assert s.ask(s.Q.positive(delta-s.Rational(1,4)))
  assert X.rank()==6
  assert (H*Bi*H-delta*B).applyfunc(s.simplify)==s.zeros(6);assert s.simplify(s.trace(Bi*H))==0
  assert all(s.simplify((X[i,:]*H*X[i,:].T)[0])==1 for i in range(size))
  # Exact nonnegative reference weights, found by a numerical LP support proposal.
  weights=s.symbols('w:'+str(size));E=X.T*s.diag(*weights)*X;eq=[s.expand(x) for x in H*E*H-delta*B*E*B]+[sum(weights)-1];AA,bb=s.linear_eq_to_matrix(eq,weights)
  lp=linprog(np.arange(1,size+1,dtype=float),A_eq=np.array(AA,float),b_eq=np.array(bb,float).ravel(),bounds=[(0,None)]*size,method='highs');assert lp.success
  support=[i for i,x in enumerate(lp.x) if x>1e-7];sol=s.linsolve(eq+[weights[i] for i in range(size) if i not in support],weights);assert len(sol)==1;ww=next(iter(sol));free=set.union(*(x.free_symbols for x in ww));ww=[s.simplify(x.subs(dict.fromkeys(free,0))) for x in ww]
  assert all(s.ask(s.Q.nonnegative(x)) for x in ww);assert sum(ww).simplify()==1
  EE=E.subs(dict(zip(weights,ww))).applyfunc(s.simplify);assert (H*EE*H-delta*B*EE*B).applyfunc(s.simplify)==s.zeros(6)
  norm=[s.simplify((x.T*H*x)[0]) for x in nulls];assert all(s.ask(s.Q.nonnegative(a-1)) for a in norm);minimum=[x for x,a in zip(nulls,norm) if a==1]
  rec={'size':size,'rep':rep,'type':typ,'H':[[str(x) for x in row] for row in H.tolist()],'delta':str(delta),'reference_weights':[str(x) for x in ww],'reference_covariance_rank':EE.rank(),'full_minimum_count':len(minimum)}
  if len(minimum)>size:
   rec['exclusion']='forced additional minimum planes'
   def orient(z):
    vals=tuple(z);return vals if next(x for x in vals if x)>0 else tuple(-x for x in vals)
   actual={orient(X[i,:]) for i in range(size)};extra=next(x for x in minimum if orient(x) not in actual)
   rec['extra_minimum_twice_coordinates']=[int(2*x) for x in extra];rec['extra_minimum_standard_coordinates']=[int(x) for x in W*extra]
  elif size in [10,12]:
   eqtan=list(dH*Bi*H+H*Bi*dH-d*B)+[s.trace(Bi*dH)]+[(X[i,:]*dH*X[i,:].T)[0] for i in range(size)];baseline=s.linear_eq_to_matrix(eqtan[:-size],list(h)+[d])[0];assert baseline.rank()==12;A=s.linear_eq_to_matrix(eqtan,list(h)+[d])[0];rank=A.rank();assert rank==21;rec.update({'exclusion':'unique eutactic reference is not perfect','normalized_tangent_rank':rank,'tangent_nullity':22-rank})
  else:
   assert size==15;general=next(iter(s.linsolve(eq,weights)));assert s.simplify(general[8]+general[10]+general[12])==0;rec.update({'exclusion':'strict positive eutaxy impossible','forced_zero_sum_weight_indices':[8,10,12]})
  records.append(rec);print(size,rep,rec['exclusion'],'minima',len(minimum),'seconds',time.monotonic()-start,flush=True)
json.dump({'scope':'Exact reference exclusions for all22 residual triangle configurations; numerical proposals never acceptance criteria','records':records,'W':[[int(x) for x in row] for row in W.tolist()],'pairing_cube_null_count':len(nulls)},open(output,'w'),indent=2)
print('PASS all22',time.monotonic()-start,flush=True)
