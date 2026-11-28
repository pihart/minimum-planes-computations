#!/usr/bin/env python3
"""Independent algebra and adversarial tests of the common certificate acceptor."""
from pathlib import Path
import sys,copy,json,time,hashlib
import sympy as s
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT))
from certificate_core import lower_certificate,psd
started=time.perf_counter();Q=s.zeros(6)
for i in range(3):Q[i,i+3]=Q[i+3,i]=1
I=s.eye(6)
# Check the factorization in two nontrivial integral bases, for full/singular E.
checks=[]
for shear in [0,2]:
 T=s.eye(6);T[0,2]=shear;T[3,5]=-1;Ti=T.inv()
 for rank in [2,6]:
  H=s.diag(2,3,5,s.Rational(1,2),s.Rational(1,3),s.Rational(1,5))
  E=H.inv()
  if rank==2:E=s.diag(s.Rational(1,2),0,0,2,0,0)
  q=T.T*Q*T;h=T.T*H*T;e=Ti*E*Ti.T;J=q.inv()*h
  P=(I+J)*e*(I+J).T/4;N=(I-J)*e*(I-J).T/4
  assert h*e*h==q*e*q and P+N==e
  assert s.trace(q*(P-N))==s.trace(h*e)
  assert (h-q)*P==s.zeros(6) and (h+q)*N==s.zeros(6)
  psd(P);psd(N)
  checks.append({'shear':shear,'covariance_rank':rank,'factorization':'passed'})
# A valid normalized lower certificate at H=I, selected coordinate vectors.
E=I/6;J=Q
plus=[(s.Rational(1,6),(I+J)*I[:,i]/2) for i in range(6)]
minus=[(s.Rational(1,6),(I-J)*I[:,i]/2) for i in range(6)]
base={'Q':Q,'X':I,'plus':plus,'minus':minus,'alpha':[-s.Rational(1,6)]*6,'beta':[],'gamma':s.Integer(0),'triangle':False}
assert lower_certificate(**base)==1
valid_beta=copy.deepcopy(base);valid_beta['beta']=[(s.Rational(1,5),I[:,0])];valid_beta['alpha'][0]-=s.Rational(1,5)
assert lower_certificate(**valid_beta)==1
malformed=[]
def rejected(name,change):
 a=copy.deepcopy(base);change(a)
 try:result=lower_certificate(**a)
 except (AssertionError,ValueError,TypeError,AttributeError,ZeroDivisionError,s.matrices.exceptions.ShapeError):malformed.append({'name':name,'rejected':True});return
 malformed.append({'name':name,'rejected':False,'returned':str(result)})
rejected('negative_psd_weight',lambda a:a['plus'].__setitem__(0,(-1,I[:,0])))
rejected('unresolved_psd_weight',lambda a:a['plus'].__setitem__(0,(s.Symbol('unknown'),I[:,0])))
rejected('negative_null_weight',lambda a:a.update(beta=[(-1,I[:,0])]))
rejected('zero_null_vector',lambda a:a.update(beta=[(1,s.zeros(6,1))]))
rejected('nonintegral_null_vector',lambda a:a.update(beta=[(1,I[:,0]/2)]))
rejected('mixed_half_glue',lambda a:a.update(beta=[(1,I[:,0]/2)],triangle=True))
rejected('nonnull_integer_vector',lambda a:a.update(beta=[(1,I[:,0]+I[:,3])]))
rejected('wrong_matrix_identity',lambda a:a['alpha'].__setitem__(0,a['alpha'][0]+s.Rational(1,10)))
def renormalize(a):
 a['plus']=[(2*w,v) for w,v in a['plus']];a['minus']=[(2*w,v) for w,v in a['minus']];a['alpha']=[2*x for x in a['alpha']]
rejected('wrong_scalar_normalization',renormalize)
rejected('wrong_factor_dimension',lambda a:a['plus'].__setitem__(0,(1,s.ones(5,1))))
rejected('wrong_trace_multiplier',lambda a:a.update(gamma=s.Integer(1)))
# Without real-vector guards these factors produce P=(I/6+Q)/2 and
# N=(I/6-Q)/2 and falsely prove t>=6, although H=I is feasible with t=1.
def complex_exploit(a):
 p=[];n=[]
 for i in range(3):
  u=(I[:,i]+I[:,i+3])/s.sqrt(2);v=(I[:,i]-I[:,i+3])/s.sqrt(2)
  p.extend([(s.Rational(7,12),u),(s.Rational(5,12),s.I*v)])
  n.extend([(s.Rational(7,12),v),(s.Rational(5,12),s.I*u)])
 a.update(plus=p,minus=n)
rejected('complex_factor_false_bound_six',complex_exploit)
psd_checks=[]
for name,A in [('complex_symmetric',s.Matrix([[1,s.I],[s.I,1]])),('zero_pivot_nonzero_row',s.Matrix([[0,1],[1,1]])),('negative_schur_pivot',s.Matrix([[1,2],[2,1]]))]:
 try:psd(A)
 except AssertionError:psd_checks.append({'name':name,'rejected':True})
 else:psd_checks.append({'name':name,'rejected':False})
import subprocess
opt=subprocess.run([sys.executable,'-O','-c',f'import sys;sys.path.insert(0,{str(ROOT)!r});import certificate_core'],capture_output=True,text=True)
optimized_rejected=opt.returncode!=0 and 'assertions enabled' in opt.stderr
report={'status':'passed' if all(x['rejected'] for x in malformed+psd_checks) and optimized_rejected else 'failed','malformed_psd_checks':psd_checks,'disabled_assertions_rejected':optimized_rejected,'algebra_checks':checks,'valid_lower_certificates':2,'adversarial_checks':malformed,'source_sha256':hashlib.sha256((ROOT/'certificate_core.py').read_bytes()).hexdigest(),'seconds':time.perf_counter()-started}
(Path(__file__).parent/'duality-tests.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2));assert report['status']=='passed'
