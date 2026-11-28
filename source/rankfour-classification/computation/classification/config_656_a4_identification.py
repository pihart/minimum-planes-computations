"""Exact integral wedge identification of chart656 size10 representative117 with A4."""
import itertools,json,sympy as s,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
D=json.load(open(ROOT/'canonical-full-cover-output.json'));ch=next(c for c in D['charts'] if c['chart']==[656,0]);B=s.Matrix(ch['B']);X=s.Matrix(next(l for l in ch['layers'] if l['extra_count']==4)['equivalence']['representative_sets'][117]['vectors']);M=X.T*X/10;H=s.Rational(10,3)*B*M*B
pairs=list(itertools.combinations(range(4),2));J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
verts=[s.zeros(4,1)]+[s.eye(4)[:,i] for i in range(4)]
Z=s.Matrix([[((verts[j]-verts[i])[a]*(verts[k]-verts[i])[b]-(verts[j]-verts[i])[b]*(verts[k]-verts[i])[a]) for a,b in pairs] for i,j,k in itertools.combinations(range(5),3)])
G=s.eye(4)+s.ones(4);HC=s.Matrix([[G[i,k]*G[j,l]-G[i,l]*G[j,k] for k,l in pairs] for i,j in pairs]);Q=Z*HC*Z.T;C=Z*J*Z.T;target=3*H
assign=[]
def search():
 i=len(assign)
 if i==6:return True
 for z in range(10):
  if any(a==z for a,sg in assign):continue
  for sg in ([1] if i==0 else [-1,1]):
   if all(sg*sj*C[z,a]==B[i,j] and sg*sj*Q[z,a]==target[i,j] for j,(a,sj) in enumerate(assign)):
    assign.append((z,sg))
    if search():return True
    assign.pop()
 return False
assert search();U=s.Matrix.hstack(*(sg*Z[z,:].T for z,sg in assign));assert abs(U.det())==1
assert U.T*J*U==B and U.T*(HC/3)*U==H
# U maps current chart coordinates to standard exterior coordinates.
def orient(v):
 v=tuple(v);return v if next(x for x in v if x)>0 else tuple(-x for x in v)
assert {orient(v) for v in (X*U.T).tolist()}=={orient(v) for v in Z.tolist()}
print('U chart->standard exterior',U.tolist());print('det U',U.det());print('U^t J U=B and U^t(C2(I+11^t)/3)U=H; all10 directions match')
print('Basis assignment to triangle rows',assign)

(ROOT/'config-656-a4-identification-output.json').write_text(json.dumps({'chart_to_standard_exterior':[[int(x) for x in row] for row in U.tolist()],'determinant':int(U.det()),'triangle_assignment':assign,'conclusion':'Integral exterior equivalence to A4; lifting gives A4 or A4* up to similarity.'},indent=2)+'\n')
