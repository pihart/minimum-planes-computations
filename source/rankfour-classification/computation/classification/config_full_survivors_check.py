import json,sympy as s,itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parent
D=json.load(open(ROOT/'canonical-full-cover-output.json'));ch=next(c for c in D['charts'] if c['chart']==[656,0]);B=s.Matrix(ch['B']);reps=next(l for l in ch['layers'] if l['extra_count']==4)['equivalence']['representative_sets'];pairs=list(itertools.combinations_with_replacement(range(6),2));hh=s.symbols('h:21');dh=s.zeros(6)
for (i,j),h in zip(pairs,hh):dh[i,j]=dh[j,i]=h
dd=s.symbols('dd')
records=[]
for idx,ws,delta,mult in [(13,[s.Rational(1,12)]*6+[s.Rational(1,8)]*4,s.Rational(2,3),4),(117,[s.Rational(1,10)]*10,s.Rational(5,9),s.Rational(10,3))]:
 assert sum(ws)==1 and all(w>0 for w in ws)
 X=s.Matrix(reps[idx]['vectors']);assert X.rank()==6;M=X.T*s.diag(*ws)*X;H=mult*B*M*B
 assert all(H[:i,:i].det()>0 for i in range(1,7))
 assert H*B.inv()*H==delta*B
 assert H*M*H==delta*B*M*B
 assert all((row*H*row.T)[0]==1 for row in [X[i,:] for i in range(10)])
 eq=list(dh*B.inv()*H+H*B.inv()*dh-dd*B)+[s.trace(B.inv()*dh)]+[(X[i,:]*dh*X[i,:].T)[0] for i in range(10)]
 baseline=s.linear_eq_to_matrix(eq[:-10],list(hh)+[dd])[0];assert baseline.rank()==12
 A=s.linear_eq_to_matrix(eq,list(hh)+[dd])[0];assert A.rank()==(19 if idx==13 else 22)
 records.append({'representative':idx,'area_one_metric':[[str(x) for x in row] for row in H.tolist()],'delta':str(delta),'weights':[str(w) for w in ws],'compatibility_tangent_rank':12,'full_linear_rank':A.rank(),'perfection_kernel_dimension':22-A.rank()})
 print(idx,'H',H.tolist(),'rank22',A.rank(),'nullity',22-A.rank(),flush=True)

(ROOT/'config-full-survivors-output.json').write_text(json.dumps(records,indent=2)+'\n')
