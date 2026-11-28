"""Bounded fresh two-sided trace proposals for exact full-set covers.
Only exact rational witnesses exclude cases. Unexcluded includes failed proposals.
"""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction as F
from functools import reduce
from math import gcd,lcm
from collections import Counter
import json,time,argparse
import numpy as np,sympy as s
from scipy.optimize import minimize,linprog
ROOT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser();parser.add_argument('--rounds',type=int,default=40);parser.add_argument('--family',choices=['canonical','triangle','all'],default='all');args=parser.parse_args()
pairs=list(combinations(range(6),2));D=10**9

def detint(a):
 a=[list(row)for row in a];prev=1;sign=1;n=len(a)
 for k in range(n-1):
  i=next((i for i in range(k,n)if a[i][k]),None)
  if i is None:return 0
  if i!=k:a[k],a[i]=a[i],a[k];sign=-sign
  pivot=a[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    z=a[i][j]*pivot-a[i][k]*a[k][j];assert z%prev==0;a[i][j]=z//prev
   a[i][k]=0
  prev=pivot
 return sign*a[-1][-1]
def quad(v,M):return sum(v[i]*M[i][j]*v[j]for i in range(6)for j in range(6))
def row(v):return [sum(x*x for x in v)]+[2*v[i]*v[j]for i,j in pairs]
def normalize(a,b=0):
 a=list(map(F,a));b=F(b);scale=lcm(*(x.denominator for x in a+[b]));return [int(x*scale)for x in a],int(b*scale),scale
def H(x):
 A=np.eye(6)*x[0]
 for z,(i,j)in zip(x[1:],pairs):A[i,j]=A[j,i]=z
 return A

def base_data(B,triangle):
 inv=[[F(str(x))for x in row]for row in s.Matrix(B).inv().tolist()];rows=[];rhs=[];meta=[];scales=[];seen=set()
 def add(a,b,item):
  a,b,factor=normalize(a,b)
  if not any(a):assert b==0;return
  rows.append(a);rhs.append(b);scales.append(max(max(abs(x)for x in a),abs(b),1));meta.append(dict(item,row_scale=factor))
 for bb in product((-1,0,1),repeat=6):
  v=[sum(inv[i][j]*bb[j]for j in range(6))for i in range(6)]
  if not any(v)or next(x for x in v if x)<0 or quad(v,B):continue
  if triangle:
   if any((2*x).denominator!=1 for x in v):continue
   if len({int(2*x)%2 for x in v})!=1:continue
  else:assert all(x.denominator==1 for x in v)
  a=row(v);a[0]-=1;add(a,0,{'kind':'null','v':[str(x)for x in v]})
 for v in product((-1,0,1),repeat=6):
  if not any(v)or next(x for x in v if x)<0:continue
  for sign in[-1,1]:add(row(v),sign*quad(v,B),{'kind':'psd','v':v,'sign':sign});seen.add((v,sign))
 return inv,rows,rhs,meta,scales,seen

def verify_case(record,B,S):
 N=record['upper_matrix_numerator'];den=record['upper_denominator']
 assert type(den) is int and den>0, 'Upper denominator must be a positive integer'
 assert all(N[i][j]==N[j][i]for i in range(6)for j in range(6))
 for sign in[-1,1]:
  A=[[N[i][j]-sign*den*B[i][j]for j in range(6)]for i in range(6)]
  assert all(detint([row[:k]for row in A[:k]])>0 for k in range(1,7))
 upper=max(quad(v,N)/den for v in S);assert upper==F(record['upper_bound'])
 inv=[[F(str(x))for x in row]for row in s.Matrix(B).inv().tolist()];Z=[[F(0)for _ in range(6)]for _ in range(6)];offset=F(0);bound=F(0)
 for eq in record['lower_certificate']['equalities']:
  a=F(eq['weight'])
  if eq['kind']=='trace':
   for i in range(6):
    for j in range(6):Z[i][j]+=a*inv[i][j]
  else:
   assert eq['kind']=='equal';v=S[eq['index']];offset+=a
   for i in range(6):
    for j in range(6):Z[i][j]+=a*v[i]*v[j]
 for term in record['lower_certificate']['terms']:
  w=F(term['weight']);assert w>=0;v=list(map(F,term['v']));assert len(v)==6 and any(v)
  if term['kind']=='null':
   assert quad(v,B)==0
   if record['family']=='triangle':assert all((2*x).denominator==1 for x in v)and len({int(2*x)%2 for x in v})==1
   else:assert all(x.denominator==1 for x in v)
   offset+=w
  else:assert term['kind']=='psd'and term['sign']in[-1,1];bound+=w*term['sign']*quad(v,B)
  for i in range(6):
   for j in range(6):Z[i][j]+=w*v[i]*v[j]
 assert all(Z[i][j]==0 for i in range(6)for j in range(6)if i!=j)
 assert sum(Z[i][i]for i in range(6))-offset==1
 assert bound==F(record['lower_certificate']['bound'])and bound>upper

cases=[]
if args.family in['canonical','all']:
 for chart in json.loads((ROOT/'canonical-full-cover-output.json').read_text())['charts']:
  for layer in chart['layers']:
   for k,rep in enumerate(layer.get('equivalence',{}).get('representative_sets',[])):
    S=[[F(x)for x in v]for v in rep['vectors']];cases.append(('canonical',chart['chart'][0],len(S),k,chart['B'],S))
if args.family in['triangle','all']:
 triangle=json.loads((ROOT/'triangle-full-cover-output.json').read_text());B=[[0]*6 for _ in range(6)]
 for i in range(6):
  for j in range(6):
   if i!=j and i//3==j//3:B[i][j]=-1 if i<3 else 1
 for layer in triangle['layers']:
  for k,rep in enumerate(layer.get('equivalence',{}).get('representative_sets',[])):
   S=[[F(x,2)for x in v]for v in rep['twice_vectors']];cases.append(('triangle',5905,len(S),k,B,S))
assert len(cases)==({'canonical':384,'triangle':85,'all':469}[args.family])
cache={};records=[];start=time.monotonic()
for number,(family,chart,size,k,B,S)in enumerate(cases):
 identity=[[F(i==j)for i in range(6)]for j in range(6)];assert all(v in S for v in identity)
 key=(chart,);Bn=np.array(B,dtype=float)
 if key not in cache:cache[key]=base_data(B,family=='triangle')
 inv,baserows,baserhs,basemeta,basescales,baseseen=cache[key]
 item={'family':family,'chart':chart,'size':size,'representative':k};X=np.array(S,dtype=float);pair=X@Bn@X.T
 def objective(w):
  a=np.sqrt(np.maximum(w,0));return -np.abs(np.linalg.eigvalsh(pair*a[:,None]*a[None,:])).sum()
 opt=minimize(objective,np.ones(size)/size,bounds=[(1e-9,1)]*size,constraints={'type':'eq','fun':lambda w:w.sum()-1},method='SLSQP',options={'ftol':1e-11,'maxiter':150})
 E=X.T@np.diag(opt.x)@X;e,U=np.linalg.eigh(E)
 if min(e)<=0:item['status']='upper_proposal_singular';records.append(item);continue
 T=(U*np.sqrt(e))@U.T;Ti=(U/np.sqrt(e))@U.T;l,V=np.linalg.eigh(T@Bn@T);C=Ti@(V*np.abs(l))@V.T@Ti
 baseN=[[round(float((C[i,j]+C[j,i])/2)*D)for j in range(6)]for i in range(6)];N=None
 for margin in[10**4,10**5,10**6]:
  NN=[[baseN[i][j]+(margin if i==j else 0)for j in range(6)]for i in range(6)]
  if all(detint([[NN[i][j]-sign*D*B[i][j]for j in range(m)]for i in range(m)])>0 for sign in[-1,1]for m in range(1,7)):N=NN;break
 if N is None:item['status']='upper_PSD_proposal_failed';records.append(item);continue
 upper=max(quad(v,N)/D for v in S);item.update(upper_matrix_numerator=N,upper_denominator=D,upper_bound=str(upper))
 rows=list(baserows);rhs=list(baserhs);meta=list(basemeta);scales=list(basescales);seen=set(baseseen)
 eqraw=[[sum(inv[i][i]for i in range(6))]+[2*inv[i][j]for i,j in pairs]];eqmeta=[{'kind':'trace'}]
 for i,v in enumerate(S):
  if v in identity:continue
  a=row(v);a[0]-=1;eqraw.append(a);eqmeta.append({'kind':'equal','index':i})
 eqscaled=[normalize(a)for a in eqraw];pivots=s.Matrix([a for a,b,f in eqscaled]).T.rref()[1];eq=[eqscaled[i][0]for i in pivots];eqfactors=[eqscaled[i][2]for i in pivots];eqmeta=[eqmeta[i]for i in pivots]
 certificate=None;lastbound=None
 for iteration in range(args.rounds):
  sn=np.array(scales,dtype=float);lp=linprog([1]+[0]*15,A_ub=-np.array(rows,dtype=float)/sn[:,None],b_ub=-np.array(rhs,dtype=float)/sn,A_eq=eq,b_eq=[0]*len(eq),bounds=[(None,None)]*16,method='highs')
  if not lp.success:item['status']='LP_not_success';item['LP_message']=lp.message;break
  lastbound=float(lp.fun)
  if lp.fun>float(upper)+1e-7:
   supp=[i for i,w in enumerate(lp.ineqlin.marginals)if w< -1e-8];M=s.Matrix.hstack(*[s.Matrix(rows[i])for i in supp],*[s.Matrix(a)for a in eq]);zvars=s.symbols('z:'+str(len(supp)+len(eq)));sol=list(s.linsolve((M,s.Matrix([1]+[0]*15)),zvars))
   if len(sol)!=1:item['status']='exact_dual_support_failed';break
   proposed=[-float(lp.ineqlin.marginals[i])/scales[i]for i in supp]+list(map(float,lp.eqlin.marginals))
   free=set().union(*(x.free_symbols for x in sol[0]));sub={z:s.Rational(str(proposed[zvars.index(z)]))for z in free};dual=[x.subs(sub)for x in sol[0]]
   if any(x.free_symbols for x in dual)or any(x<0 for x in dual[:len(supp)]):item['status']='exact_dual_support_failed';break
   assert M*s.Matrix(dual)==s.Matrix([1]+[0]*15)
   lower=sum(dual[j]*rhs[i]for j,i in enumerate(supp))
   if lower<=s.Rational(upper.numerator,upper.denominator):item['status']='exact_gap_failed';break
   terms=[]
   for j,i in enumerate(supp):
    if not dual[j]:continue
    term=dict(meta[i]);factor=term.pop('row_scale');term['weight']=str(dual[j]*factor);terms.append(term)
   eqterms=[dict(m,weight=str(a*f))for m,a,f in zip(eqmeta,dual[len(supp):],eqfactors)if a]
   certificate={'bound':str(lower),'terms':terms,'equalities':eqterms,'round':iteration+1};item['status']='exact_excluded';break
  added=0
  for sign in[-1,1]:
   eigen,Z=np.linalg.eigh(H(lp.x)-sign*Bn)
   for j,z in enumerate(eigen):
    if z>=-1e-7:continue
    v=tuple(map(int,np.rint(Z[:,j]*100000)));g=abs(reduce(gcd,v));assert g;v=tuple(x//g for x in v)
    if next(x for x in v if x)<0:v=tuple(-x for x in v)
    if(v,sign)in seen:continue
    seen.add((v,sign));a,b,f=normalize(row(v),sign*quad(v,B));rows.append(a);rhs.append(b);scales.append(max(max(abs(x)for x in a),abs(b),1));meta.append({'kind':'psd','v':v,'sign':sign,'row_scale':f});added+=1
  if not added:item['status']='relaxation_unexcluded';break
 else:item['status']='round_limit'
 item.update(rounds=iteration+1,last_numerical_lower=lastbound)
 if certificate is not None:item['lower_certificate']=certificate;verify_case(item,B,S)
 records.append(item)
 if(number+1)%20==0:print(number+1,'/',len(cases),dict(Counter(r['status']for r in records)),'elapsed',round(time.monotonic()-start,2),flush=True)
report={'scope':'Exact accepted two-sided local-extremality exclusions on full-set cover; every other status remains unclassified. Numerical proposals are generated afresh from uniform weights.','maximum_rounds':args.rounds,'family':args.family,'input_cases':len(cases),'status_counts':dict(Counter(r['status']for r in records)),'cases':records}
out=(ROOT/'full-cover-two-sided-output.json');out.write_text(json.dumps(report,indent=2)+'\n');print('COMPLETE',report['status_counts'],'elapsed',time.monotonic()-start,'output',out.name,flush=True)
