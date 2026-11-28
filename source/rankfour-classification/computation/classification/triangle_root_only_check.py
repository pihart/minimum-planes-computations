"""Exact one-column exchanges remove all triangle-chart exceptional minima.
Regenerates all exchange identities from six-basis-output.json. No metric or
classification beyond the separately proved target-chart results is assumed.
"""
from pathlib import Path
from itertools import product,permutations
import json
import sympy as s
ROOT=Path(__file__).resolve().parent
source=json.loads((ROOT/'six-basis-output.json').read_text())
targets={key:next(x for x in source['bases'] if (x['graph_mask'],x['negative_mask'])==key)
         for key in [(5911,256),(5919,256)]}
I=s.eye(6);T=s.ones(3)-s.eye(3);B=s.diag(-T,T)
Y=sum((I[:,i] for i in range(3)),s.zeros(6,1));Z=sum((I[:,i] for i in range(3,6)),s.zeros(6,1))
def find_isometry(matrix,target):
    matrix=matrix.tolist();target=target.tolist()
    for p in permutations(range(6)):
        if any(abs(matrix[p[i]][p[j]])!=abs(target[i][j]) for i in range(6) for j in range(i)):continue
        for flip in (1,-1):
            signs=[None]*6
            for root in range(6):
                if signs[root] is not None:continue
                signs[root]=1;queue=[root]
                while queue:
                    i=queue.pop()
                    for j in range(6):
                        if matrix[p[i]][p[j]] and signs[j] is None:
                            signs[j]=signs[i]*flip*matrix[p[i]][p[j]]*target[i][j]
                            queue.append(j)
            if all(flip*signs[i]*signs[j]*matrix[p[i]][p[j]]==target[i][j] for i in range(6) for j in range(6)):
                P=s.zeros(6)
                for i in range(6):P[p[i],i]=signs[i]
                assert abs(P.det())==1
                return P,flip
    raise AssertionError('No signed permutation isometry')
exchanges=[]
for i,j,sign in product(range(3),range(3),(-1,1)):
    v=I[:,i]+sign*I[:,3+j]
    for replaced in (i,3+j):
        E=I.copy();E[:,replaced]=v
        assert abs(E.det())==1
        newB=E.T*B*E;target=targets[(5911,256)]
        P,flip=find_isometry(newB,s.Matrix(target['B']))
        assert flip*P.T*newB*P==s.Matrix(target['B'])
        twice_glue=P.inv()*E.inv()*s.ones(6,1)
        assert [int(x)%2 for x in twice_glue]==target['glue']
        exchanges.append({'kind':'cross_sum','i':i,'j':j,'sign':sign,'replaced':replaced,'new_index':2,'target':[5911,256]})
for sign in (-1,1):
    v=(Y+sign*Z)/2
    for replaced in range(6):
        E=I.copy();E[:,replaced]=v
        assert abs(E.det())==s.Rational(1,2)
        target=targets[(5919,256)];P,flip=find_isometry(E.T*B*E,s.Matrix(target['B']))
        assert flip*P.T*E.T*B*E*P==s.Matrix(target['B'])
        assert (E.T*B*E).det()==-1
        exchanges.append({'kind':'constant_half','sign':sign,'replaced':replaced,'new_index':1,'target':[5919,256]})
assert sum(x['kind']=='cross_sum' for x in exchanges)==36
assert sum(x['kind']=='constant_half' for x in exchanges)==12
# Explicit representative identities used in the prose proof.
c=I[:,0]+I[:,3];u=(Y+Z)/2
Rcross=s.Matrix.hstack(c,-I[:,1],I[:,4],I[:,5],I[:,3],-I[:,2])
Rconstant=s.Matrix.hstack(u,-I[:,1],I[:,3],I[:,4],I[:,5],-I[:,2])
assert Rcross.T*B*Rcross==s.Matrix(targets[(5911,256)]['B'])
assert Rconstant.T*B*Rconstant==s.Matrix(targets[(5919,256)]['B'])
assert abs(Rcross.det())==1 and abs(Rconstant.det())==s.Rational(1,2)
report={'scope':'Exact exchange identities; impossibility/D4 conclusions use the separately proved target-chart results. No maximal-index-one assumption is used.',
        'source_chart':[5905,256],'cross_sum_exchanges':36,'constant_half_exchanges':12,
        'cross_target':[5911,256],'cross_target_status':'Globally impossible for a minimum six-basis with its index-two glue.',
        'constant_target':[5919,256],'constant_target_status':'Globally forces D4; not merely excluded as maximal index one.',
        'conclusion_outside_D4':'No exceptional candidate can be minimal; full minimum set lies in the24 simple D6 coordinate roots.',
        'exchange_checks':exchanges}
(ROOT/'triangle-root-only-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('All48 one-column exchanges verified: cross sums impossible; constant halves force D4.')
