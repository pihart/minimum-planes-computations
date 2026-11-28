"""Check exact case-set coverage after the certificate generators have run.
This joins freshly verified outputs; it does not replace their exact arithmetic.
No KKT or cached numerical proposal is required by this essential ledger.
"""
from pathlib import Path
from fractions import Fraction
import json,hashlib
ROOT=Path(__file__).resolve().parent
read=lambda name:json.loads((ROOT/name).read_text())
universe={}
for chart in read('canonical-full-cover-output.json')['charts']:
 for layer in chart['layers']:
  for i,rep in enumerate(layer.get('equivalence',{}).get('representative_sets',[])):
   key=(chart['chart'][0],len(rep['vectors']),i)
   assert chart['chart'] in ([656,0],[657,0])
   assert len(rep['vectors'])==6+layer['extra_count']
   assert key not in universe
   universe[key]={'family':'canonical','vectors':rep['vectors']}
assert len(universe)==384
for layer in read('triangle-full-cover-output.json')['layers']:
 for i,rep in enumerate(layer.get('equivalence',{}).get('representative_sets',[])):
  key=(5905,layer['full_set_size'],i)
  assert len(rep['twice_vectors'])==layer['full_set_size']
  assert key not in universe
  universe[key]={'family':'triangle','twice_vectors':rep['twice_vectors']}
assert len(universe)==469
routes={key:[] for key in universe}
def exclude(key,route):
 assert key in routes,key
 assert route not in routes[key]
 routes[key].append(route)

dual=read('full-cover-two-sided-output.json')
assert len(dual['cases'])==469
assert {(x['chart'],x['size'],x['representative']) for x in dual['cases']}==set(universe)
for x in dual['cases']:
 assert x['family']==universe[(x['chart'],x['size'],x['representative'])]['family']
 if x['status']=='exact_excluded':
  assert Fraction(x['lower_certificate']['bound'])>Fraction(x['upper_bound'])
  exclude((x['chart'],x['size'],x['representative']),'rational_two_sided')
assert sum(bool(v) for v in routes.values())==408
references=read('canonical-residual-reference-output.json')['cases']
assert len(references)==23
assert len({(x['chart'],x['size'],x['representative']) for x in references})==23
for x in references:
 assert x['additional_minimum_witness']
 assert x['support_rank']==6
 vectors=universe[(x['chart'],x['size'],x['representative'])]['vectors']
 witness=x['additional_minimum_witness']
 assert len(x['weights'])==len(vectors)==x['size']
 assert witness not in vectors and [-a for a in witness] not in vectors
 exclude((x['chart'],x['size'],x['representative']),'canonical_extra_minimum_reference')
singular=read('config-656-singular-six-output.json')
assert len(singular)==len({(x['size'],x['representative']) for x in singular})==6
for x in singular:
 assert len(x['norms'])==x['size'] and x['covariance_rank']==4
 assert all(Fraction(n)<=1 for n in x['norms']) and any(Fraction(n)<1 for n in x['norms'])
 exclude((656,x['size'],x['representative']),'rank_four_boundary_reference')
saturation=read('config-657-saturation-output.json')
assert len(saturation)==len({(x['size'],x['representative']) for x in saturation})==8
for x in saturation:
 assert x['forced_distinct_minimum_directions']>x['size']
 exclude((657,x['size'],x['representative']),'Rankin_saturation_extra_minima')
survivors=read('config-full-survivors-output.json')
assert len(survivors)==2
assert {x['representative'] for x in survivors}=={13,117}
assert next(x for x in survivors if x['representative']==13)['perfection_kernel_dimension']==3
exclude((656,10,13),'unique_nonperfect_reference')
assert next(x for x in survivors if x['representative']==117)['perfection_kernel_dimension']==0
identification=read('config-656-a4-identification-output.json')
assert abs(identification['determinant'])==1
identified={(656,10,117):'A4_or_A4_dual_by_integral_exterior_identification'}
assert not routes[(656,10,117)]
tri=read('triangle-residual-reference-output.json')['records']
assert len(tri)==22
assert len({(x['size'],x['rep']) for x in tri})==22
for x in tri:
 if x['exclusion']=='forced additional minimum planes':
  assert x['full_minimum_count']>x['size'] and x['extra_minimum_standard_coordinates']
  vectors=universe[(5905,x['size'],x['rep'])]['twice_vectors']
  witness=x['extra_minimum_twice_coordinates']
  assert witness not in vectors and [-a for a in witness] not in vectors
 elif x['exclusion']=='unique eutactic reference is not perfect':
  assert x['normalized_tangent_rank']==21 and x['tangent_nullity']==1
 else:
  assert x['exclusion']=='strict positive eutaxy impossible'
  assert x['forced_zero_sum_weight_indices']==[8,10,12]
 exclude((5905,x['size'],x['rep']),'triangle_reference_'+x['exclusion'])
missing=[key for key,r in routes.items() if not r and key not in identified]
assert not missing,missing
assert sum(bool(r) for r in routes.values())==468
assert sum(bool(r) for k,r in routes.items() if k[0]!=5905)==383
assert all(routes[k] for k in routes if k[0]==5905)
# These essential routes partition the excluded cases; none is counted twice.
assert all(len(r)==1 for k,r in routes.items() if k not in identified)
# The three small branches eliminated before the final469-case cover.
pair_covers={x['chart'][0]:x for x in read('canonical-pair-exchange-output.json')['charts']}
cover659=pair_covers[659]
pairing659=read('chart659-pairing-audit-output.json')
assert pairing659['candidate_sets']==[[cover659['vectors'][i] for i in cover659['fixed']+q] for q in cover659['selected_ten_refinement']['kept']]
assert cover659['full_set_extension_check']['five_extra_extensions']==[]
classes=pairing659['signed_pairing_classes']
by_rep={x['representative']:{m['index'] for m in x['members']} for x in classes}
assert len(by_rep)==len(classes)
members659=[m['index'] for x in classes for m in x['members']]
assert len(members659)==64 and set(members659)==set(range(64))
assert all(x['representative'] in by_rep[x['representative']] for x in classes)
audit659=read('chart659-two-sided-v4-output.json')['cases']
assert len(audit659)==10 and {x['representative'] for x in audit659}==set(by_rep)-{2,5}
closed659=set()
for x in audit659:
 assert Fraction(x['lower_certificate']['lower'])>Fraction(x['upper_bound'])
 closed659|=by_rep[x['representative']]
references659=read('chart659-reference-metric-output.json')['cases']
assert sum(x['representative'] in (2,5) for x in references659)==2
assert {x['representative'] for x in references659 if x['representative'] in (2,5)}=={2,5}
for x in references659:
 if x['representative'] in (2,5):
  assert len(x['unit_null_directions'])>10
  closed659|=by_rep[x['representative']]
assert closed659==set(range(64))
cases662=read('config-662-two-sided-output.json')['cases']
cover662=pair_covers[662]
assert len(cover662['selected_ten_refinement']['kept'])==12
assert cover662['full_set_extension_check']['five_extra_extensions']==[]
assert len(cases662)==12 and {x['representative'] for x in cases662}==set(range(12))
assert all(x['family']=='canonical' and x['chart']==662 and x['size']==10 and x['status']=='exact_excluded' and Fraction(x['lower_certificate']['bound'])>Fraction(x['upper_bound']) for x in cases662)
case691=read('config-691-output.json');assert case691['count']==12
cover691=next(x for x in read('canonical-small-charts-output.json')['charts'] if x['chart']==[691,0])
quads691={tuple(q) for q in cover691['all_basis_test']['kept_extra_quadruples']}
assert len(quads691)==12 and cover691['full_set_extension_check']['five_extra_extensions']==[]
assert len(case691['records'])==12
assert {tuple(x['quad']) for x in case691['records']}==quads691
for x in case691['records']:
 full_indices=set(cover691['fixed']+x['quad'])
 assert len(full_indices)==10
 assert len({tuple(cover691['vectors'][i]) for i in full_indices})==10
 assert x['forced_additional_minima_indices']
 assert all(0<=i<len(cover691['vectors']) and i not in full_indices for i in x['forced_additional_minima_indices'])
report={'status':'complete_finite_metric_case_coverage','scope':'Under the separately proved minimum-basis, canonical/full-set coverage, local criterion and selected-eight theorems. Mathematical coverage and reconstruction are proved in the accompanying paper.',
 'final_cover_cases':469,'exact_excluded':468,'identified_cases':[{'key':list(k),'result':v} for k,v in identified.items()],
 'canonical_excluded':383,'triangle_excluded':85,'prior_branch_exclusions':{'691':12,'662':12,'659':64},
 'essential_KKT_cases':0,'unresolved':[],
 'records':[{'key':list(k),'configuration_sha256':hashlib.sha256(json.dumps(universe[k],sort_keys=True).encode()).hexdigest(),'exact_exclusion_routes':routes[k],'identification':identified.get(k)} for k in sorted(universe)]}
(ROOT/'metric-coverage-output.json').write_text(json.dumps(report,indent=2)+'\n')
print('Complete exact coverage:468 excluded, one A4-or-dual identified; all prior small branches closed; no KKT dependency.')
