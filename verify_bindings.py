#!/usr/bin/env python3
"""Join regenerated uniform transports to the exact inputs of both r11 metric checkers."""
import argparse
import contextlib
import gzip
import hashlib
import itertools
import json
import runpy
import sys
import tempfile
from pathlib import Path

import sympy as sp


def require(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as stream:
        return json.load(stream)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def insert(table, key, value):
    require(key not in table, f'duplicate key {key}')
    table[key] = value


def fingerprint(Q, glued, twice):
    # Fixed chart coordinates, with exact Q and the lattice specified by its half-glue.
    # Projective directions are oriented and sorted. Their original order is checked separately.
    directions = sorted(orient(v) for v in twice)
    require(len(set(directions)) == len(twice), 'repeated projective direction')
    return digest({'Q': Q, 'K_half_glue': [int(glued)] * 6, 'twice_S': directions})


def orient(v):
    sign = next(x for x in v if x)
    return tuple(x if sign > 0 else -x for x in v)


def indexed(vectors, ids):
    require(len(set(ids)) == len(ids) and all(type(i) is int and 0 <= i < len(vectors) for i in ids),
            'invalid direction indices')
    return [vectors[i] for i in ids]


def doubled(rows):
    return [[2*x for x in row] for row in rows]


def raw(work, chart):
    return read(work / 'run24' / ('chart-%s-%s.json.gz' % tuple(chart)))


def triangle(work, source, expected):
    t = source('triangle-full-cover')
    u = raw(work, t['chart'])
    report = read(work / 'triangle-transport-results.json')
    U = sp.Matrix(report['normalizing_integral_U'])
    C = [[0 if i == j or i//3 != j//3 else (-1 if i < 3 else 1) for j in range(6)] for i in range(6)]
    require(report['normalization_flip'] in (-1,1) and all(x.is_Integer for x in U), 'triangle normalized basis columns')
    require(abs(U.det()) == 1 and U.T*sp.Matrix(u['B'])*U == report['normalization_flip']*sp.Matrix(C),
            'triangle normalizing form')
    require(u['index'] == 2 and u['glue'] == [1]*6 and all(sum(r)%2 for r in U.tolist()), 'triangle half-glue')
    vs = t['twice_coordinates']
    require(all(len(v)==6 and all(type(x) is int for x in v) and len({x%2 for x in v})==1 for v in vs),
            'triangle direction outside glued lattice')
    look = {orient(v): i for i,v in enumerate(vs)}
    mapping = [look.get(orient(U.inv()*sp.Matrix(v))) for v in u['twice_vectors']]
    actions = set()
    for p,q,sign,swap in itertools.product(itertools.permutations(range(3)),itertools.permutations(range(3)),(-1,1),(False,True)):
        def transform(v):
            a = [v[i] for i in p]
            b = [sign*v[3+i] for i in q]
            return b+a if swap else a+b
        actions.add(tuple(look[orient(transform(v))] for v in vs))
    require(len(actions)==144, 'triangle group')
    layers = {r['size']:r for r in report['layers']}
    require(len(layers)==len(report['layers']), 'duplicate triangle transport layer')
    used = set()
    for l in t['layers']:
        eq = l.get('equivalence', {})
        size = l['full_set_size']
        uniform = next(k['sets'] for k in u['layers'] if k['extra_count']+6==size)
        if not uniform:
            require(not eq.get('representative_sets') and size not in layers, 'triangle empty layer')
            continue
        used.add(size)
        # The r11 triangular reduction has no basis-union edges. Reject new paths
        # until their individual normalized bases and inverse maps have been verified.
        require(not eq['union_witnesses'], 'unexpected triangular basis-union witness')
        reps = eq['fixed_orbit_representatives']
        groups = eq['groups']
        require(sorted(j for group in groups for j in group)==list(range(len(reps))) and
                all(len(g)==1 for g in groups), 'triangle orbit partition')
        reported = eq['representative_sets']
        require(len(groups)==len(reported), 'triangle representative count')
        owners = {}
        for j,(group,rec) in enumerate(zip(groups,reported)):
            extras = reps[group[0]]
            ids = sorted(t['fixed']+extras)
            rows = indexed(vs,ids)
            require(rec['extra_indices']==extras and rec['twice_vectors']==rows, f'triangle indexed directions {size}/{j}')
            key = (5905,size,j)
            insert(expected,key,(C,True,rows))
            for action in actions:
                full = tuple(sorted(action[i] for i in ids))
                require(owners.setdefault(full,j)==j, 'overlapping triangle orbits')
        actual = [owners[tuple(sorted(mapping[i] for i in u['fixed']+q))] for q in uniform]
        require(actual==layers[size]['metric_representative_for_each_uniform_set'] and
                set(actual)==set(range(len(groups))), f'triangle transport labels {size}')
    require(used==set(layers), 'triangle transport layer keys')


def verify_index_one_forest(work, report):
    charts = {}
    owners = {}
    nodes = report['nodes']
    seeds = {}
    node_keys = [(tuple(n['chart']), n['size'], tuple(n['full_indices'])) for n in nodes]
    require(len(set(node_keys)) == len(nodes), 'duplicate transport node')
    require(set(report['reached']) == {str(i) for i in range(len(nodes))}, 'transport node key set')
    expected_nodes = set()
    cover = read(work / 'run24' / 'uniform-cover-results.json')
    layers = {(tuple(c['chart']), l['extra_count']+6)
              for c in cover['charts'] if c['index']==1 for l in c['layers']
              if l['extra_count']>=4 and l['counts']['retained']}
    require(layers=={(c,s) for c,s,_ in node_keys}, 'uniform and transport layer key sets')
    for chart,size in sorted(layers):
        if chart not in charts:
            charts[chart] = raw(work,chart)
        u = charts[chart]
        f = read(work / ('fixed-map-%s-%s-%s.json.gz' % (*chart,size)))
        require((tuple(f['chart']),f['size'])==(chart,size), 'fixed-map layer key')
        vs = u['twice_vectors']
        look = {tuple(v):j for j,v in enumerate(vs)}
        actions = []
        Q = sp.Matrix(u['B'])
        for gen in f['generators']:
            U = sp.Matrix(gen['U'])
            require(abs(U.det())==1 and gen['flip'] in (-1,1) and U.T*Q*U==gen['flip']*Q,
                    'fixed-basis isometry')
            # U is a signed permutation of the standard basis columns.
            perm, signs = gen['permutation'], gen['signs']
            require(sorted(perm)==list(range(6)) and all(x in (-1,1) for x in signs)
                    and U.tolist()==[[int(i==perm[j])*signs[j] for j in range(6)] for i in range(6)],
                    'fixed-basis action matrix')
            actions.append([look[orient([signs[i]*v[perm[i]] for i in range(6)])] for v in vs])
        owner = {}
        for r in f['orbit_roots']:
            insert(owner,tuple(r),tuple(r))
            expected_nodes.add((chart,size,tuple(r)))
        for a,b,g in f['orbit_edges']:
            require(sorted(actions[g][i] for i in a)==b, 'fixed-basis direction transport')
            insert(owner,tuple(b),owner[tuple(a)])
        layer = next(l for l in u['layers'] if l['extra_count']+6==size)
        require(set(owner)=={tuple(sorted(u['fixed']+q)) for q in layer['sets']}, 'fixed-basis coverage')
        owners[chart,size]=owner
    require(expected_nodes==set(node_keys),'transport root key set')
    witnesses = {}
    for w in read(work/'exchange-witnesses.json.gz'):
        insert(witnesses,(tuple(w['chart']),w['candidate'],w['column']),w)
    checked = set()
    parents = {}
    for i,(chart,size,root) in enumerate(node_keys):
        link=report['reached'][str(i)]
        if 'seed' in link:
            label=link['seed']
            require((chart,size)==(tuple(label['chart']),label['size']), 'seed chart or size')
            key=(chart[0],size,label.get('representative',label.get('configuration')))
            insert(seeds,key,root)
            continue
        parent=link['parent']
        pc,ps,pr=node_keys[parent]
        wkey=(pc,link['replacement_candidate'],link['replacement_column'])
        w=witnesses[wkey]
        require(chart==tuple(w['target']) and size==ps, 'basis exchange target chart')
        if wkey not in checked:
            A=sp.Matrix(w['U'])
            require(abs(A.det())==1 and w['flip'] in (-1,1)
                    and A.T*sp.Matrix(charts[pc]['B'])*A==w['flip']*sp.Matrix(charts[chart]['B']),
                    'basis exchange form')
            # U sends target coordinates to source coordinates.
            target_rows=charts[chart]['twice_vectors']
            transformed=[orient([sum(x*y for x,y in zip(row,v)) for row in w['U']]) for v in target_rows]
            source_rows=charts[pc]['twice_vectors']
            require(len(w['action'])==len(source_rows) and all(j is None or
                    (0<=j<len(transformed) and transformed[j]==orient(source_rows[k]))
                    for k,j in enumerate(w['action'])), 'basis exchange coordinates')
            checked.add(wkey)
        target=tuple(sorted(w['action'][k] for k in pr))
        require(target==tuple(link['target_full_set']) and owners[chart,size][target]==root,
                'basis exchange target root')
        parents[i]=parent
    anchored=set(range(len(nodes)))-set(parents)
    for i in parents:
        route=set()
        while i not in anchored:
            require(i not in route, 'unanchored transport cycle')
            route.add(i)
            i=parents[i]
        anchored.update(route)
    return seeds,owners


def index_one(work, source, expected):
    # Build the catalogue independently from chart-indexed arrays, retaining the
    # row order used for positional weights. Also bind every actual transport seed.
    candidates = {}
    for c in source('canonical-full-cover')['charts']:
        chart = c['chart']
        u = raw(work, chart)
        require(c['B']==u['B'] and u['index']==1, 'large chart form')
        for l in c['layers']:
            eq = l.get('equivalence', {})
            for j,rec in enumerate(eq.get('representative_sets', [])):
                extras = eq['fixed_basis_orbit_representatives'][eq['groups'][j][0]]
                rows = indexed(c['candidate_vectors'],sorted(c['fixed']+extras))
                require(extras==rec['extra_indices'] and rows==rec['vectors'], 'large indexed directions')
                key = (chart[0],len(rows),j)
                insert(expected,key,(u['B'],False,doubled(rows)))
                insert(candidates,key,doubled(rows))
    audit = source('chart659-pairing-audit')
    for c in source('canonical-pair-exchange')['charts']:
        chart = c['chart']
        if chart not in ([659,0],[662,0],[691,0]):
            continue
        u = raw(work,chart)
        require(u['index']==1,'small chart lattice')
        sets = [indexed(c['vectors'],c['fixed']+q) for q in c['selected_ten_refinement']['kept']]
        for j,rows in enumerate(sets):
            insert(candidates,(chart[0],10,j),doubled(rows))
        if chart[0]==659:
            require(sets==audit['candidate_sets'],'chart 659 candidate arrays')
            used=set()
            Q=sp.Matrix(u['B'])
            for cls in audit['signed_pairing_classes']:
                j=cls['representative']
                insert(expected,(659,10,j),(u['B'],False,doubled(sets[j])))
                for m in cls['members']:
                    k=m['index']
                    require(k not in used,'chart 659 partition overlap')
                    used.add(k)
                    A=sp.Matrix(m['integral_map'])
                    require(abs(A.det())==1 and A.T*Q*A==m['orientation']*Q and sorted(m['permutation'])==list(range(10))
                            and all(z in (-1,1) for z in m['signs']), 'chart 659 integral isometry')
                    require(all(A*sp.Matrix(v)==m['signs'][i]*sp.Matrix(sets[j][m['permutation'][i]])
                                for i,v in enumerate(sets[k])), 'chart 659 mapped directions')
            require(used==set(range(len(sets))),'incomplete chart 659 partition')
        elif chart[0]==691:
            other = next(x for x in source('canonical-small-charts')['charts'] if x['chart']==chart)
            rows691 = [indexed(other['vectors'],other['fixed']+r['quad']) for r in source('config-691')['records']]
            require(rows691==sets, 'chart 691 candidate arrays')
            for j,rows in enumerate(rows691):
                insert(expected,(691,10,j),(u['B'],False,doubled(rows)))
        else:
            for j,rows in enumerate(sets):
                insert(expected,(662,10,j),(u['B'],False,doubled(rows)))

    report=read(work/'transport-cover-results.json.gz')
    seeds, owners = verify_index_one_forest(work,report)

    for chart,size in sorted({key[:2] for key in candidates}):
        u=raw(work,[chart,0])
        lookup={tuple(v):i for i,v in enumerate(u['twice_vectors'])}
        owner=owners[(chart,0),size]
        possible={}
        for key,rows in candidates.items():
            if key[:2]!=(chart,size):
                continue
            indices=tuple(sorted(lookup[tuple(v)] for v in rows))
            root=owner.get(indices)
            if root is not None:
                possible.setdefault(root,[]).append(key)
            if key in seeds:
                require(root==seeds[key], f'index-one transport seed {key}')
        require(set(possible)=={v for k,v in seeds.items() if k[:2]==(chart,size)}, 'missing transport seed root')
    require(set(seeds)<=set(candidates), 'unknown index-one transport seed')


def bind_metric_key(seen, expected, key, Q, triangle, twice):
    require(key in expected, f'unknown metric key {key}')
    require(expected[key]==(Q,triangle,twice), f'metric input mismatch {key}')
    insert(seen,key,fingerprint(Q,triangle,twice))


def complete_keys(seen, expected):
    require(seen.keys()==expected.keys(),'transport and metric key sets differ')


def classification_results(rankfour):
    return rankfour / 'reference-results' / 'classification'


def metric_replay(target, expected):
    programs = Path(__file__).resolve().parent / 'source' / 'rankfour-classification' / 'computation' / 'uniform'
    sys.path.insert(0, str(programs))
    import certificate_core
    original=certificate_core.lower_certificate
    seen={}
    def checked(Q,X,plus,minus,alpha,beta,gamma,triangle):
        frame=sys._getframe(1).f_locals
        key=(frame['chart'],10,frame['rep']) if 'rep' in frame and 'chart' in frame else tuple(frame['key'])
        rows=(2*X).tolist()
        require(all(z.is_Integer for row in rows for z in row) and all(z.is_Integer for z in Q), f'nonintegral encoding {key}')
        Qlist=[[int(z) for z in row] for row in Q.tolist()]
        twice=[[int(z) for z in row] for row in rows]
        bind_metric_key(seen,expected,key,Qlist,triangle,twice)
        return original(Q,X,plus,minus,alpha,beta,gamma,triangle)
    certificate_core.lower_certificate=checked
    try:
        with tempfile.TemporaryDirectory() as tmp, open(Path(tmp)/'metric.log','w') as log:
            for name in ('uniform_reference','small_gaps'):
                out=Path(tmp)/(name+'.json')
                sys.argv=[str(programs/(name+'.py')),str(classification_results(target)),str(out)]
                with contextlib.redirect_stdout(log):
                    runpy.run_path(sys.argv[0],run_name='__main__')
                fresh=read(out)
                saved=read(target/(name+'.json'))
                for r in (fresh,saved):
                    del r['seconds']
                require(fresh==saved,f'altered stored metric results in {name}')
    finally:
        certificate_core.lower_certificate=original
    complete_keys(seen,expected)
    return seen


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('rankfour',type=Path)
    parser.add_argument('--receipt',type=Path)
    args=parser.parse_args()
    require(__debug__,'r11 requires assertions; use ordinary Python')
    work=args.rankfour.resolve()/'work'
    source=lambda n:read(classification_results(args.rankfour)/(n+'-output.json'))
    expected={}
    triangle(work,source,expected)
    index_one(work,source,expected)
    seen=metric_replay(args.rankfour.resolve(),expected)
    require(len(seen)==505, 'terminal census')
    receipt=[{'key':list(k),'QKS_sha256':v} for k,v in sorted(seen.items())]
    if args.receipt:
        args.receipt.write_text(json.dumps(receipt,indent=2)+'\n')
    print(f'{len(receipt)} terminal identities verified; canonical receipt {digest(receipt)}')


if __name__=='__main__':
    main()
