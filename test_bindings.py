#!/usr/bin/env python3
"""Mutation checks on the actual triangular records and terminal consumer interface."""
import copy
import sys
from pathlib import Path
from unittest.mock import patch

import verify_bindings as v


def reject(description, call):
    try:
        call()
    except ValueError as error:
        print(description, 'rejected:', error)
        return
    raise AssertionError('accepted mutation: '+description)


def main(root):
    work=root/'work'
    triangle=v.read(v.classification_results(root)/'triangle-full-cover-output.json')
    report=v.read(work/'triangle-transport-results.json')
    records=triangle['layers'][0]['equivalence']['representative_sets']
    rows=records[0]['twice_vectors']
    rows[0],rows[1]=rows[1],rows[0]
    reject('transposed coordinate rows',lambda:v.triangle(work,lambda n:triangle,{}))
    rows[0],rows[1]=rows[1],rows[0]

    path=work/'triangle-transport-results.json'
    label=report['layers'][0]['metric_representative_for_each_uniform_set']
    j=next(j for j,k in enumerate(label) if k!=label[0])
    label[0],label[j]=label[j],label[0]
    original=v.read
    with patch.object(v,'read',lambda p: report if p==path else original(p)):
        reject('swapped transport assignments',lambda:v.triangle(work,lambda n:triangle,{}))

    forest = original(work/'transport-cover-results.json.gz')
    fixed_map = work/'fixed-map-656-0-10.json.gz'
    payload = original(fixed_map)
    first, second = payload['orbit_edges'][:2]
    first[1], second[1] = second[1], first[1]
    with patch.object(v,'read',lambda p: payload if p==fixed_map else original(p)):
        reject('swapped index-one orbit edges',lambda:v.verify_index_one_forest(work,forest))

    expected={}
    v.triangle(work,lambda n:triangle,expected)
    a,b=list(expected)[:2]
    Q,K,S=expected[a]
    altered=copy.deepcopy(Q)
    altered[1][1]+=1
    reject('changed pairing',lambda:v.bind_metric_key({},expected,a,altered,K,S))
    reject('changed lattice',lambda:v.bind_metric_key({},expected,a,Q,not K,S))
    reject('swapped representative payload',lambda:v.bind_metric_key({},expected,b,Q,K,S))
    reject('duplicate certificate key',lambda:v.bind_metric_key({a:''},expected,a,Q,K,S))
    missing=dict(expected)
    missing.pop(a)
    reject('missing certificate key',lambda:v.complete_keys(missing,expected))
    missing[(0,0,0)]=expected[a]
    reject('same-count key substitution',lambda:v.complete_keys(missing,expected))


if __name__=='__main__':
    main(Path(sys.argv[1]))
