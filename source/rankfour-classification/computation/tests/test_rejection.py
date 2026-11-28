"""Reject corrupted exact witnesses and incomplete case coverage.

Run after run.py, supplying its generated result directory. These tests invoke
actual acceptance code; they do not infer correctness from expected-file hashes.
"""
from pathlib import Path
import argparse
import ast
from fractions import Fraction
import sympy
import copy
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / 'selected_eight' / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def rejected(function, *args):
    try:
        function(*args)
    except AssertionError:
        return
    raise AssertionError('Corrupted mathematical witness was accepted')


def main(results):
    if not __debug__:
        raise RuntimeError('Do not disable assertions with -O.')
    results = Path(results).resolve()
    signed = json.loads((results / 'selected_eight/signed-output.json').read_text())
    matrices = {(o['orbit'], i): x['matrix'] for o in signed['orbits']
                for i, x in enumerate(o['survivors'])}
    nuclear = load('nuclear_certificates')
    weighted = load('weighted_certificates')
    c = json.loads((results / 'selected_eight/nuclear-certificates.json').read_text())['certificates'][0]
    B = matrices[c['orbit'], c['index']]
    nuclear.verify(B, c)
    broken = copy.deepcopy(c)
    broken['numerator'][0][1] += 1
    rejected(nuclear.verify, B, broken)
    broken = copy.deepcopy(c)
    n = len(B)
    broken['numerator'] = [[2 * c['denominator'] * int(i == j) for j in range(n)] for i in range(n)]
    rejected(nuclear.verify, B, broken)
    c = json.loads((results / 'selected_eight/weighted-certificates.json').read_text())['certificates'][0]
    B = matrices[c['orbit'], c['index']]
    weighted.verify(B, c)
    broken = copy.deepcopy(c)
    broken['diagonal'] = [0] * len(B)
    rejected(weighted.verify, B, broken)
    broken = copy.deepcopy(c)
    broken['trace_numerator'] += 1
    rejected(weighted.verify, B, broken)
    # Load the actual pure acceptance functions without running the numerical search.
    source = ROOT / 'classification/full_cover_two_sided.py'
    tree = ast.parse(source.read_text())
    functions = [node for node in tree.body if isinstance(node, ast.FunctionDef)
                 and node.name in ('detint', 'quad', 'verify_case')]
    assert len(functions) == 3
    namespace = {'F': Fraction, 's': sympy}
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(source), 'exec'), namespace)
    record = next(x for x in json.loads((results / 'classification/full-cover-two-sided-output.json').read_text())['cases']
                  if x['status'] == 'exact_excluded' and x['family'] == 'canonical')
    charts = json.loads((results / 'classification/canonical-full-cover-output.json').read_text())['charts']
    chart = next(x for x in charts if x['chart'][0] == record['chart'])
    layer = next(x for x in chart['layers'] if x['extra_count'] + 6 == record['size'])
    vectors = layer['equivalence']['representative_sets'][record['representative']]['vectors']
    vectors = [list(map(Fraction, v)) for v in vectors]
    verify_case = namespace['verify_case']
    verify_case(record, chart['B'], vectors)
    broken = copy.deepcopy(record)
    broken['upper_matrix_numerator'][0][0] = -abs(broken['upper_matrix_numerator'][0][0]) - 1
    rejected(verify_case, broken, chart['B'], vectors)
    broken = copy.deepcopy(record)
    broken['lower_certificate']['terms'][0]['weight'] = '-1'
    rejected(verify_case, broken, chart['B'], vectors)
    # Both actual acceptance routines must reject invalid denominator signs.
    split = [[int(abs(i-j) == 3) for j in range(6)] for i in range(6)]
    basis = [[Fraction(i == j) for j in range(6)] for i in range(6)]
    invalid = {
        'family': 'canonical',
        'upper_matrix_numerator': [[2 * int(i == j) for j in range(6)] for i in range(6)],
        'upper_denominator': -1, 'upper_bound': '-2',
        'lower_certificate': {'equalities': [], 'bound': '1', 'terms': [
            {'kind': 'psd', 'weight': '1/4', 'sign': 1, 'v': [1,0,0,1,0,0]},
            {'kind': 'psd', 'weight': '1/4', 'sign': -1, 'v': [1,0,0,-1,0,0]}]}}
    for filename in ('full_cover_two_sided.py', 'config_662_two_sided_check.py'):
        source = ROOT / 'classification' / filename
        tree = ast.parse(source.read_text())
        functions = [node for node in tree.body if isinstance(node, ast.FunctionDef)
                     and node.name in ('detint', 'quad', 'verify_case')]
        assert len(functions) == 3
        namespace = {'F': Fraction, 's': sympy}
        exec(compile(ast.Module(body=functions, type_ignores=[]), str(source), 'exec'), namespace)
        # A valid generated certificate still passes each shared contract.
        namespace['verify_case'](record, chart['B'], vectors)
        for denominator in (-1, 0):
            broken = copy.deepcopy(invalid)
            broken['upper_denominator'] = denominator
            rejected(namespace['verify_case'], broken, split, basis)
    # The exact ledger must reject a missing certificate/case binding.
    with tempfile.TemporaryDirectory(prefix='rankfour-rejection-') as tmp:
        work = Path(tmp)
        for source in (results / 'classification').glob('*.json'):
            shutil.copyfile(source, work / source.name)
        shutil.copyfile(ROOT / 'classification/metric_coverage_check.py', work / 'metric_coverage_check.py')
        command = [sys.executable, '-B', '-s', '-E', str(work / 'metric_coverage_check.py')]
        accepted = subprocess.run(command, cwd=work, capture_output=True)
        assert accepted.returncode == 0, accepted.stderr.decode()
        path = work / 'full-cover-two-sided-output.json'
        data = json.loads(path.read_text())
        data['cases'].pop()
        path.write_text(json.dumps(data))
        failed = subprocess.run(command, cwd=work, capture_output=True)
        assert failed.returncode != 0 and b'AssertionError' in failed.stderr
    print('PASS: valid witnesses accepted; six corrupted witnesses, four invalid-denominator inputs, and one incomplete case ledger rejected.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', required=True)
    main(parser.parse_args().results)
