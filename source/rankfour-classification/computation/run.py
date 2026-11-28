#!/usr/bin/env python3
"""Regenerate the finite proof with integrated exact acceptance checks.

No expected result is copied into a generation directory. Optional comparisons
are a regression check, not a substitute for the generators' exact arithmetic.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
from importlib.metadata import version

ROOT = Path(__file__).resolve().parent


def mathematical_content(value):
    """Remove descriptive and timing metadata, leaving all mathematical fields."""
    if isinstance(value, dict):
        return {k: mathematical_content(v) for k, v in value.items()
                if k not in ('scope', 'elapsed_seconds')}
    if isinstance(value, list):
        return [mathematical_content(v) for v in value]
    return value


def comparison_signature(name, obj):
    """Compare coverage for numerical proposals; full data for discrete stages.

Each proposal-producing program has already checked its witness with exact
arithmetic. Valid rational witnesses can differ across numerical libraries.
"""
    if name in ('nuclear-certificates.json', 'weighted-certificates.json'):
        return (sorted((x['orbit'], x['index']) for x in obj['certificates']),
                sorted(obj['remaining']))
    if name in ('config-662-two-sided-output.json', 'full-cover-two-sided-output.json'):
        return sorted((x['chart'], x['size'], x['representative'])
                      for x in obj['cases'] if x['status'] == 'exact_excluded')
    if name == 'chart659-two-sided-v4-output.json':
        return sorted(x['representative'] for x in obj['cases'])
    if name == 'canonical-residual-reference-output.json':
        return sorted((x['chart'], x['size'], x['representative']) for x in obj['cases'])
    if name == 'triangle-residual-reference-output.json':
        return sorted((x['size'], x['rep'], x['exclusion']) for x in obj['records'])
    return mathematical_content(obj)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def run(args):
    if not __debug__:
        raise RuntimeError('Exact checks use assertions: do not run Python with -O.')
    output = Path(args.output).resolve()
    if output.exists():
        raise ValueError('Output directory must not exist; choose a new directory.')
    if ROOT == output or ROOT in output.parents:
        raise ValueError('Choose an output directory outside the computation source tree.')
    started = time.perf_counter()
    stage_bytes = (ROOT / 'stages.json').read_bytes()
    stages = json.loads(stage_bytes)
    sources = {'run.py': (ROOT / 'run.py').read_bytes(), 'stages.json': stage_bytes}
    for family, items in stages.items():
        for stage in items:
            name = family + '/' + stage['script']
            sources[name] = (ROOT / name).read_bytes()
    targets = {}
    if not args.without_expected:
        for family, items in stages.items():
            for stage in items:
                name = stage['output']
                if stage['compare']:
                    assert name, 'A comparison stage must name an output'
                    targets[family + '/' + name] = (ROOT / 'expected' / family / name).read_bytes()
    timings = []
    env = os.environ.copy()
    env['PYTHONNOUSERSITE'] = '1'
    env.pop('PYTHONPATH', None)
    env.pop('PYTHONHOME', None)
    env.pop('PYTHONOPTIMIZE', None)
    with tempfile.TemporaryDirectory(prefix='rankfour-generation-') as temporary:
        base = Path(temporary)
        for family, items in stages.items():
            work = base / family
            work.mkdir()
            # At this point each generator receives source alone.
            for stage in items:
                name = family + '/' + stage['script']
                (work / stage['script']).write_bytes(sources[name])
            for stage in items:
                begin = time.perf_counter()
                command = [sys.executable, '-B', '-s', '-E', str(work / stage['script']), *stage['arguments']]
                proc = subprocess.run(command, cwd=work, env=env, text=True, capture_output=True)
                if proc.returncode:
                    diagnostic = (proc.stdout + proc.stderr).replace(str(base), '<generation>')
                    raise RuntimeError(stage['script'] + ' failed:\n' + diagnostic)
                if stage['script'] == 'check_binary_quadric.py':
                    (work / stage['output']).write_text(proc.stdout)
                name = stage['output']
                if name:
                    actual_bytes = (work / name).read_bytes()
                    target = targets.get(family + '/' + name)
                    if target is not None:
                        if name.endswith('.json'):
                            assert comparison_signature(name, json.loads(actual_bytes)) == comparison_signature(name, json.loads(target)), name
                        else:
                            assert actual_bytes == target, name
                timings.append({'family': family, 'script': stage['script'],
                                'generation_and_acceptance_seconds': time.perf_counter() - begin})
                print(f"PASS {family}/{stage['script']}", flush=True)
        selected = base / 'selected_eight'
        signed = json.loads((selected / 'signed-output.json').read_text())
        assert signed['totals'] == {'assignments': 55552, 'congruence_pass': 5314,
                                   'energy_pass': 5314, 'relation_pass': 2120, 'survivor_count': 688}
        nuclear = json.loads((selected / 'nuclear-certificates.json').read_text())
        weighted = json.loads((selected / 'weighted-certificates.json').read_text())
        assert len(nuclear['certificates']) == 644
        assert len(weighted['certificates']) == 38 and len(weighted['remaining']) == 6
        assert {x[0] for x in weighted['remaining']} == {7, 11, 36}
        ledger = json.loads((base / 'classification' / 'metric-coverage-output.json').read_text())
        assert ledger['status'] == 'complete_finite_metric_case_coverage'
        assert ledger['final_cover_cases'] == 469 and ledger['exact_excluded'] == 468
        assert len(ledger['identified_cases']) == 1 and not ledger['unresolved']
        for family, items in stages.items():
            for stage in items:
                name = family + '/' + stage['script']
                assert (base / name).read_bytes() == sources[name], name
        assert all((ROOT / name).read_bytes() == data for name, data in sources.items()), 'Source changed during execution'
        # Write only public mathematical outputs, portable reports and relative names.
        output.mkdir(parents=True)
        for family in stages:
            (output / family).mkdir()
            for path in sorted((base / family).iterdir()):
                if path.suffix == '.json':
                    data = mathematical_content(json.loads(path.read_text()))
                    (output / family / path.name).write_text(json.dumps(data, indent=2) + '\n')
                elif path.name == 'binary-output.txt':
                    (output / family / path.name).write_bytes(path.read_bytes())
    report = {
        'status': 'complete_source_regeneration_and_exact_acceptance_passed',
        'expected_comparison_enabled': not args.without_expected,
        'expected_files_compared': len(targets),
        'source_sha256': {name: digest(data) for name, data in sorted(sources.items())},
        'expected_sha256': {name: digest(data) for name, data in sorted(targets.items())},
        'source_snapshot_verified_unchanged': True,
        'python_version': '.'.join(map(str, sys.version_info[:3])),
        'packages': {name: version(name) for name in ('numpy', 'scipy', 'sympy', 'mpmath')},
        'stages': timings,
        'total_generation_and_acceptance_seconds': time.perf_counter() - started,
        'timing_scope': 'Generation and exact acceptance are interleaved; package installation is excluded.',
        'metric_cases': {'covered': 469, 'excluded': 468, 'identified': ledger['identified_cases'], 'unresolved': []},
        'selected_eight': {'binary_families': 282100, 'binary_orbits': 36, 'sign_choices': 55552, 'necessary_survivors': 688,
                           'unweighted_exclusions': 644, 'weighted_exclusions': 38, 'remaining': weighted['remaining']}}
    (output / 'validation.json').write_text(json.dumps(report, indent=2) + '\n')
    print('PASS complete coverage: 469 cases, 468 exclusions, one identification, zero unresolved.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, help='New output directory outside the computation source tree')
    parser.add_argument('--without-expected', action='store_true', help='Do not read any saved expected results; all exact checks and coverage assertions still run')
    run(parser.parse_args())
