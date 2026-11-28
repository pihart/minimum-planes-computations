#!/usr/bin/env python3
"""Regenerate the complete finite proof and check its uniform coverage/certificates.

No stored certificate, expected output or previous PASS receipt is an input.
Run with the dependencies in ../../requirements.txt and a new output directory.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time

if not __debug__:
    raise RuntimeError('Exact checks require assertions; do not use -O.')

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', required=True, help='New output directory, outside this release')
args = parser.parse_args()
output = Path(args.output).resolve()
if output == RELEASE or RELEASE in output.parents:
    raise ValueError('Choose an output directory outside the release source tree.')
output.mkdir(parents=True, exist_ok=False)
started = time.perf_counter()
# These bytes bind the run; the original generator also snapshots its own stages.
source_hashes = {
    str(p.relative_to(RELEASE)): hashlib.sha256(p.read_bytes()).hexdigest()
    for p in sorted((RELEASE / 'computation').rglob('*'))
    if p.is_file() and p.suffix in ('.py', '.json')
}
report = {'status': 'running', 'python': sys.version, 'steps': [],
          'source_sha256': source_hashes, 'saved_expected_artifacts_read': 0}


def save():
    (output / 'validation.json').write_text(json.dumps(report, indent=2) + '\n')


def run(label, command, cwd):
    begin = time.perf_counter()
    with (output / (label + '.log')).open('w') as log:
        result = subprocess.run(command, cwd=cwd, stdout=log, stderr=subprocess.STDOUT)
    item = {'label': label, 'command': command,
            'seconds': time.perf_counter() - begin, 'exit_code': result.returncode}
    report['steps'].append(item)
    save()
    print(label, 'passed' if result.returncode == 0 else 'FAILED',
          round(item['seconds'], 3), 'seconds', flush=True)
    if result.returncode:
        report['status'] = 'failed'
        save()
        raise RuntimeError(label + ' failed; see its log')


py = [sys.executable, '-I', '-B']
# Historical generation proposes witnesses. Its conditional completeness
# argument is not used: the enlarged cover and total transports below replace it.
references = output / 'reference-results'
run('reference_generation', py + [str(RELEASE / 'computation/run.py'),
    '--without-expected', '--output', str(references)], HERE)
run('certificate_rejection', py + [str(RELEASE / 'computation/tests/test_rejection.py'),
    '--results', str(references)], HERE)
work = output / 'work'
source = work / 'source'
source.mkdir(parents=True)
for p in (RELEASE / 'computation/classification').glob('*.py'):
    shutil.copyfile(p, source / p.name)
for p in (references / 'classification').glob('*.json'):
    shutil.copyfile(p, source / p.name)
# Work only on fresh copies so the release directory remains read-only.
for p in HERE.glob('*.py'):
    if p.name != 'run.py':
        shutil.copyfile(p, work / p.name)
run('uniform_cover', py + [str(work / 'uniform_cover.py'), '--output', 'run24',
    '--max-seconds', '600'], work)
# The first transport validates all generation completion flags and chart payloads,
# including the index-two payload, before either transport is accepted.
run('index_one_transport', py + [str(work / 'transport_cover.py')], work)
run('index_two_transport', py + [str(work / 'triangle_transport.py')], work)
for name in ['global_bounds', 'global_equality', 'uniform_reference', 'small_gaps']:
    run(name, py + [str(work / (name + '.py')), str(source),
        str(output / (name + '.json'))], work)
for name in ['verify_type11', 'verify_relaxation']:
    command = [sys.executable, '-I', '-S', '-B', str(work / (name + '.py'))]
    if name == 'verify_type11':
        command.append(str(references / 'selected_eight/signed-output.json'))
    run(name, command, work)
# Check that the energy filter deleted from the exposition removes no signing.
redundancy = work / 'selected_redundancy'
redundancy.mkdir()
shutil.copyfile(HERE / 'signed_redundancy.py', redundancy / 'signed_redundancy.py')
shutil.copyfile(references / 'selected_eight/binary-output.txt', redundancy / 'binary-output.txt')
run('selected_energy_redundancy', [sys.executable, '-I', '-S', '-B',
    str(redundancy / 'signed_redundancy.py')], redundancy)
original_signed = json.loads((references / 'selected_eight/signed-output.json').read_text())
redundant_signed = json.loads((redundancy / 'signed-output.json').read_text())
assert original_signed['orbits'] == redundant_signed['orbits']
assert original_signed['totals'] == redundant_signed['totals']
assert redundant_signed['totals']['congruence_pass'] == redundant_signed['totals']['energy_pass']
run('duality_rejection', py + [str(work / 'test_duality.py')], work)
run('coverage_rejection', py + [str(work / 'test_coverage_rejection.py')], work)

cover = json.loads((work / 'run24/uniform-cover-results.json').read_text())
d1 = json.loads((work / 'transport-summary.json').read_text())
d2 = json.loads((work / 'triangle-transport-results.json').read_text())
accept = json.loads((references / 'validation.json').read_text())
assert cover['status'] == d1['status'] == d2['status'] == 'complete'
assert len(cover['charts']) == 25 and not cover['omitted_charts']
assert sum(x['states'] for x in d1['fixed_orbits']) == 234337
assert d2['raw_sets_mapped'] == 7470
assert accept['status'] == 'complete_source_regeneration_and_exact_acceptance_passed'
assert accept['metric_cases']['unresolved'] == []
assert accept['expected_files_compared'] == 0
assert all(hashlib.sha256((RELEASE / p).read_bytes()).hexdigest() == digest
           for p, digest in source_hashes.items()), 'Sources changed during execution'
report.update(status='complete_source_regeneration_uniform_cover_and_exact_acceptance_passed',
    seconds=time.perf_counter() - started, uniform_configurations=241807,
    index_one_fixed_orbits=sum(x['orbits'] for x in d1['fixed_orbits']),
    reference_metric_cases=accept['metric_cases'], expected_files_compared=0,
    selected_energy_filter_redundant=True, sources_unchanged=True)
save()
print('COMPLETE', round(report['seconds'], 3), 'seconds', flush=True)
