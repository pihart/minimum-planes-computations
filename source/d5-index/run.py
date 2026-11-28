"""Compile and execute the complete D5 minimum-bivector index proof from source."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', required=True, type=Path, help='New directory outside the source package')
parser.add_argument('--compiler', help='C++17 compiler executable (defaults to clang++ or g++)')
args = parser.parse_args()
output = args.output.resolve()
if output == HERE or HERE in output.parents:
    raise ValueError('Output must be outside the source package')
compiler = shutil.which(args.compiler) if args.compiler else (shutil.which('clang++') or shutil.which('g++'))
if compiler is None:
    raise RuntimeError('A C++17 compiler (clang++ or g++) is required')
output.mkdir(parents=True, exist_ok=False)
source = output / 'source'
source.mkdir()
files = ['search.cpp', 'verify.py', 'test_rejection.py']
hashes = {}
for name in files:
    data = (HERE / name).read_bytes()
    (source / name).write_bytes(data)
    hashes[name] = hashlib.sha256(data).hexdigest()
hashes['run.py'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
started = time.perf_counter()
report = {'status': 'incomplete', 'python': sys.version, 'source_sha256': hashes,
          'compiler': compiler, 'steps': [], 'saved_outputs_read': 0}


def save():
    (output / 'validation.json').write_text(json.dumps(report, indent=2) + '\n')


def run(label, command, filename):
    begin = time.perf_counter()
    with (output / filename).open('w') as stream:
        result = subprocess.run(command, cwd=output, stdout=stream, stderr=subprocess.STDOUT)
    report['steps'].append({'label': label, 'command': command,
                            'seconds': time.perf_counter() - begin, 'exit_code': result.returncode})
    save()
    if result.returncode:
        raise RuntimeError(label + ' failed; see ' + filename)


save()
run('compiler_version', [compiler, '--version'], 'compiler.txt')
run('compile', [compiler, '-std=c++17', '-O3', str(source / 'search.cpp'), '-o', str(output / 'search')], 'compile.txt')
run('exhaustive_search', [str(output / 'search')], 'search.txt')
run('independent_witness_check', [sys.executable, '-I', '-S', '-B', str(source / 'verify.py'),
                                '--search-output', str(output / 'search.txt')], 'witness.json')
run('negative_tests', [sys.executable, '-I', '-S', '-B', str(source / 'test_rejection.py'),
                       '--search-output', str(output / 'search.txt')], 'tests.json')
witness = json.loads((output / 'witness.json').read_text())
for name, digest in hashes.items():
    if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != digest:
        raise RuntimeError('Source changed during execution: ' + name)
report.update(status='complete_exhaustion_and_witness_checks_passed',
              seconds=time.perf_counter() - started, maximum_index=witness['maximum_index'],
              maximum_ambient_determinant=witness['maximum_ambient_determinant'],
              prefixes=witness['prefixes'], leaves=witness['leaves'], sources_unchanged=True)
save()
print(json.dumps(report, indent=2))
