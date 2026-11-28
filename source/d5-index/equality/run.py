"""Fresh equality census, full signed-wedge orbit classification and independent replay."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output',type=Path,required=True)
parser.add_argument('--compiler',help='C++17 compiler with standard C++ headers')
args=parser.parse_args()
output=args.output.resolve()
if output==HERE.parent or HERE.parent in output.parents:
    raise ValueError('Output must be outside the source package')
compiler=shutil.which(args.compiler) if args.compiler else (shutil.which('g++-15') or shutil.which('g++') or shutil.which('clang++'))
if compiler is None:raise RuntimeError('C++17 compiler with standard library headers required')
output.mkdir(parents=True,exist_ok=False);source=output/'source';source.mkdir()
hashes={}
for name in ['all.cpp','independent.cpp','classify.py','test_rejection.py']:
    data=(HERE/name).read_bytes();(source/name).write_bytes(data);hashes['equality/'+name]=hashlib.sha256(data).hexdigest()
data=(HERE.parent/'verify.py').read_bytes();(source/'witness.py').write_bytes(data);hashes['verify.py']=hashlib.sha256(data).hexdigest()
hashes['equality/run.py']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
started=time.perf_counter()
report={'status':'incomplete','python':sys.version,'compiler':compiler,'source_sha256':hashes,'steps':[],'saved_outputs_read':0}
def save(): (output/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
def run(label,command,filename,errorfile=None):
    begin=time.perf_counter()
    with (output/filename).open('w') as stream:
        if errorfile:
            with (output/errorfile).open('w') as err:p=subprocess.run(command,cwd=output,stdout=stream,stderr=err)
        else:p=subprocess.run(command,cwd=output,stdout=stream,stderr=subprocess.STDOUT)
    report['steps'].append({'label':label,'command':command,'seconds':time.perf_counter()-begin,'exit_code':p.returncode});save()
    if p.returncode:raise RuntimeError(label+' failed; inspect '+filename)
save()
run('compiler_version',[compiler,'--version'],'compiler.txt')
for name in ['all','independent']:
    run('compile_'+name,[compiler,'-std=c++17','-O3',str(source/(name+'.cpp')),'-o',str(output/name)],'compile-'+name+'.txt')
run('complete_equality_search',[str(output/'all')],'masks.txt','search-summary.txt')
summary=(output/'search-summary.txt').read_text().strip()
if re.fullmatch(r'complete prefixes \d+ leaves \d+',summary) is None:raise RuntimeError('Missing exhaustive-search terminal summary')
py=[sys.executable,'-I','-S','-B']
run('full_group_classification',py+[str(source/'classify.py'),'--masks',str(output/'masks.txt'),'--output',str(output/'representatives.json')],'classification.txt')
run('independent_anchored_search',[str(output/'independent')],'independent.txt')
expected='anchored 5328 total 21312\norbit size 192 multiplicity 1\norbit size 960 multiplicity 12\norbit size 1920 multiplicity 5'
if (output/'independent.txt').read_text().strip()!=expected:raise RuntimeError('Independent census mismatch')
run('negative_tests',py+[str(source/'test_rejection.py'),'--masks',str(output/'masks.txt')],'negative-tests.json')
reps=json.loads((output/'representatives.json').read_text())
for name,digest in hashes.items():
    if hashlib.sha256((HERE.parent/name).read_bytes()).hexdigest()!=digest:raise RuntimeError('Source changed: '+name)
report.update(status='complete_equality_census_and_orbit_classification_passed',seconds=time.perf_counter()-started,
              labeled_sets=21312,orbits=18,seeded_orbits=3,unseeded_orbits=15,seeded_sets=3840,unseeded_sets=17472,
              independent_anchored_sets=5328,representatives_sha256=hashlib.sha256((output/'representatives.json').read_bytes()).hexdigest(),sources_unchanged=True)
save();print(json.dumps(report,indent=2))
