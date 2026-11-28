"""Reject incomplete equality input, malformed masks and disabled checks."""
from pathlib import Path
import argparse
import json
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--masks', type=Path, required=True)
args = parser.parse_args()
lines = args.masks.read_text().splitlines()
cases = {'truncated': lines[:-1], 'duplicate': lines[:-1]+lines[:1],
         'wrong_cardinality': ['1']+lines[1:], 'out_of_range': [str(1<<40)]+lines[1:],
         'malformed': ['not-an-integer']+lines[1:], 'disabled_assertions': lines}
results=[]
for name, data in cases.items():
    with tempfile.TemporaryDirectory(prefix='d5-equality-negative-') as tmp:
        root=Path(tmp);source=root/'masks.txt';source.write_text('\n'.join(data)+'\n')
        cmd=[sys.executable,'-I','-S','-B']+(['-O'] if name=='disabled_assertions' else [])
        cmd += [str(HERE/'classify.py'),'--masks',str(source),'--output',str(root/'representatives.json')]
        p=subprocess.run(cmd,capture_output=True,text=True)
        if p.returncode==0:raise RuntimeError('Invalid input accepted: '+name)
        results.append({'case':name,'rejected':True})
print(json.dumps({'status':'passed','cases':results},indent=2))
