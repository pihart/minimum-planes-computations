#!/usr/bin/env python3
"""Input-acceptance hardening tests for the uniform transport gate."""
from pathlib import Path
import tempfile,shutil,json,subprocess,sys,gzip,time
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parent;results=[];started=time.perf_counter()
for case in ['global_partial','omitted_chart','chart_partial','missing_chart','corrupt_layer','disabled_assertions']:
 with tempfile.TemporaryDirectory(prefix='uniform-negative-',dir=ROOT) as td:
  p=Path(td);shutil.copyfile(ROOT/'transport_cover.py',p/'transport_cover.py');(p/'source').symlink_to(ROOT/'source',target_is_directory=True);shutil.copytree(ROOT/'run24',p/'run24')
  meta=p/'run24/uniform-cover-results.json';r=json.loads(meta.read_text())
  if case=='global_partial':r['status']='resource_limit'
  elif case=='omitted_chart':r['omitted_charts']=[[656,0]]
  elif case=='chart_partial':r['charts'][0]['layers'][-1]['complete']=False
  elif case=='missing_chart':(p/'run24'/r['charts'][0]['data_file']).unlink()
  elif case=='corrupt_layer':
   f=p/'run24'/r['charts'][0]['data_file'];d=json.load(gzip.open(f,'rt'));d['layers'][0]['sets'].pop()
   with gzip.open(f,'wt') as out:json.dump(d,out)
  meta.write_text(json.dumps(r))
  cmd=[sys.executable,'-I','-B']+(['-O'] if case=='disabled_assertions' else [])+[str(p/'transport_cover.py')]
  q=subprocess.run(cmd,capture_output=True,text=True,cwd=p);assert q.returncode!=0,(case,q.stdout,q.stderr)
  results.append({'case':case,'exit_code':q.returncode,'last_error':q.stderr.splitlines()[-1]});print(case,'rejected')
(ROOT/'rejection-results.json').write_text(json.dumps({'status':'all_invalid_inputs_rejected','cases':results,'seconds':time.perf_counter()-started},indent=2)+'\n')
