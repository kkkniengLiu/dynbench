"""Exclusive, bounded software/report check with permanent failure receipts."""
from pathlib import Path
from datetime import datetime, timezone
import json
import os
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
revision = 'windows_path_fix_v2' if sys.argv[1:] == ['--windows-path-fix-v2'] else ''
if sys.argv[1:] and not revision:
    raise SystemExit('Unregistered check revision')
prefix = revision + '_' if revision else ''
if revision:
    os.environ['DYNBENCH_TRACE_OUTPUT'] = 'output_v2'
receipt = HERE/f'{prefix}execution_receipt.json'
with receipt.open('x',encoding='utf-8') as f:
    json.dump(dict(status='STARTED',utc=datetime.now(timezone.utc).isoformat(),pid=os.getpid()),f)
started = time.monotonic()
results = []
try:
    for name, command in [('tests',[sys.executable,'-m','unittest','-v','test_policy']),
                          ('replay',[sys.executable,'replay.py'])]:
        with (HERE/f'{prefix}{name}.log').open('x',encoding='utf-8') as log:
            child = subprocess.Popen(command,cwd=HERE,stdout=log,stderr=subprocess.STDOUT)
            try:
                code = child.wait(timeout=120)
            except subprocess.TimeoutExpired:
                print('Hard timeout: terminating this check process only',flush=True)
                child.kill()
                child.wait()
                raise
        results.append(dict(step=name,pid=child.pid,exit_code=code))
        if code:
            raise RuntimeError(f'{name} failed with exit {code}; no retry')
    status,error='COMPLETED',None
except Exception as exc:
    status,error='FAILED_NO_RETRY',repr(exc)
finally:
    record=dict(status=status,error=error,steps=results,elapsed_seconds=time.monotonic()-started,
        executable=sys.executable,utc=datetime.now(timezone.utc).isoformat(),
        analysis_type='software unit tests and saved report inspection only')
    receipt.write_text(json.dumps(record,indent=2),encoding='utf-8')
    print(json.dumps(record,indent=2))
if error:
    sys.exit(1)
