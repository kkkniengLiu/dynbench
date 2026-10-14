"""Bounded sequential CPU correction chain; no retries and no GPU access."""
import argparse,hashlib,json,os,subprocess,sys,time
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
CODE=ROOT/'audits/time_contract_20260918'

def dump(p,x):
    with p.open('x') as f:json.dump(x,f,indent=2)

def run(label,command,timeout):
    folder=ROOT/'receipts'/label;folder.mkdir(parents=True,exist_ok=False)
    start=time.time();env=dict(os.environ,OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',CUDA_VISIBLE_DEVICES='')
    with (folder/'execution.log').open('x') as log:
        child=subprocess.Popen(command,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
        dump(folder/'process.json',dict(pid=child.pid,supervisor=os.getpid(),command=command,started=start))
        try:code=child.wait(timeout=timeout);status='EXITED'
        except subprocess.TimeoutExpired:
            child.terminate()
            try:child.wait(timeout=10)
            except subprocess.TimeoutExpired:child.kill();child.wait()
            code=child.returncode;status='TIMEOUT'
    dump(folder/'receipt.json',dict(status=status,exit_code=code,seconds=time.time()-start))
    if code:raise RuntimeError(f'{label}: {status}, exit {code}; not retried')

def main(a):
    with (ROOT/'dispatch.lock').open('x') as f:f.write(str(os.getpid()))
    paths=[p for d in (ROOT/'dynbench',CODE) for p in sorted(d.rglob('*')) if p.is_file() and p.suffix in ('.py','.md')]
    dump(ROOT/'manifest.json',dict(started=time.time(),host_partition=a.partition,
        source_hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},gpu=False))
    py=sys.executable
    run('tests',[py,'-m','unittest','discover','-s','tests','-p','test_time_grid.py','-v'],120)
    if a.partition=='8gpu':
        common='/data/hdd/liukaining/lockbox36_scoring_v1/assembled_pbc_v2_all'
        run('common',[py,str(CODE/'run_corrected.py'),'--mode','common','--inputs',common,'--out',str(ROOT/'common')],1800)
        run('verify_common',[py,str(CODE/'verify_corrected.py'),str(ROOT/'common')],1800)
    run('native',[py,str(CODE/'run_corrected.py'),'--mode','native','--inputs','/home/liukaining/dynbench_fast_20260914',
        '--out',str(ROOT/'native'),'--expected-proteins','33' if a.partition=='8gpu' else '3'],1800)
    run('verify_native',[py,str(CODE/'verify_corrected.py'),str(ROOT/'native')],1800)
    if a.partition=='8gpu':
        run('protocol',[py,str(CODE/'run_corrected.py'),'--mode','protocol','--inputs',common,'--out',str(ROOT/'protocol')],7200)
    dump(ROOT/'chain_complete.json',dict(status='EVENTS_VERIFIED_PROTOCOL_PENDING_AUDIT',finished=time.time()))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--partition',choices=['8gpu','4gpu'],required=True);main(p.parse_args())
