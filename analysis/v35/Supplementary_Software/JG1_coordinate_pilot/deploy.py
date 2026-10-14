import json,shutil,subprocess
from pathlib import Path
HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]
SOURCE=PROJECT/'submission_NMI/submission_ready_20261008_nmi_v18/Supplementary_Software/repository/dynbench'
REMOTE='/home/liukaining/dynbench_joint_gate_coordinate_pilot_20261009'
bundle=HERE/'scorer/dynbench';bundle.mkdir(parents=True,exist_ok=False)
for p in SOURCE.rglob('*.py'):
 dest=bundle/p.relative_to(SOURCE);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
for name in ('policy.py','test_policy.py'):shutil.copyfile(PROJECT/'audits/complete_gate_trace_20261007'/name,HERE/name)
def ssh(code):
 r=subprocess.run(['ssh','-o','BatchMode=yes','cylab-4gpu','python3','-'],input=code,text=True,capture_output=True,encoding='utf-8',timeout=90)
 assert r.returncode==0,r.stderr
 return r.stdout
print(ssh('from pathlib import Path\np=Path('+repr(REMOTE)+')\np.mkdir(exist_ok=False)\nprint(p)'))
subprocess.run(['scp','-r',*[str(p) for p in HERE.iterdir() if p.is_dir() or p.suffix in ('.py','.md')],'cylab-4gpu:'+REMOTE+'/'],check=True,timeout=90)
out=ssh("""
import json,os,subprocess,time
from pathlib import Path
p=Path(%r)
with (p/'supervisor.log').open('x') as f:
 cmd=['/mnt/sdb1/liukaining/lockbox36_model_eval_v1/runtime/envs/mdgen/bin/python','-B','-u',str(p/'supervise.py')]
 proc=subprocess.Popen(cmd,cwd=p,stdin=subprocess.DEVNULL,stdout=f,stderr=subprocess.STDOUT,start_new_session=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
print(json.dumps(dict(pid=proc.pid,command=cmd,time=time.time())))
"""%REMOTE)
with (HERE/'deployment_receipt.json').open('x',encoding='utf-8') as f:f.write(out)
print(out)
