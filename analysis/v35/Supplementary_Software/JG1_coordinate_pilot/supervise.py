import os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.append('/home/liukaining/dynbench_a2_resume_20261008/runtime_v2')
from production import child,put
def main():
 cell=ROOT/'supervision';cell.mkdir(exist_ok=False)
 put(ROOT/'started.json',dict(pid=os.getpid(),time=time.time(),max_workers=4,hard_seconds=14400))
 env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',CUDA_VISIBLE_DEVICES='')
 try:
  child([sys.executable,'-B','-u',str(ROOT/'run.py')],cell,env,'pilot',14400)
  put(ROOT/'supervisor_complete.json',dict(time=time.time(),status='PILOT_EXITED_ZERO'))
 except Exception:
  put(ROOT/'supervisor_failed.json',dict(status='STOPPED_NO_RETRY',error=traceback.format_exc(),time=time.time()));raise
if __name__=='__main__':main()
