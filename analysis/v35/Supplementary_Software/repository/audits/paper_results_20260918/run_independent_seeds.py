"""New seeds in isolated output roots; never edits original frozen production."""
import argparse,hashlib,json,os,shutil,signal,subprocess,sys,time
from pathlib import Path
BASE=Path('/mnt/sdb1/liukaining/lockbox36_model_eval_v1')
HERE=Path(__file__).resolve().parent
OUT=HERE/'independent_seeds_v1'
DEEP=('11WX_1','26BH_1','9HQW_1','9KVU_1','9LOK_1','9RWW_1','9V62_1')
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def dump(p,x):
    with Path(p).open('x') as f:json.dump(x,f,indent=2,allow_nan=False)
def setup(model,name,seed,cell,gpu):
    ename={'confrover':'confrover2','mdgen':'mdgen','biokinema':'biokinema'}[model]
    ep=BASE/'runtime/envs'/ename;repo=BASE/'runtime/repos'/model;py=ep/'bin/python'
    output=cell/'output';output.mkdir()
    env=dict(os.environ,CUDA_VISIBLE_DEVICES=str(gpu),PYTHONHASHSEED=str(seed),OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',HF_HUB_OFFLINE='1',TRANSFORMERS_OFFLINE='1',WANDB_MODE='offline',XLA_PYTHON_CLIENT_PREALLOCATE='false')
    env['PATH']=str(ep/'bin')+':'+env['PATH'];env['PYTHONPATH']=str(repo)
    assets=BASE/'assets';inp=BASE/'inputs';contract=json.loads((BASE/'contract/MODEL_CONTRACT_v1.json').read_text())['models'][model]
    if model=='confrover':
        source=BASE/'cache/confrover'/name;cache=cell/'cache';shutil.copytree(source,cache)
        weight=assets/'confrover/confrover_base_20m_v1_0.pt';inputfile=inp/'confrover/jobs'/f'{name}.json'
        cmd=[str(ep/'bin/confrover'),'generate','--job_config',str(inputfile),'--output',str(output),'--model',str(weight),'--seed',str(seed),'--diffusion_steps',str(contract['diffusion_steps']),'--num_workers','1','--batch_size','1','--num_data_workers','1','--cache_dir',str(assets/'confrover'),'--msa_root',str(cache/'msa'),'--folding_repr',str(cache/'folding_repr')]
    elif model=='mdgen':
        weight=assets/'mdgen/atlas.ckpt';inputfile=inp/'mdgen/data'/f'{name}_i40.npy'
        cmd=[str(py),str(BASE/'contract/mdgen_seeded_inference.py'),'--seed',str(seed),'--upstream-script',str(repo/'sim_inference.py'),'--sim_ckpt',str(weight),'--data_dir',str(inp/'mdgen/data'),'--suffix','_i40','--split',str(inp/'mdgen/split.csv'),'--pdb_id',name,'--num_frames','250','--num_rollouts','1','--xtc','--out_dir',str(output)]
    else:
        source=BASE/'outputs/biokinema'/name/'biokinema_data'
        shutil.copytree(source,output/'biokinema_data')
        init=cell/'init'/name;init.mkdir(parents=True)
        inputfile=inp/'biokinema/init'/name/'start_00.pdb';shutil.copyfile(inputfile,init/'start_00.pdb')
        weight=assets/'biokinema/BioKinema_CATH+octapeptide_beta0.25.pt'
        env.update(BIOKINEMA_ATLAS_ROOT=str(output/'biokinema_data'),USE_DEEPSPEED_EVO_ATTTENTION='false',LAYERNORM_TYPE='fast_layernorm',BIOKINEMA_ROOT=str(repo),CUDA_HOME='/usr/local/cuda-12.8',CUTLASS_PATH=str(assets/'confrover/cutlass'),BIOKINEMA_DATA_ROOT=str(assets/'biokinema/ccd_cache'))
        cmd=['bash',str(repo/'experiments/kinetics_thermo/run_inference.sh'),'--checkpoint',str(weight),'--init_pdb_dir',str(cell/'init'),'--output_dir',str(output),'--beta','0.25','--n_sample','5','--coarse_frame_num','101','--coarse_interval','10','--w_g','100','--history_t','0.0','--n_step','20','--n_cycle','10','--lambda','1.75','--eta','1.5','--seed',str(seed),'--gpus',str(gpu),'--biokinema_root',str(repo),'--python',str(py)]
    assert py.is_file() and inputfile.is_file() and weight.is_file()
    dump(cell/'command.json',dict(command=cmd,cwd=str(repo),seed=seed,gpu=gpu,input_path=str(inputfile),input_sha256=sha(inputfile),weight_path=str(weight),weight_sha256=sha(weight),original_contract_sha256=sha(BASE/'contract/MODEL_CONTRACT_v1.json')))
    return cmd,repo,env,py
def main(model,gpu,preflight=False):
    import fcntl
    lock=(HERE/f'gpu{gpu}_independent_seeds.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    used=int(subprocess.check_output(['nvidia-smi',f'--id={gpu}','--query-gpu=memory.used','--format=csv,noheader,nounits'],text=True).strip());assert used<100,used
    items=json.loads((BASE/'contract/frozen_inputs/input_manifest.json').read_text())['items']
    items=[i for i in items if model!='biokinema' or i['candidate_id'] in DEEP]
    items=sorted(items,key=lambda i:i['candidate_id']);assert len(items)==(7 if model=='biokinema' else 36)
    lane=OUT/model;lane.mkdir(parents=True,exist_ok=False)
    dump(lane/'manifest.json',dict(pid=os.getpid(),started=time.time(),gpu=gpu,seeds=[9101,9102],proteins=[i['candidate_id'] for i in items],script_sha256=sha(__file__),plan_sha256=sha(HERE/'ALL_GAPS_PLAN_20260919.md')))
    todo=[(seed,i) for seed in (9101,9102) for i in items]
    for index,(seed,item) in enumerate(todo):
        name=item['candidate_id'];cell=lane/f'{name}_seed{seed}';cell.mkdir();t=time.time()
        try:
            cmd,repo,env,py=setup(model,name,seed,cell,gpu)
            with (cell/'execution.log').open('x') as f:
                p=subprocess.Popen(cmd,cwd=repo,env=env,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
                dump(cell/'process.json',dict(supervisor=os.getpid(),worker=p.pid))
                try:code=p.wait(timeout=14400)
                except subprocess.TimeoutExpired:
                    os.killpg(p.pid,signal.SIGTERM)
                    try:p.wait(timeout=15)
                    except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait()
                    raise RuntimeError('4H_CELL_TIMEOUT')
            if code:raise RuntimeError(f'GENERATION_EXIT_{code}')
            with (cell/'technical.log').open('x') as log:
                subprocess.run([str(py),str(HERE/'verify_seed_output.py'),'--model',model,'--name',name,'--cell',str(cell),'--length',str(item['model_length']),'--sequence',item['model_sequence']],cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=900)
            dump(cell/'receipt.json',dict(status='GENERATED_TECHNICALLY_VERIFIED',exit_code=0,seconds=time.time()-t))
            print(model,name,seed,'VERIFIED',flush=True)
        except Exception as e:
            dump(cell/'receipt.json',dict(status='TECHNICAL_FAILURE',error=repr(e),seconds=time.time()-t))
            dump(lane/'stopped.json',dict(failed=cell.name,reason=repr(e),unattempted=[dict(seed=s,protein=i['candidate_id']) for s,i in todo[index+1:]]));raise
    dump(lane/'complete.json',dict(status='ALL_GENERATIONS_TECHNICALLY_VERIFIED',cells=len(todo)))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--model',choices=['mdgen','confrover','biokinema'],required=True);a.add_argument('--gpu',type=int,required=True);v=a.parse_args();main(v.model,v.gpu)
