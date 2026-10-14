"""Read-only independent replay of saved geometry and numerical receipts."""
import hashlib,json,re
from pathlib import Path
import numpy as np
import mdtraj as md
HERE=Path(__file__).resolve().parent
root=HERE/'attempt_03'
assert (root/'complete.json').exists()
records=[]
for name in ['9KVU_1','9V62_1']:
    src=HERE/'sources'/name;cell=root/name
    text=(src/'checkpoint_dump.txt').read_text()
    checkpoint_time=float(re.search(r'^t = ([0-9.]+)',text,re.M).group(1))
    assert checkpoint_time==200000
    start=md.load(str(src/'md.gro'));model=md.load(str(cell/'model_start.pdb'))
    traj=md.load(str(cell/'smoke.xtc'),top=str(src/'md.gro'))
    box=start.unitcell_vectors[0]
    def minimum_image_error(x,y):
        d=(x-y)@np.linalg.inv(box);d=(d-np.round(d))@box
        return np.linalg.norm(d,axis=-1)*10
    def alias(res,atom):
        atom={'OT1':'O','OT2':'OXT'}.get(atom,atom)
        return 'CD1' if res=='ILE' and atom=='CD' else atom
    original={}
    for residue in list(start.top.residues)[:model.n_residues]:
        for atom in residue.atoms:
            if atom.element.symbol!='H':original[(residue.index,alias(residue.name,atom.name))]=atom.index
    errors=[];indices=[]
    for r in model.top.residues:
        for atom in r.atoms:
            ix=original[(r.index,alias(r.name,atom.name))];indices.append(ix)
            errors.append(float(minimum_image_error(model.xyz[0,atom.index],start.xyz[0,ix])))
    assert len(indices)==len(set(indices))==len(original)
    assert max(errors)<.005
    first_error=minimum_image_error(traj.xyz[0,indices],start.xyz[0,indices])
    ca=start.top.select('protein and name CA')
    ca_error=minimum_image_error(traj.xyz[0,ca],start.xyz[0,ca])
    assert ca_error.max()<.05
    assert traj.n_frames==21 and np.array_equal(traj.time,np.arange(21)) and np.isfinite(traj.xyz).all()
    assert traj.n_atoms==start.n_atoms
    log=(cell/'smoke.log').read_text()
    assert 'Finished mdrun' in log and not re.search('LINCS WARNING|Fatal error|not finite',log,re.I)
    for receipt in ['mdrun','grompp_known_warning','energy']:
        data=json.loads((cell/(receipt+'.receipt.json')).read_text());assert data['returncode']==0 and not data['timeout']
    parsed_md=json.loads((root/'parser_mdgen.json').read_text())
    parsed_cf=json.loads((root/'parser_confrover.json').read_text())
    for items in [parsed_md,parsed_cf]:assert next(x for x in items if x['protein']==name)['status']=='PARSER_PASS'
    energy=np.loadtxt(cell/'energy.xvg',comments=['#','@'])
    assert np.isfinite(energy).all() and energy[-1,0]==20
    records.append(dict(protein=name,status='INDEPENDENT_PREFLIGHT_PASS',source_checkpoint_time_ns=checkpoint_time/1000,heavy_atoms_compared=len(indices),max_source_to_model_heavy_error_A=max(errors),max_source_to_MD_frame0_heavy_error_A=float(first_error.max()),max_source_to_MD_frame0_CA_error_A=float(ca_error.max()),temperature_mean_K=float(energy[:,2].mean()),temperature_range_K=[float(energy[:,2].min()),float(energy[:,2].max())],simulation_wall_seconds=json.loads((cell/'mdrun.receipt.json').read_text())['seconds']))
result=dict(status='INDEPENDENT_PREFLIGHT_PASS',records=records,scientific_claim='No predictive capability or sampling convergence established',pending=['GPU inference and output first-frame audit','Freeze scientific event/split protocol before launch','Scientific MD branches and predictions'])
(root/'independent_verification.json').write_text(json.dumps(result,indent=2)+'\n')
files={p.relative_to(HERE).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in HERE.rglob('*') if p.is_file() and p.suffix in ['.py','.md','.json','.npy','.pdb','.mdp','.tpr','.xtc','.edr','.log','.stdout','.stderr','.txt','.itp','.top'] and p.name!='evidence_manifest.json'}
(HERE/'evidence_manifest.json').write_text(json.dumps(files,indent=2)+'\n')
print(json.dumps(result))
