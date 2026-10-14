"""Unified current Dynbench capability report: kinetics, physical contacts and L4."""
import numpy as np
from .kinetic_profile import _coords, fit_state_space, evaluate_profile, state_catalog
from .contact_profile import evaluate_contacts
from .contact_paths import evaluate_contact_paths
from .path_diagnostics import diagnose_contact_paths
from .contact_order import evaluate_contact_order
from .order_diagnostics import diagnose_contact_order
from .validity import evaluate_validity


def evaluate_capabilities(training, reference, candidate, evaluation, *, frame_dt_ns, clash_abs_ceiling):
    arrays=[_coords(a) for a in (training,reference,candidate,evaluation)]
    if any(a.shape[1:] != arrays[0].shape[1:] for a in arrays):
        raise ValueError('CA topology mismatch')
    if not np.isfinite(frame_dt_ns) or frame_dt_ns<=0:
        raise ValueError('Explicit positive physical frame interval required')
    # Do not reinterpret failures of representation as failures of the model.
    try:
        space=fit_state_space(arrays[0])
        kinetic,_=evaluate_profile(space,arrays[1],arrays[2],arrays[3],frame_dt_ns)
        kinetic['state_catalog']=state_catalog(space,arrays[0])
    except ValueError as error:
        kinetic={'status':'UNAVAILABLE_FOR_INPUT','reason':str(error)}
    try:
        contacts,_=evaluate_contacts(*arrays,frame_dt=frame_dt_ns)
    except ValueError as error:
        contacts={'status':'UNAVAILABLE_FOR_INPUT','reason':str(error)}
    try:
        paths=evaluate_contact_paths(*arrays,frame_dt=frame_dt_ns)
        paths['diagnostics']=diagnose_contact_paths(paths)
    except ValueError as error:
        paths={'status':'UNAVAILABLE_FOR_INPUT','reason':str(error)}
    try:
        contact_order=evaluate_contact_order(*arrays,frame_dt=frame_dt_ns)
        contact_order['diagnostics']=diagnose_contact_order(contact_order)
    except ValueError as error:
        contact_order={'status':'UNAVAILABLE_FOR_INPUT','reason':str(error)}
    quality=evaluate_validity(arrays[2],[arrays[0],arrays[1],arrays[3]],ordered=True,
                              clash_statistic='pair_rate',clash_abs_ceiling=clash_abs_ceiling)
    return {'schema':'dynbench.capabilities.1',
            'contract':{'frame_dt_ns':float(frame_dt_ns),'coordinate_units':'angstrom',
                        'source_parent_independence':'not_checked_by_coordinate_API',
                        'reference_roles':['representation_training','transition_estimation','forecast_evaluation'],
                        'frames':{k:len(v) for k,v in zip(('training','reference','candidate','evaluation'),arrays)}},
            'kinetic_profile':kinetic,'contact_profile':contacts,'contact_path_profile':paths,
            'contact_order_profile':contact_order,'l4_validity':quality,
            'physical_quality_passed':quality['status']=='VALID',
            'interpretation':'L4 eligibility is not kinetic accuracy; use forecast losses, spectra and contact errors separately'}


def main():
    import argparse
    import json
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True); p.add_argument('--output',required=True)
    p.add_argument('--candidate-key',default='model_ca'); p.add_argument('--frame-dt-ns',required=True,type=float)
    p.add_argument('--clash-abs-ceiling',required=True,type=float)
    args=p.parse_args()
    with np.load(args.input,allow_pickle=False) as d:
        report=evaluate_capabilities(d['rep_0'],d['rep_1'],d[args.candidate_key],d['rep_2'],
                                     frame_dt_ns=args.frame_dt_ns,clash_abs_ceiling=args.clash_abs_ceiling)
    with Path(args.output).open('x',encoding='utf-8') as f:
        json.dump(report,f,indent=2,allow_nan=False)


if __name__=='__main__': main()
