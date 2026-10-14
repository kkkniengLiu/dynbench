"""Interpret joint-order forecast errors without inferring causal pathways."""
import numpy as np


def diagnose_contact_order(report):
    if report.get('status')!='PROFILED': return {'status':'UNAVAILABLE','source_status':report.get('status')}
    ca=report['ca_pairs']; groups=report['selection']['contact_columns']; output=[]
    for row in report['horizons']:
        ec=np.asarray(row['counts']['evaluation'],float); rc=np.asarray(row['counts']['reference']); mc=np.asarray(row['counts']['candidate'])
        rp=np.asarray(row['probabilities']['reference']); mp=np.asarray(row['probabilities']['candidate'])
        pairs=[]
        for k,(a,b) in enumerate(groups):
            excess=row['scores']['candidate']['per_pair_brier'][k]-row['scores']['reference']['per_pair_brier'][k]
            item={'contact_A_ca_indices':ca[a],'contact_B_ca_indices':ca[b],
                  'brier_excess_vs_MD':excess,'contribution_to_mean_excess':excess/len(groups),'origins':[]}
            for origin in range(4):
                n=ec[k,origin].sum()
                observed=ec[k,origin]/n if n else None
                item['origins'].append({'initial_contact_states':[origin//2,origin%2],
                    'evaluation_windows':int(n),'reference_windows':int(rc[k,origin].sum()),
                    'candidate_windows':int(mc[k,origin].sum()),
                    'observed_outcome_fractions':observed.tolist() if n else None,
                    'candidate_probabilities':mp[k,origin].tolist(),'reference_probabilities':rp[k,origin].tolist(),
                    'candidate_minus_observed':(mp[k,origin]-observed).tolist() if n else None,
                    'reference_minus_observed':(rp[k,origin]-observed).tolist() if n else None})
            pairs.append(item)
        output.append({'horizon_frames':row['horizon_frames'],'horizon_time':row['horizon_time'],'pairs':pairs})
    return {'status':'DIAGNOSED','outcomes':report['outcomes'],'horizons':output,
            'index_convention':'zero-based CA array indices; not PDB residue numbers',
            'interpretation':'Positive outcome bias means overprediction; sequence is not evidence of causation'}
