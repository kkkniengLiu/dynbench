"""Known-answer checks; changing these does not tune the empirical thresholds."""
import unittest
from analyze import classify

class L4KnownAnswers(unittest.TestCase):
    def setUp(self):
        self.ref=dict(rmsf_spread=1.,clash_pair_rate=.001,ca_bad_bond=.01,drift_ratio=1.)
    def check(self,changes,status,reason):
        m={**self.ref,**changes}; out,fails,_=classify(m,[self.ref,self.ref],.002)
        self.assertEqual(out,status);self.assertIn(reason,fails)
    def test_equal_thresholds_pass(self):
        m=dict(rmsf_spread=.5,clash_pair_rate=.002,ca_bad_bond=.02,drift_ratio=2.)
        self.assertEqual(classify(m,[self.ref,self.ref],.002)[0],'VALID')
    def test_clash(self):self.check({'clash_pair_rate':.00201},'INVALID_GEOMETRY','clash_pair_rate')
    def test_bond(self):self.check({'ca_bad_bond':.02001},'INVALID_GEOMETRY','ca_bad_bond')
    def test_drift(self):self.check({'drift_ratio':2.001},'TOO_HOT_OR_DIVERGED','drift_ratio')
    def test_cold(self):self.check({'rmsf_spread':.499},'TOO_COLD','too_cold')
    def test_hot(self):self.check({'rmsf_spread':2.001},'TOO_HOT_OR_DIVERGED','too_hot')
    def test_priority(self):self.check({'rmsf_spread':.4,'ca_bad_bond':.03},'INVALID_GEOMETRY','ca_bad_bond')
    def test_all_reference_envelope_can_mask_failure(self):
        m={**self.ref,'drift_ratio':4.}
        self.assertEqual(classify(m,[self.ref,self.ref,m],.002)[0],'VALID')
        self.assertEqual(classify(m,[self.ref,self.ref],.002)[0],'TOO_HOT_OR_DIVERGED')
    def test_exclude_global_eval_clash(self):
        m={**self.ref,'clash_pair_rate':.01}
        fitting_ceiling=2*max(r['clash_pair_rate'] for r in [self.ref,self.ref])
        leaked_ceiling=2*max(r['clash_pair_rate'] for r in [self.ref,self.ref,m])
        self.assertEqual(classify(m,[self.ref,self.ref],fitting_ceiling)[0],'INVALID_GEOMETRY')
        self.assertEqual(classify(m,[self.ref,self.ref],leaked_ceiling)[0],'VALID')

if __name__=='__main__':unittest.main()
