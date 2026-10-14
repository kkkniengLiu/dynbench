"""Software fixtures only; neither new MD nor synthetic scientific calibration."""
import itertools,unittest
import numpy as np
from exchange_score import outcomes,probability,paired_losses,both_origins,bootstrap_gain
class TestExchange(unittest.TestCase):
 def test_exhaustive(self):
  x=np.array(list(itertools.product([0,1],repeat=11)))[:,:,None]
  for o in (0,1):
   for h in (2,4,10,20):
    for task in ('endpoint','persistence'):
     expected=[row[h//2,0]==o if task=='endpoint' else all(row[k,0]==o for k in range(1,h//2+1)) for row in x]
     np.testing.assert_array_equal(outcomes(x,[o],task,h)[:,0],expected)
 def test_target_not_rebased(self):
  a=np.ones((4,11,1),bool);b=np.zeros_like(a)
  r=paired_losses(dict(correct=a,swapped=b),a,[1],'persistence')
  self.assertAlmostEqual(r['losses']['correct'],.01);self.assertAlmostEqual(r['losses']['swapped'],.81)
  self.assertAlmostEqual(r['gain'],.8)
 def test_symmetric_labels(self):
  a=np.ones((4,11,1),bool);b=np.zeros_like(a);c=dict(A=a,B=b);o=dict(A=np.array([1]),B=np.array([0]))
  self.assertAlmostEqual(both_origins(c,c,o,'endpoint')['gain'],.8)
 def test_no_difference(self):
  x=np.ones((4,11,2),bool);c=dict(A=x,B=x);o=dict(A=np.ones(2),B=np.ones(2))
  self.assertEqual(both_origins(c,c,o,'endpoint')['gain'],0)
 def test_no_own_frame0(self):
  x=np.ones((4,11,1),bool);x[:,0]=0
  self.assertTrue(outcomes(x,[1],'persistence').all())
 def test_recrossing(self):
  x=np.ones((4,11,1),bool);x[:,5]=0
  self.assertTrue(outcomes(x,[1],'endpoint').all());self.assertFalse(outcomes(x,[1],'persistence').any())
 def test_missing(self):
  with self.assertRaises(ValueError):probability(np.zeros((0,3)))
 def test_empty_stratum(self):
  x=np.ones((4,11,2));self.assertIsNone(paired_losses(dict(correct=x,swapped=x),x,[1,1],'endpoint',mask=[0,0]))
 def test_illegal(self):
  for x in [np.full((4,11,1),np.nan),np.full((4,11,1),2)]:
   with self.assertRaises(ValueError):outcomes(x,[1],'endpoint')
 def test_probability(self):
  np.testing.assert_allclose(probability([[0,1],[0,1],[1,1],[1,1]]),[.5,.9])
 def test_bootstrap_constant(self):
  a=np.ones((4,11,1),bool);b=np.zeros_like(a);c=dict(A=a,B=b);o=dict(A=np.array([1]),B=np.array([0]))
  r=bootstrap_gain(c,c,o,'persistence',n_boot=100)
  self.assertAlmostEqual(r['lower95'],.8);self.assertAlmostEqual(r['upper95'],.8)
 def test_incomplete(self):
  a=np.ones((3,11,1),bool)
  with self.assertRaises(ValueError):bootstrap_gain(dict(A=a,B=a),dict(A=a,B=a),dict(A=[1],B=[1]),'endpoint')
if __name__=='__main__':unittest.main(verbosity=2)
