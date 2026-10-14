import unittest
import numpy as np
from score_ce1 import target,explicit_target,prob,combine
class Check(unittest.TestCase):
 def test_exhaustive_binary_paths(self):
  import itertools
  x=np.array(list(itertools.product([False,True],repeat=11)))[:,:,None]
  for o in [False,True]:np.testing.assert_array_equal(target(x,np.array([o])),explicit_target(x,np.array([o])))
 def test_smoothing(self):np.testing.assert_allclose(prob(np.array([[[0]],[[0]],[[1]],[[1]]],bool)),[[.5]])
 def test_mixture_after_smoothing(self):
  a=np.ones((4,8,3),bool);b=np.zeros_like(a)
  np.testing.assert_allclose((prob(a)+prob(b))/2,.5)
 def test_target_and_t0(self):
  x=np.ones((4,11,2),bool);x[:,0]=False
  self.assertTrue(target(x,np.ones(2,bool)).all())
  self.assertFalse(target(x,np.zeros(2,bool)).any())
 def test_reentry(self):
  x=np.ones((4,11,2),bool);x[:,3]=False;y=target(x,np.ones(2,bool))
  self.assertTrue(y[:,3].all());self.assertFalse(y[:,7].any())
 def test_equal_origin_weight(self):self.assertEqual(combine([np.array(2.),np.array(4.)])['mean_AB'],3.)
if __name__=='__main__':unittest.main(verbosity=2)
