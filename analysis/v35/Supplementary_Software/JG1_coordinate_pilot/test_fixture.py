import unittest
import numpy as np
from fixture import *
class Tests(unittest.TestCase):
 def test_stationary(self):
  for half in (False,True):
   p=transition(half);self.assertTrue(np.all(p>=0));np.testing.assert_allclose(p.sum(0),1);np.testing.assert_allclose(p.sum(1),1)
 def test_rate(self):
  np.testing.assert_allclose(transition(True)-np.eye(4),.5*(transition()-np.eye(4)))
 def test_path(self):
  p=transition();q=p[np.ix_(PERM,PERM)];self.assertFalse(np.array_equal(p,q));np.testing.assert_allclose(np.sort(np.linalg.eigvalsh(p)),np.sort(np.linalg.eigvalsh(q)))
 def test_constructive_geometry(self):
  x,_,_=process(250,seed('geometry',namespace='JG1-test-v1'));g=geometry(x)
  self.assertLess(g['max_bond_error_A'],1e-12);self.assertGreater(g['min_forward_increment_A'],3.5)
  pairs=[(i,j) for i in range(16) for j in range(i+3,16)]
  self.assertGreater(min(np.linalg.norm(x[:,i]-x[:,j],axis=-1).min() for i,j in pairs),10.5)
 def test_exact_permutation(self):
  x,s,e=process(50,42);ix=np.random.default_rng(7).permutation(50)
  np.testing.assert_equal(x[ix][np.argsort(ix)],x)
 def test_broken(self):
  x,_,_=process(50,8);x[:,8,0]+=12;self.assertGreater(geometry(x)['max_bond_error_A'],5)
 def test_independent_namespace(self):
  self.assertNotEqual(seed('x'),seed('x',namespace='JG1-test-v1'))
 def test_seed_uniqueness(self):
  keys=[seed(n,r,i,l) for n in (50,250) for r in ('calibration','evaluation') for i in range(8) for l in ('ref0','ref1','ref2','matched','half_rate','shuffle')]
  self.assertEqual(len(keys),len(set(keys)))
 def test_shape_determinism(self):
  x,s,e=process(50,15);y,_,_=process(50,15)
  self.assertEqual(x.shape,(50,16,3));np.testing.assert_array_equal(x,y)
 def test_states_are_internal_conformations(self):
  x=emit(np.arange(4),np.zeros((4,15,2)))
  for i in range(4):
   for j in range(i+1,4):
    u,_,vt=np.linalg.svd(x[i].T@x[j]);r=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
    self.assertGreater(np.sqrt(np.mean(np.sum((x[i]@r-x[j])**2,axis=1))),.01)
if __name__=='__main__':unittest.main()
