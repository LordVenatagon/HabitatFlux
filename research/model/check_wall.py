import unittest
import numpy as np
from wall_study import Wall
from score_wall import observations,evaluate


class Checks(unittest.TestCase):
    def test_ends(self):
        b = Wall(12,21,3,1.5e-5,2.1e-5)
        b.gravity,b.conducting,b.length = 0,True,0
        b.t[:] = (15.1+19.6*(np.arange(12)+.5)/12)[:,None,None]
        initial = b.t.copy()
        b.evolve(.01)
        np.testing.assert_allclose(b.t,initial,atol=1e-12,rtol=0)

    def test_dissipation(self):
        b = Wall(12,21,3,1.5e-5,2.1e-5)
        b.length = .004
        v = b.vel[1]
        v[:,1:-1] = np.random.default_rng(13).normal(0,.01,v[:,1:-1].shape)
        forces = [np.zeros_like(u) for u in b.vel]
        b.forcing(forces)
        self.assertLess(np.sum(v*forces[1]),0)
        np.testing.assert_allclose(forces[1].sum(axis=0),0,atol=1e-12)
        self.assertGreaterEqual(b.cross.min(),0)

    def test_profiles(self):
        for (y,obs),sizes in zip(observations(),[(51,28),(51,34)]):
            self.assertEqual(tuple(map(len,obs)),sizes)
            for series in obs:
                x,v = np.array(series).T
                self.assertTrue(np.all(np.diff(x)>0) and x[0]>0 and x[-1]<76)
                self.assertTrue(np.all(np.isfinite(v)))

    def test_sampling(self):
        arr = np.zeros((3,10,21,2))
        arr[:,:,:,1] = (np.arange(21)+.5)/21
        for y in (.4,.5,.9):
            t,v = evaluate(arr,y,([(38,0)],[(38,y)]))
            self.assertAlmostEqual(v[0],0)


if __name__=='__main__':
    unittest.main()
