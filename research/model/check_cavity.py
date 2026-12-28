import unittest
import numpy as np
from cavity import Cavity
from score_cavity import OBS


class CavityChecks(unittest.TestCase):
    def test_conduction(self):
        b = Cavity(12,21,3,1e-4,1e-4)
        b.gravity = 0
        b.t[:] = (15.1+19.6*(np.arange(12)+.5)/12)[:,None,None]
        old = b.t.copy()
        for _ in range(20):
            b.evolve(.02)
        np.testing.assert_allclose(b.t,old,atol=1e-11,rtol=0)

    def test_rotation(self):
        for cs in (0,.17):
            b = Cavity(12,21,3,1.5e-5,2.1e-5,cs)
            for _ in range(50):
                b.evolve(.01)
            t,v = b.profile().T
            self.assertLess(v[0],0)
            self.assertGreater(v[-1],0)
            np.testing.assert_allclose(t+t[::-1],49.8,atol=1e-8)
            np.testing.assert_allclose(v+v[::-1],0,atol=1e-10)
            self.assertLess(abs(b.div()).max(),1e-10)

    def test_traverses(self):
        for data,count in zip(OBS,(51,28)):
            x,y = np.array(data).T
            self.assertEqual(len(x),count)
            self.assertTrue(np.all(np.diff(x)>0))
            self.assertTrue(0<x.min()<x.max()<76 and np.isfinite(y).all())


if __name__=='__main__':
    unittest.main()
