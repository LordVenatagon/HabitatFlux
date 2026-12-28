import unittest
import numpy as np
from plume import Box, Source, RHO, h


class Checks(unittest.TestCase):
    def test_projection(self):
        b = Box()
        rng = np.random.default_rng(45)
        for a,v in enumerate(b.vel):
            core = np.moveaxis(v,a,0)[1:-1]
            core += rng.normal(size=core.shape)
        saved = b.vel[0][[0,-1]].copy()
        b.project(.1)
        np.testing.assert_allclose(b.div(),0,atol=1e-11)
        np.testing.assert_array_equal(saved,b.vel[0][[0,-1]])
        old = np.array(b.speed())
        b.project(.1)
        np.testing.assert_allclose(b.speed(),old,atol=1e-12)

    def test_hydrostatic(self):
        b = Box(flow=0)
        b.s[...,0] = h(26,b.s[...,1])
        b.momentum(.01)
        np.testing.assert_allclose(b.speed(),0,atol=1e-12)
        np.testing.assert_allclose(np.diff(b.pressure,axis=1)/b.dx[1],RHO*9.81/298.15)

    def test_thermal_and_vapor_buoyancy(self):
        for moisture in (False,True):
            b = Box(flow=0)
            m = b.probes[0]
            if moisture:
                b.s[...,1] += .003*m/m.max()
            b.s[...,0] = h(25 if moisture else 25+m/m.max(),b.s[...,1])
            b.momentum(.01)
            self.assertGreater(np.sum(m*b.vel[1][:,1:]),0)

    def test_still(self):
        b = Box(flow=0)
        for _ in range(25):
            b.step(.05,heat=0)
        np.testing.assert_allclose(b.s[...,4],1.25)
        np.testing.assert_allclose(b.temp(),25)
        np.testing.assert_allclose(b.speed(),0,atol=1e-12)

    def test_budget(self):
        b = Box(source=Source())
        b.s[...,5] = 1
        b.wall[0] = 10
        initial = b.inventory()
        for _ in range(100):
            b.step(.02,water=1e-7)
        self.assertGreater(b.film[0].sum(),0)
        err = b.inventory()-initial-b.budget
        self.assertLess(abs(err[0]),1e-7)
        np.testing.assert_allclose(err[1:],0,atol=1e-11)
        self.assertLess(b.s[...,2].min(),b.supply[2])
        self.assertGreater(b.s[...,3].max(),b.supply[3])
        self.assertLessEqual(b.s[...,5].max(),1+1e-12)

    def test_advective_exit(self):
        b = Box()
        b.s[...,5] = 1
        b.step(.01,heat=0)
        self.assertAlmostEqual((1-b.s[...,5]).sum()*b.mass,.01*RHO*3/3600)

    def test_timestep(self):
        with self.assertRaises(ValueError):
            Box().step(10)


if __name__=='__main__':
    unittest.main()
