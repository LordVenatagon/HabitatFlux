import unittest
import numpy as np
from resistance import Screen, interior


class Tests(unittest.TestCase):
    def test_dissipation(self):
        rng = np.random.default_rng(48)
        for cs,geometry in ((.17,'empty'),(None,'lower'),(.17,'pair')):
            b = Screen(10,.5,geometry,cs)
            for a,v in enumerate(b.vel):
                v.fill(0)
                core = v[interior(a)]
                core[:] = rng.normal(size=core.shape)*.01
            forces = [np.zeros_like(v) for v in b.vel]
            b.forcing(forces)
            self.assertLess(sum(np.sum(v*f) for v,f in zip(b.vel,forces)),0)
            if cs:
                self.assertGreater(b.extra_mix.min(),0)

    def test_uniform_translation(self):
        b = Screen(10,.5,'empty',.17)
        for v in b.vel:
            v.fill(.1)
        forces = [np.zeros_like(v) for v in b.vel]
        b.forcing(forces)
        self.assertEqual(b.peak,0)
        for f in forces:
            self.assertEqual(abs(f).max(),0)

    def test_simple_shear(self):
        b = Screen(10,.5,'empty',.17)
        for v in b.vel:
            v.fill(0)
        b.vel[0][:] = np.arange(10)[None,:,None]*b.dx[1]*2
        b.forcing([np.zeros_like(v) for v in b.vel])
        expected = (.17*np.prod(b.dx)**(1/3))**2*2
        np.testing.assert_allclose(.7*b.extra_mix[1:-1,1:-1,1:-1],expected)

    def test_upwind_broadening(self):
        from plume import flux
        # One step before the pulse can see any boundary.
        for n in (20,30):
            dx,dt,u,k = .3/n,.025,(3/3600)/(.06*.2),2.1e-5
            s = np.zeros(2*n)
            s[n] = 1
            f = flux(u,s[:-1],s[1:],k/dx)
            s[1:-1] -= dt*np.diff(f)/dx
            x = (np.arange(2*n)-n)*dx
            self.assertAlmostEqual(s.sum(),1)
            self.assertAlmostEqual(s@x,u*dt)
            measured = s@((x-u*dt)**2)/(2*dt)
            self.assertAlmostEqual(measured,k+.5*u*(dx-u*dt))

    def test_limiter(self):
        from tracer_check import slope,limited_step
        np.testing.assert_array_equal(slope(np.array([0.,1.,2.,1.,0.])),[0,1,0,-1,0])
        b = Screen(10,.5,'upper',.17)
        c = np.ones(b.shape)
        lost = 0.
        for _ in range(30):
            b.step(.025)
            lost += limited_step(b,c,.025)
        self.assertAlmostEqual(c.sum()+lost,c.size,places=9)

    def test_geometry(self):
        a = Screen(20,.5,'lower')
        b = Screen(20,.5,'upper')
        both = Screen(20,.5,'pair')
        for x,y,z in zip(a.drag,b.drag,both.drag):
            np.testing.assert_allclose(x[:,::-1],y)
            np.testing.assert_allclose(x+y,z)
        self.assertGreater(a.drag[0].max(),0)
        with self.assertRaises(ValueError):
            a.step(.1)

    def test_supply_budget(self):
        for share in (0,.5,1):
            b = Screen(10,share,'pair',.17)
            self.assertAlmostEqual(b.vel[0][0].sum()*np.prod(b.dx[1:]),3/3600)
            b.s[...,5] = 1
            initial = b.inventory()
            for _ in range(40):
                b.step(.025,water=1e-7)
            self.assertLess(abs(b.div()).max(),1e-10)
            err = abs(b.inventory()-initial-b.budget)
            self.assertLess(err[0],1e-7)
            self.assertLess(max(err[1:]),1e-10)


if __name__=='__main__':
    unittest.main()
