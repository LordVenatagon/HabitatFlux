import unittest
import numpy as np
from phase_flow import equilibrium, Warm, P, saturation, h, CL, diffusive, cycle
from phase_spectrum import compare,conserved
from habitat import partition,CP_DA,CP_V
from saturated import jacobian,S


class Checks(unittest.TestCase):
    def test_independent_bisection(self):
        rng = np.random.default_rng(33)
        t = rng.uniform(.1,59.9,240)
        q = saturation(t)*rng.uniform(.55,1.45,len(t))
        v = np.minimum(q,saturation(t))
        e = h(t,v)+CL*t*(q-v)
        actual = equilibrium(e,q)
        ref = np.array([partition(a,b,P)[:3] for a,b in zip(e,q)])
        np.testing.assert_allclose(np.array(actual[:3]).T,ref,atol=1e-10,rtol=0)

    def test_switch(self):
        e = h(25,S)
        for delta in (.1,.01):
            plus = equilibrium(e+delta,S)
            minus = equilibrium(e-delta,S)
            self.assertEqual(plus[2],0)
            self.assertGreater(minus[2],0)
            self.assertAlmostEqual((plus[0]-25)/delta,1/(CP_DA+CP_V*S),places=9)
            self.assertAlmostEqual((25-minus[0])/delta,1/jacobian(1e-12)[1,0],places=9)
            self.assertLess(abs(plus[3]-minus[3]),1e-6)

    def test_phase_flux(self):
        dry = equilibrium(*conserved(25,.018))
        wet = equilibrium(*conserved(23,.020))
        np.testing.assert_allclose(np.add(diffusive(dry,wet,1e-6),diffusive(wet,dry,1e-6)),0)

    def test_tangents(self):
        for case,q,step,theory,actual,err in compare():
            self.assertEqual(theory>0,actual>0)
            self.assertLess(err,1e-8)

    def test_mirror(self):
        b = Warm(10)
        for _ in range(30):
            b.step(.1,-30*(1+.15*np.cos(b.x[:,None])))
        self.assertLess(abs(b.div(b.vel)).max(),1e-10)
        self.assertLess(abs(b.vel[1][:,[9,19]]).max(),1e-11)
        np.testing.assert_allclose(b.e,b.e[:,::-1],atol=1e-7,rtol=0)

    def test_cycle(self):
        results = cycle((8,.2,.15,9.81))
        self.assertGreater(results[5],.4)
        self.assertEqual(results[7],0)
        self.assertGreater(results[6],0)

    def test_limits(self):
        for args in [(0,-.001),(np.nan,.01),(h(65,.01),.01)]:
            with self.assertRaises(ValueError):
                equilibrium(*args)


if __name__=='__main__':
    unittest.main()
