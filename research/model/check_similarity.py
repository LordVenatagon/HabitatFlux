import unittest
import numpy as np
from plume import Box,h
from similarity import Square
from stratification import T,W,P,neutral,density,matrix,coeff,stable


class Checks(unittest.TestCase):
    def test_neutral(self):
        for dw in (-.002,0,.001,.004):
            self.assertAlmostEqual(density(T+neutral(dw),W+dw,P),density(T,W,P),13)

    def test_spectrum(self):
        for nt in (-.009,.010):
            for diff in (2e-5,2.5e-5):
                args = nt,.001-nt,1.5e-5,2e-5,diff,100.,.5
                m = matrix(*args)
                np.testing.assert_allclose(np.poly(m),coeff(*args),atol=1e-15)
                self.assertEqual(stable(*args),np.linalg.eigvals(m).real.max()<0)
                self.assertEqual(stable(*args),diff==2e-5)

    def test_critical(self):
        from stratification import critical
        for nt,nw in [(.01,-.009),(-.009,.01)]:
            roots = critical(nt,nw,1.5e-5,2e-5,100,.5)
            self.assertEqual(sum(2e-5 < d < 2.5e-5 for _,d in roots),1)
            for kind,d in roots:
                ev = np.linalg.eigvals(matrix(nt,nw,1.5e-5,2e-5,d,100,.5))
                self.assertAlmostEqual(max(ev.real),0,places=10)
                self.assertEqual(kind=='stationary',abs(ev[ev.real.argmax()].imag)<1e-8)

    def test_diffusive_mode(self):
        for d in (0.,1e-5,2.5e-5):
            b = Box(flow=0,gravity=0,mixing=2e-5,vapor_diff=d)
            n = b.shape[0]
            a = .001*np.cos(np.pi*(np.arange(n)+.5)/n)
            b.s[...,1] = W+a[:,None,None]
            b.s[...,0] = h(T,b.s[...,1])
            old = b.inventory()
            b.step(.05,heat=0)
            amp = 1-4*d*.05*np.sin(np.pi/(2*n))**2/b.dx[0]**2
            np.testing.assert_allclose(b.s[:,1,1,1],W+amp*a,atol=1e-14,rtol=0)
            np.testing.assert_allclose(b.temp(),T,atol=1e-12,rtol=0)
            np.testing.assert_allclose((b.inventory()-old-b.budget)[:2],0,atol=1e-8)

    def test_pure_conduction(self):
        for scheme in ('upwind','central'):
            b = Square(16,0,scheme)
            for _ in range(10):
                b.advance()
            np.testing.assert_allclose(b.metrics(),[0,0,1],atol=1e-13)

    def test_reflection_and_continuity(self):
        b = Square(16,1e4,'central')
        for _ in range(100):
            b.advance()
        self.assertLess(abs(b.div()).max(),1e-10)
        np.testing.assert_allclose(b.theta,-b.theta[::-1,::-1],atol=1e-12)


if __name__=='__main__':
    unittest.main()
