import unittest
import numpy as np
from phase_lag import Lag
from relaxation import integrate, invert, stability, ratio, P, h, FUSION
from saturated import operator,S,CL


class Checks(unittest.TestCase):
    def test_plateau(self):
        q = .009
        for f in (0,.25,.5,1):
            t,l,i = invert(h(0,.005)-FUSION*.004*f,q,.005)
            self.assertAlmostEqual(t,0)
            self.assertAlmostEqual(l+i,.004)
            self.assertAlmostEqual(i,.004*f)

    def test_inventory(self):
        for t,loss in [(-20,3000),(3,9500),(25,1800),(60,3000)]:
            q = ratio(t,.98,P)
            e = h(t,q)
            a = integrate(q,e,e-loss,60,10)
            self.assertLess(abs(a[:,6]).max(),1e-7)
            np.testing.assert_allclose(a[:,1:4].sum(axis=1),q,rtol=0,atol=1e-14)
            self.assertGreaterEqual(a[:,1:4].min(),-1e-14)
            if t==3:
                self.assertGreater(a[:,3].max(),0)
                self.assertTrue(np.any((a[:,2]>0)&(a[:,3]>0)))

    def test_fixed_ratio(self):
        q = ratio(25,.98,P)
        e = h(25,q)
        a = integrate(q,e,e-1800,60,10)
        b = integrate(q,e,e-1800,240,40,method='Radau')
        self.assertLess(abs(a[:,0]-b[:,0]).max(),2e-6)

    def test_fast_limit(self):
        for case,H in [('steady',.15),('wave',.30)]:
            exact = np.linalg.eigvals(operator(case,H,.001,1e-6))
            slow = np.linalg.eigvals(stability(case,H,.0001))
            self.assertLess(max(min(abs(slow-z)) for z in exact),1e-7)

    def test_spatial_uniform(self):
        b = Lag(6,10,g=0)
        ref = integrate(b.q.mean(),b.e.mean(),b.e.mean()-1800,60,10)
        for _ in range(600):
            b.step(.1,-30)
        t,v,l,r = b.state(b.e,b.q,b.v)
        self.assertAlmostEqual(t.mean(),ref[200,0],places=5)
        self.assertAlmostEqual(v.mean(),ref[200,1],places=8)

    def test_no_condensation(self):
        q = ratio(25,.30,P)
        e = h(25,q)
        a = integrate(q,e,e-1800,60,1)
        self.assertLess(abs(a[:,5]).max(),1e-9)

    def test_signs(self):
        from lag_signs import coefficients,certify
        for case,height,kind in [('wave',.30,'decay'),('steady',.15,'growth')]:
            self.assertEqual(certify(case,height),kind)
            for tau in (.1,10,100):
                poly = [1.]+[float(p(1/tau)) for p in coefficients(case,height)]
                np.testing.assert_allclose(poly,np.poly(stability(case,height,tau)),
                                           rtol=1e-8,atol=1e-13)

    def test_reject(self):
        with self.assertRaises(ValueError):
            Lag(6,1).step(.5,-30)
        with self.assertRaises(ValueError):
            invert(0,.01,.011)


if __name__=='__main__':
    unittest.main()
