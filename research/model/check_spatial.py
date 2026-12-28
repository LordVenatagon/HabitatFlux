"""Analytical, symmetry, refinement and sensitivity checks for spatial.py."""
import unittest
import numpy as np
from spatial import Case,solve


class Spatial(unittest.TestCase):
    def test_uniform(self):
        c = Case(inlet=(0,1),outlet=(0,1),load=0)
        f,_,_ = solve(c,20)
        velocity = c.flow/(c.height*c.depth)
        np.testing.assert_allclose(f['u'],velocity,atol=1e-12)
        np.testing.assert_allclose(f['v'],0,atol=1e-12)
        np.testing.assert_allclose(f['rise'],0)
        np.testing.assert_allclose(f['age'][:,-1],c.length/velocity)
        np.testing.assert_allclose(np.diff(f['pressure'],axis=1),
                                   -velocity*c.length/40/c.mobility)

    def test_mirror(self):
        a = solve(Case(),20)[0]
        b = solve(Case(inlet=(.1,.3),outlet=(.1,.3)),20)[0]
        for key in ('u','v','age'):
            np.testing.assert_allclose(a[key],b[key][::-1]*(-1 if key=='v' else 1),atol=1e-10)

    def test_refine(self):
        for inlet in ((.1,.3),(.7,.9)):
            results = []
            for n in (20,40,80):
                fields,means,res = solve(Case(inlet=inlet),n)
                self.assertLess(max(res),1e-9)
                self.assertGreater(fields['age'].min(),0)
                self.assertGreaterEqual(fields['rise'].min(),0)
                results.append(means)
            a,b,c = results
            for j,limit in enumerate((.0001,.2,.01)):
                change = np.max(abs(c[:,j]-b[:,j]))
                self.assertLess(change,limit)
                self.assertLess(change,np.max(abs(b[:,j]-a[:,j])))

    def test_sweep(self):
        differences = []
        for flow in (1,3,6):
            for mixing in (1e-5,1e-4,1e-3):
                for height in (.2,.3,.45):
                    high,low = [solve(Case(inlet=y,flow=flow/3600,diffusivity=mixing,
                                           height=height),40)[1]
                                for y in ((.7,.9),(.1,.3))]
                    differences.append(high-low)
        d = np.array(differences)
        print('high minus low, min/max',d.min(axis=0),d.max(axis=0))
        self.assertTrue(np.all(d[:,0,1]>0))
        self.assertTrue(np.all(d[:,1,1]<0))


if __name__ == '__main__':
    unittest.main()
