from itertools import permutations,product,combinations
import unittest
import numpy as np
from scipy.spatial import ConvexHull,HalfspaceIntersection
from regular_domain import measures,rate,amplitude,sweep


class Region(unittest.TestCase):
    def test_bevel_hull(self):
        for spans in ((1,1,1),(1,2,3),(1,1,4)):
            for r in (.025,.1,.4):
                normals = [np.eye(3)[i]*s for i in range(3) for s in (-1,1)]
                planes = [[*v,-abs(v)@np.array(spans)/2] for v in normals]
                for u,v in combinations(normals,2):
                    if not u@v:
                        planes.append([*(u+v),-abs(u+v)@np.array(spans)/2+r])
                hull = ConvexHull(HalfspaceIntersection(np.array(planes),np.zeros(3)).intersections)
                np.testing.assert_allclose(measures(spans,r,'bevel'),[hull.volume,hull.area])

    def test_round(self):
        np.testing.assert_allclose(measures((2,2,2),1),[4*np.pi/3,4*np.pi])
        for edge in ('round','bevel'):
            for dims in permutations((1,2,3)):
                self.assertEqual(measures(dims,0,edge),(6,22))
                v,a = measures(dims,.1,edge)
                np.testing.assert_allclose(measures(tuple(3*d for d in dims),.3,edge),[27*v,9*a])

    def test_bound(self):
        for edge,f in product(('round','bevel'),(.01,.05,.1,.4)):
            cube = np.array(measures((1,1,1),f,edge))/[1,6]
            for b,c in product((1,1.1,2,4,10,100),repeat=2):
                ratio = np.array(measures((1,b,c),f,edge))/measures((1,b,c))
                self.assertTrue(np.all(ratio>=cube-1e-12))

    def test_transient(self):
        dims = (.5,.5,2)
        self.assertEqual(amplitude(1,2,0,5),11)
        self.assertAlmostEqual(rate(dims,(0,0,0),.1,.03),.06)
        k = rate(dims,(0,0,1),1e-4,0)
        self.assertAlmostEqual(amplitude(1,0,k,1/k),np.exp(-1))
        self.assertAlmostEqual(amplitude(2*k/k,2*k,k,1),2)

    def test_discrete_neumann_mode(self):
        # Cell-centered second differences, zero flux on opposing faces.
        for dims in ((1,1,1),(1,2,3),(1,1,4)):
            errs = []
            for n in (16,32,64):
                mode = np.cos(np.pi*(np.arange(n)+.5)/n)
                grad = np.diff(mode)*n/dims[-1]
                lap = np.diff(np.r_[0,grad,0])*n/dims[-1]
                estimate = -(lap@mode)/(mode@mode)
                exact = rate(dims,(0,0,1),1,0)
                errs.append(abs(estimate/exact-1))
            self.assertLess(errs[-1],.00021)
            self.assertLess(errs[-1],.26*errs[-2])

    def test_sweep(self):
        rows = list(sweep())
        self.assertEqual(len(rows),40)
        for shape,f,edge,dv,da,renew,dq,flips in rows:
            self.assertAlmostEqual(dq,46*.8*da/100)
            if f<=.05:
                self.assertEqual(flips,0)
