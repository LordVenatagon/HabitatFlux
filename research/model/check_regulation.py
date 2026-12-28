import unittest
from regulation import Boundary, feasible, gas_floor


class Regulation(unittest.TestCase):
    def test_flat(self):
        b = Boundary(26,.55)
        self.assertEqual(feasible(b,(0,0,0),(0,3),(0,)*4),(0,3))
        self.assertIsNone(feasible(b,(0,1,0),(0,0),(0,)*4))

    def test_exact_common_root(self):
        b = Boundary(20,.5)
        q,w = b.loads(2/3600,.8,0,0)
        power = -b.loads(2/3600,.8,0,-w)[0]
        source = (.8,power,-w)
        lo,hi = feasible(b,source,(1,3),(0,)*4)
        self.assertAlmostEqual(lo,2)
        self.assertAlmostEqual(hi,2)
        self.assertIsNone(feasible(b,source,(2.1,3),(0,)*4))

    def test_direct_scan(self):
        source = (.8,3,1/3.6e6)
        count = 0
        for t in range(-20,61):
            for rh in (.1,.3,.5,.7,.9):
                b = Boundary(t,rh)
                f = gas_floor(b,.01)
                region = feasible(b,source,(f,3),(50,50,10,10))
                count += region is not None
                for i in range(21):
                    v = min(3,f+(3-f)*i/20)
                    q,w = b.loads(v/3600,*source)
                    self.assertEqual(region is not None and region[0]<=v<=region[1],
                                     abs(q)<=50 and abs(w)*3.6e6<=10)
        self.assertEqual(count,223)
