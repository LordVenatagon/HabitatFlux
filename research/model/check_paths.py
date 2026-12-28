import unittest
from paths import Boundary, loads, compare, gas_floor
from limits import limits


class Paths(unittest.TestCase):
    def test_sweep(self):
        valid = wet = flipped = 0
        for t in range(-20,61):
            for rh in (.1,.3,.5,.7,.9):
                b = Boundary(t,rh)
                q,r = loads(b)
                self.assertEqual((q,r),b.loads(gas_floor(b,.01)/3600,.8,3,1/3.6e6))
                pair = loads(b,.5)
                if pair:
                    valid += 1
                    for a,z,v in zip((q,r),loads(b,1),pair):
                        self.assertAlmostEqual(v,(a+z)/2,places=12)
                if r>0:
                    wet += 1
                    c,m,s,heat = compare(b,q,r)
                    self.assertGreaterEqual(min(c,m,s),limits(b,q,r)[-1]-1e-10)
                    self.assertAlmostEqual(heat,3e6*r)
                    self.assertLess(m,min(c,s))
                    flipped += compare(b,q,r,.1)[1]>c
        self.assertEqual((valid,wet,flipped),(359,147,73))

    def test_bound(self):
        b = Boundary(35,.7)
        q,r = loads(b)
        self.assertAlmostEqual(compare(b,q,r,1)[1],limits(b,q,r)[-1])
        for kw in [dict(alpha=0),dict(regen=100),dict(hot=32)]:
            with self.assertRaises(ValueError):
                compare(b,q,r,**kw)

    def test_saturation(self):
        self.assertIsNone(loads(Boundary(60,.9),.5))
