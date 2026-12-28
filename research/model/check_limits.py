import unittest
from math import log
from limits import Boundary, limits, condensation, gas_floor, ratio, R_V, recovery
from balance import CP_DA, CP_V, CL, H_FG_0


class Limits(unittest.TestCase):
    def test_isothermal(self):
        b = Boundary(26,.7)
        self.assertAlmostEqual(limits(b,10,.001)[-1],.001*R_V*299.15*log(1/.55))
        self.assertEqual(limits(b,10,-.001)[-1],0)

    def test_dry(self):
        self.assertAlmostEqual(limits(Boundary(-20,.5),-100,0)[-1],100*46/299.15)

    def test_invalid(self):
        for t in (-1,20,26):
            with self.assertRaises(ValueError):
                condensation(Boundary(35,.7),10,.001,t)

    def test_grid(self):
        wet = reheat = 0
        for t in range(-20,61):
            for rh in (.1,.3,.5,.7,.9):
                b = Boundary(t,rh)
                q,r = b.loads(gas_floor(b,.01)/3600,.8,3,1/3.6e6)
                phase,sensible,lift,sep,w = limits(b,q,r)
                self.assertAlmostEqual(sensible,3+(t-26)*(
                    .8+.01*.028965*(CP_DA+CP_V*ratio(t,rh,b.pressure))))
                if r <= 0:
                    continue
                wet += 1
                m,d,extra,p = condensation(b,q,r)
                reheat += extra>0
                wi = ratio(26,.55,b.pressure)
                self.assertAlmostEqual(d,m*(CP_DA+wi*CP_V)*16+r*(H_FG_0+(CP_V-CL)*10))
                self.assertAlmostEqual(d-extra,q)
                work,used,left = recovery(b,q,r)
                self.assertLessEqual(used,d+work)
                self.assertAlmostEqual(left,max(0.,-q-work) if extra>0 else extra)
        self.assertEqual((wet,reheat),(147,100))
