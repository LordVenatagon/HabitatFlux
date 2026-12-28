import unittest
from math import exp, isinf
from rates import required, contact, swing, Boundary, sat
from habitat import ratio


class Rates(unittest.TestCase):
    def test_finite(self):
        self.assertTrue(isinf(contact(1,1,1)))
        self.assertTrue(isinf(contact(2,1,1)))
        with self.assertRaises(ValueError):
            contact(1,1,0)

    def test_cycle(self):
        x = 0
        for _ in range(200):
            y = 1+(x-1)*exp(-300/150)
            x = y*exp(-300/450)
        self.assertAlmostEqual((y-x)*swing(.001,300,150,450),.6)

    def test_grid(self):
        wet = possible = dry = 0
        dw = ratio(26,.55,101325)-ratio(10,1,101325)
        for t in range(-20,61):
            for rh in (.1,.3,.5,.7,.9):
                x = required(Boundary(t,rh))
                r = x['water_g_h']/3.6e6
                if r>0:
                    wet += 1
                    self.assertAlmostEqual(x['membrane_kg_s_Pa']*.2*.55*sat(26),r,14)
                    self.assertAlmostEqual(x['cold_W']-x['return_W'],x['net_W'])
                    k = x['contact_kg_s']
                    if isinf(k):
                        self.assertGreaterEqual(r,.002*dw)
                    else:
                        possible += 1
                        self.assertAlmostEqual(.002*dw*(1-exp(-k/.002)),r,14)
                else:
                    dry += 1
                    self.assertAlmostEqual(x['evap_kg_s_Pa']*.45*sat(26),-r,14)
        self.assertEqual((wet,possible,dry),(147,93,258))
