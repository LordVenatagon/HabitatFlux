import unittest
from math import exp, isinf
from response import step, control, OLD, F, M, W, CP_DA, CP_V, CL, Boundary, loads
from habitat import h


class Response(unittest.TestCase):
    def test_stationary(self):
        self.assertTrue(isinf(step(26,.55)[0]))
        self.assertEqual(step(35,.7,delay=0)[-2:],(0,0))

    def test_water(self):
        for t,rh in [(-20,.5),(35,.7),(60,.9)]:
            r = loads(Boundary(t,rh))[1]
            for c in (0,500):
                y = step(t,rh,c)[3]
                self.assertAlmostEqual(y,(r-OLD[1])/F*(1-exp(-5*F/M)),13)

    def test_ramp_enthalpy(self):
        for t,rh in [(-20,.5),(35,.7),(60,.9)]:
            q,r = loads(Boundary(t,rh))
            for c in (0,500):
                _,_,x,y,dq,dr = step(t,rh,c)
                def inventory(s):
                    return M*h(26+x*(1-s),W+y*(1-s))+c*x*(1-s)
                def net(s):
                    a,b = x*(1-s),y*(1-s)
                    u,v = control(q,r,a,b,-x/30,-y/30,c)
                    self.assertLessEqual(abs(u),abs(q)+dq+1e-9)
                    self.assertLessEqual(abs(v),abs(r)+dr/3.6e6+1e-14)
                    return q-u+(r-v)*CL*26-.8*a-F*(h(26+a,W+b)-h(26,W))
                self.assertAlmostEqual(inventory(1)-inventory(0),5*(net(0)+4*net(.5)+net(1)),9)

    def test_limits(self):
        self.assertRaises(ValueError,step,35,.7,recover=0)
        self.assertEqual(step(60,.9,500)[1],'RH')
        self.assertEqual(step(60,.9)[1],'T')
