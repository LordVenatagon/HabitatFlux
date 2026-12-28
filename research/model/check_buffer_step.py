import unittest
import numpy as np
from response import step,rh
from buffer_step import run,poles


class Buffer(unittest.TestCase):
    def test_zero(self):
        for t,h in [(-20,.5),(35,.7),(60,.9)]:
            f,k,x,y,*_ = step(t,h,500)
            name,a,b,z,end = run(t,h,capacity=0)
            self.assertEqual(name,k if f<=5 else '-')
            np.testing.assert_allclose([a,b,z,end],[x,rh(x,y),0,0],atol=1e-8)

    def test_capacity_and_step(self):
        for t,h in [(-20,.1),(26,.55),(60,.9)]:
            a = run(t,h)
            b = run(t,h,ds=.1)
            self.assertEqual(a[0],b[0])
            np.testing.assert_allclose(a[1:],b[1:],atol=1e-7)
            self.assertLessEqual(max(abs(a[-1]),abs(a[-2])),.0001)

    def test_local(self):
        for cap,tau in [(0,5),(.0001,30),(.0001,5),(.0005,5)]:
            self.assertLess(max(poles(500,cap,tau).real),0)
        self.assertRaises(ValueError,run,26,.5,tau=0)
