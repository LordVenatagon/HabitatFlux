import unittest
from math import exp
from statistics import mean
from spruce import curve,fit,swing,TRAIN,TEST


class Spruce(unittest.TestCase):
    def test_periodic(self):
        for tau in (1,fit(),20):
            high = swing(tau)
            x = 0
            for _ in range(100):
                peak = high+(x-high)*exp(-8/tau)
                x = peak*exp(-16/tau)
            self.assertAlmostEqual(peak-x,42*mean(TRAIN))
            for t in (0,2,6,8,12,16,20,24):
                y = high+(x-high)*exp(-t/tau) if t<=8 else peak*exp(-(t-8)/tau)
                self.assertAlmostEqual((y-x)/(peak-x),curve(t,tau))

    def test_external(self):
        self.assertAlmostEqual(fit(),5.128,places=3)
        self.assertAlmostEqual(mean(abs(mean(TRAIN)-v) for lab in TEST.values()
                                    for v in lab),.0533333333)
