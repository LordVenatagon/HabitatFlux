import unittest
import numpy as np
from cabin_h3 import compare, TIME, RH, T
from habitat import ratio


class Cabin(unittest.TestCase):
    def test_pressure(self):
        _,_,fixed,sealed,_ = compare(TIME)
        w = ratio(T[0],RH[0]/100,101325)
        for t,r in zip(T,fixed):
            self.assertAlmostEqual(ratio(t,r/100,101325),w)
        np.testing.assert_allclose(sealed/fixed,(273.15+T)/(273.15+T[0]))

    def test_scores(self):
        self.assertEqual(TIME[T.argmax()],165)
        *_,errors = compare(np.linspace(0,165,5))
        np.testing.assert_allclose(errors,[5.994,5.241,19.881],atol=.001)

    def test_heat(self):
        from cabin_h3 import heat_score
        self.assertEqual(heat_score([0,8,12,14,15]),((14,15),0,2.5))
        self.assertRaises(ValueError,heat_score,[0,1,3,4,5])
