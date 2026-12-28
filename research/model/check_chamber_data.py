import unittest
from chamber_data import HIGH,LOW,score,oxygen,srm1453


class Chamber(unittest.TestCase):
    def test_holdout(self):
        for train,test in [(HIGH,LOW),(LOW,HIGH)]:
            k,pred,error,base = score(train,test)
            self.assertAlmostEqual(pred,k*test[0])
            self.assertLess(error,base)
        self.assertAlmostEqual(score(HIGH,LOW)[0],.705,places=3)

    def test_reference(self):
        self.assertAlmostEqual(srm1453(40,299.15),.03381625)
        self.assertRaises(ValueError,srm1453,40,333)
        self.assertRaises(ValueError,srm1453,30,299)

    def test_oxygen(self):
        self.assertAlmostEqual(oxygen(25),70.785)
        self.assertRaises(ValueError,oxygen,35)
