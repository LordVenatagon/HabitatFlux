"""External comparison frozen in H1.md. Test checks arithmetic, not hypothesis acceptance."""
import unittest
from statistics import mean
from chamber_data import HIGH

NOMINAL = 18.3
DECAY = 19.5


def result(k):
    return NOMINAL*k, abs(DECAY/NOMINAL-k)


class External(unittest.TestCase):
    def test_report(self):
        self.assertAlmostEqual(.325*60,DECAY)
        self.assertTrue(12.275<=NOMINAL<=49.1)

    def test_comparison(self):
        plain = result(1.)
        bath = result(mean(HIGH[1])/HIGH[0])
        self.assertAlmostEqual(plain[1],.06557,5)
        self.assertAlmostEqual(bath[1],.36095,5)
        self.assertGreater(bath[1],plain[1])


if __name__=='__main__':
    print(result(1.),result(mean(HIGH[1])/HIGH[0]))
