from pathlib import Path
import unittest
import csv
import numpy as np
from transfer import JOBS,setup
from score_transfer import measurements,score


def read(name):
    with Path(__file__).with_name(name+'.csv').open() as f:
        return list(csv.DictReader(f))


class TestTransfer(unittest.TestCase):
    def test_frozen(self):
        for job in JOBS:
            b = setup(job)
            self.assertAlmostEqual(b.hot-b.cold,job[1])
            self.assertEqual(b.nu,7e-5 if job[0]=='selected' else 1.5e-5)
            self.assertAlmostEqual(b.mix,2.1e-5)

    def test_digitization(self):
        x,v = measurements()
        self.assertTrue(np.all(np.diff(x)>0))
        self.assertEqual(len(x),31)
        self.assertAlmostEqual(max(v),.190,delta=.0025)
        self.assertAlmostEqual(min(v),-.189,delta=.0025)
        self.assertAlmostEqual(score(np.zeros(20))[0],np.mean(abs(v)))

    def test_bounds(self):
        rows = read('velocity')
        self.assertEqual(len(rows),4)
        for r in rows:
            self.assertTrue(float(r['lower'])<=float(r['mae'])<=float(r['upper']))

    def test_reproduction(self):
        rows = read('transfer')
        self.assertEqual(len(rows),len(JOBS))
        baseline = rows[4]
        self.assertAlmostEqual(float(baseline['top_sample_peak']),.10520604688,places=7)
        self.assertEqual(float(baseline['top_measured']),.18)
        for r in read('top_residual'):
            self.assertIn(float(r['measured_v']),(-.18,.103))


if __name__=='__main__':
    unittest.main()
