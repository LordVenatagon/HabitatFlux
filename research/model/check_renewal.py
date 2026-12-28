import csv
from pathlib import Path
import unittest
import numpy as np
from renewal import run,jobs


class Renewal(unittest.TestCase):
    def test_archive(self):
        with Path(__file__).with_name('renewal.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),len(list(jobs())))
        for row,job in zip(rows,jobs()):
            self.assertEqual(tuple(row.values())[:6],tuple(map(str,job)))
            values = [float(row[k]) for k in ('half','mean','lower','upper')]
            self.assertTrue(all(np.isfinite(v) and v>0 for v in values))
            self.assertLess(float(row['residual']),1e-9)
        first = run(next(jobs()))
        np.testing.assert_allclose(first[6:10],list(map(float,list(rows[0].values())[6:10])),atol=1e-7)

    def test_window(self):
        for k in (.3,1,2):
            self.assertAlmostEqual(-np.log(np.exp(-.5*k)**2),k)
