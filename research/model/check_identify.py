import unittest
import csv
from pathlib import Path
import numpy as np
from identify import jobs,loss
from validate_fit import holdouts


def table(name):
    with Path(__file__).with_name(name+'.csv').open() as f:
        return list(csv.DictReader(f))


class Tests(unittest.TestCase):
    def test_data(self):
        for (y,data),sizes in zip(holdouts(),[(47,29),(51,27)]):
            self.assertIn(y,(.3,.7))
            self.assertEqual(tuple(map(len,data)),sizes)
            for series in data:
                x,v = np.array(series).T
                self.assertTrue(0<x.min()<x.max()<76 and np.all(np.diff(x)>0))
                self.assertTrue(np.isfinite(v).all())

    def test_ranking(self):
        rows = table('fit')
        self.assertEqual({r['case'] for r in rows},{j[0] for j in jobs()})
        scores = [loss(float(r['T_MAE']),float(r['V_MAE'])) for r in rows]
        np.testing.assert_allclose(scores,[float(r['loss']) for r in rows])
        self.assertEqual(scores,sorted(scores))

    def test_frozen(self):
        selected = table('fit')[0]['case']
        for name in ('validation','refined'):
            rows = table(name)
            self.assertEqual(len(rows),10)
            for y in (.3,.4,.5,.7,.9):
                a,b = sorted([r for r in rows if float(r['height'])==y],key=lambda r:r['case'])
                self.assertEqual(b['case'].removesuffix('_fine'),selected)
                self.assertEqual(a['measured_peak'],b['measured_peak'])
                if y in (.3,.7):
                    for key in ('T_MAE','V_MAE'):
                        self.assertLess(float(b[key]),float(a[key]))


if __name__=='__main__':
    unittest.main()
