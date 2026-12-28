import csv
import unittest
from pathlib import Path
from balance import Boundary,fresh_min,CL,CP_DA,CP_V,H_FG_0,ratio,sat


class Checks(unittest.TestCase):
    def test_equilibrium(self):
        for t in (0,10,26,60):
            self.assertEqual(Boundary(t,.55,t).loads(.001,1,0,0),(0,0))

    def test_archive(self):
        with (Path(__file__).parents[1]/'HF-R01'/'loads.csv').open(encoding='utf-8-sig') as f:
            for row in csv.DictReader(f):
                q,w = Boundary(float(row['out_C']),float(row['out_RH'])).loads(3/3600,.8,3,1/3600000)
                self.assertAlmostEqual(q,float(row['net_extract_W']),delta=.01)
                self.assertAlmostEqual(w*3600000,float(row['water_remove_g_h']),delta=.01)

    def test_grid(self):
        with Path(__file__).with_name('balance.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),405)
        for r in rows:
            t,rh = float(r['C']),float(r['RH'])
            m = (101325-rh*sat(t))/(287.055*(273.15+t))*3/3600
            wo = ratio(t,rh,101325)
            w = m*(wo-ratio(26,.55,101325))+1/3600000
            q = (.8+m*(CP_DA+CP_V*wo))*(t-26)+3+w*(H_FG_0+(CP_V-CL)*26)
            self.assertAlmostEqual(q,float(r['heat_W']))
            self.assertAlmostEqual(w*3600000,float(r['water_g_h']))
            for label,x in [('W',q),('g_h',w*3600000)]:
                self.assertTrue(float(r['min_'+label])<=x<=float(r['max_'+label]))

    def test_constraints(self):
        self.assertAlmostEqual(fresh_min(.001,.002,.01,.04),.1)
        self.assertAlmostEqual(fresh_min(.001,.002,.01,.01),.2)
        with self.assertRaises(ValueError):
            fresh_min(1,1,0,.1)
        with self.assertRaises(ValueError):
            Boundary(25,.5).loads(-1,1,1,1)


if __name__=='__main__':
    unittest.main()
