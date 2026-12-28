import unittest
import csv
from pathlib import Path
from age_profile import OBS


class Profiles(unittest.TestCase):
    def test_archive(self):
        with Path(__file__).with_name('age_profile.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),2)
        for row in rows:
            self.assertLess(float(row['residual_max']),1e-5)
            self.assertLess(float(row['balance']),1e-9)
            for zone in ('low','high','avg'):
                self.assertGreaterEqual(float(row['age_'+zone]),float(row['six_'+zone]))
                self.assertGreaterEqual(float(row['six_'+zone]),float(row['c_'+zone]))

    def test_reported_spreads(self):
        self.assertEqual([hi-dhi-lo-dlo for _,lo,dlo,hi,dhi in OBS],[54,28,15,4])
