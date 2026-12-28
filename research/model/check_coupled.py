import unittest
import csv
from pathlib import Path
import numpy as np
from coupled import Region,Load,Room,decode,AXES
from coupled_cases import experiment,DIMS
from habitat import partition,h,ratio,FUSION


class Checks(unittest.TestCase):
    def test_forward_inverse(self):
        # Independently return the two required sinks as prescribed fluxes.
        target = Room(26,.55)
        count = 0
        for t in range(-20,61):
            for rh in (.1,.3,.5,.7,.9):
                r = Room(t,rh)
                box = Region((.6,.3,.2),(1,1,1),target,3/3600,u=.8/.72)
                q,w = box.demand(r,target,Load(3,1/3600000,26))
                box.step(1,r,Load(3,1/3600000,26,extract=q,drain=w,liquid_c=26))
                np.testing.assert_allclose(box.read()[0,0,0,:2],[26,.55],rtol=0,atol=1e-11)
                count += 1
        self.assertEqual(count,405)

    def test_phase(self):
        for p in (90000,101325):
            for t in (-20,-1,0,15,55):
                v = ratio(t,1,p)
                q = v+.001
                for f in ([0,.5,1] if t==0 else [int(t<0)]):
                    e = h(t,v)+(q-v)*(4180*t-f*(FUSION+2080*t))
                    state = decode(np.array([e,q,.2,.001,0.]),p)
                    np.testing.assert_allclose(state[:5],[t,1,v,.001*(1-f),.001*f],atol=1e-9)
                    self.assertAlmostEqual(state[0],partition(e,q,p)[0],places=8)

    def test_domain(self):
        for grid in ((1,1,1),(1,3,5),(4,4,4)):
            b = Region(DIMS[0],grid,Room(),.001,.00025,2)
            self.assertAlmostEqual(b.faces.sum(),b.area)
            old = b.y.copy()
            b.step(.1,Room())
            np.testing.assert_allclose(b.y,old,atol=1e-10)

    def test_sources(self):
        b = Region(DIMS[0],(2,2,2),Room(),mix=.001)
        weight = np.zeros(b.grid)
        weight[0,0,0] = 1
        src = Load(.25,1e-7,25,1e-6,8e-7,1e-8)
        b.step(2,Room(),src,weight)
        np.testing.assert_allclose(b.inventory()-b.start,2*src.vector(),atol=1e-11)
        self.assertGreater(b.read()[0,0,0,6],b.read()[-1,-1,-1,6])

    def test_refusal(self):
        b = Region(DIMS[0],(1,1,1),Room(),.001)
        old = b.y.copy()
        for dt,r,s in [(1,Room(p=90000),Load()),(1,Room(),Load(oxygen=5)),
                       (100,Room(),Load()),(1,Room(),Load(drain=1))]:
            with self.assertRaises(ValueError):
                b.step(dt,r,s)
            np.testing.assert_array_equal(b.y,old)

    def test_reference(self):
        for case in ('dry','wet','frost'):
            for dims in DIMS:
                a = experiment(case,dims,2,2.)
                b = experiment(case,dims,4,1.)
                self.assertLess(b[4],.6*a[4])
                self.assertLess(b[9],.6*a[9])

    def test_robin(self):
        from robin_check import robin
        for dims in DIMS:
            after = robin(dims,4,1.)
            before = robin(dims,4,1.,legacy=True)
            self.assertLess(after[4],.21*before[4])
            self.assertLess(after[6],1e-7)

    def test_wall_resolution(self):
        with Path(__file__).with_name('wall_cases.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),36)
        for r in rows:
            if r['dt']=='0.25':
                self.assertLess(float(r['change_Tmean']),.0001)
                self.assertLess(float(r['change_CO2max_ppm']),.001)

    def test_results(self):
        with Path(__file__).with_name('coupled_cases.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),27)
        for r in rows:
            if r['n']=='8':
                self.assertLess(float(r['T_K']),.005)
                self.assertLess(float(r['CO2_ppm']),.2)
            self.assertLess(float(r['J']),1e-6)
            self.assertLess(float(r['kg']),1e-12)


if __name__=='__main__':
    unittest.main()
