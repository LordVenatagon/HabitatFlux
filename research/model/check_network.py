"""Synthetic regressions. Run directly with Python 3.10+."""
import unittest
from math import exp
from habitat import (Cell, Room, Source, initial, surface, advance, inventory,
                     exchange, ratio, RHO, FUSION, CP_DA, CP_V)


def trial(dt=.2, opening=.001, vent=.0004, duration=600, source=Source()):
    cells = [Cell(vent=vent),Cell(vent=vent)]
    states = [initial(c,Room()) for c in cells]
    b,tb = source,39.
    e,w = inventory(cells,states,b,tb)
    for j in range(round(duration/dt)):
        r = Room(t=25 if j*dt<duration/2 else 23, radiant=24,dp=.1)
        states,tb,(de,dw),flows = advance(cells,states,r,dt,b,tb,opening,heat=(1,0))
        e += de
        w += dw
    ef,wf = inventory(cells,states,b,tb)
    x,y = states
    return (x.t,y.t,1000*(x.w-y.w),1e6*(x.gases[1]-y.gases[1]),
            tb,flows[2]*3600,abs(ef-e),abs(wf-w))


class Checks(unittest.TestCase):
    def test_equilibrium(self):
        for t in (-20,0,25,60):
            for p in (90000,101325):
                c = [Cell(),Cell(size=(.4,.2,.3))]
                r = Room(t,.4,p,t,.2)
                s = [initial(i,r) for i in c]
                for _ in range(100):
                    s = advance(c,s,r,.1)[0]
                for a in s:
                    self.assertAlmostEqual(a.t,t,places=9)
                    self.assertAlmostEqual(a.w,ratio(t,.4,p),places=12)

    def test_inert_decay(self):
        c = Cell(vent=0)
        s = [initial(c,Room()) for _ in range(2)]
        s[0].gases = (.20,.001,.01)
        for _ in range(1000):
            s = advance([c,c],s,Room(),.01,opening=0,forced=(.0009,0))[0]
        for old,base,new in zip((.20,.001,.01),Room().gases,s[0].gases):
            self.assertAlmostEqual((new-base)/(old-base),exp(-.5),delta=.0001)

    def test_surface_cycle(self):
        c = Cell(vent=0,sorption=0)
        s = [initial(c,Room()) for _ in range(2)]
        s[0].wall_j = -5*c.storage*c.geometry[1]
        before = inventory([c,c],s)
        a,_,ext,_ = advance([c,c],s,Room(),.1)
        after = inventory([c,c],a)
        for i in (0,1):
            self.assertAlmostEqual(after[i]-before[i],ext[i],places=10)
        self.assertGreater(a[0].film,0)
        self.assertAlmostEqual(surface(c,a[0])[1],a[0].film)
        a[0].wall_j = -FUSION*a[0].film/2
        self.assertEqual(surface(c,a[0]),(0.,a[0].film/2))
        a[0].wall_j = 30*c.storage*c.geometry[1]
        z = advance([c,c],a,Room(),.1)[0]
        self.assertLess(z[0].film,a[0].film)

    def test_stack(self):
        self.assertEqual(exchange(.01,.3,1,1),0)
        self.assertAlmostEqual(exchange(.01,.3,1,1.2),exchange(.01,.3,1.2,1))
        self.assertAlmostEqual(exchange(.01,.3,1,1.2,-9.81*.3*.2),0,places=8)

    def test_isolated_heat(self):
        c = Cell(vent=0)
        s = [initial(c,Room()) for _ in range(2)]
        a = advance([c,c],s,Room(),.1,heat=(1,0))[0]
        self.assertAlmostEqual(a[0].t-25,.1/(c.geometry[0]*(CP_DA+CP_V*s[0].w)))
        self.assertAlmostEqual(a[1].t,25)

    def test_closed_gases(self):
        c = Cell(vent=0)
        s = [initial(c,Room(t=t)) for t in (24,25)]
        b = Source()
        a = advance([c,c],s,Room(),.1,b,tracer=(0,1e-7))[0]
        for j,rate in enumerate((-b.oxygen,b.oxygen*b.rq,1e-7)):
            self.assertAlmostEqual(sum(x.gases[j]-y.gases[j] for x,y in zip(a,s))*
                                   c.geometry[0]/.028965,.1*rate,places=14)

    def test_coupled(self):
        runs = [trial(dt) for dt in (.4,.2,.1)]
        for row in runs:
            self.assertLess(row[-2],1e-6)
            self.assertLess(row[-1],1e-12)
        for x,y,z in zip(*runs):
            if abs(x-y)>1e-9:
                self.assertLess(abs(y-z),.65*abs(x-y))

    def test_fog(self):
        from habitat import partition,h
        for t in (-10.,0.,25.):
            w = ratio(t,1,101325)
            extra = .003
            ice = extra if t<0 else extra/2 if t==0 else 0
            e = h(t,w)+extra*4180*t-ice*(FUSION+2080*t)
            for x,y in zip(partition(e,w+extra,101325),(t,w,extra,ice)):
                self.assertAlmostEqual(x,y,places=10)
            self.assertEqual(partition(h(45,w+extra),w+extra,101325)[2],0)

    def test_boundaries(self):
        for t in (-20,0,10,35,60):
            for rh in (.3,.7):
                cells = [Cell(),Cell()]
                s = [initial(c,Room()) for c in cells]
                r = Room(t,rh,radiant=t,dp=.1)
                e,w = inventory(cells,s)
                peak = 0.
                for _ in range(3000):
                    s,_,(de,dw),_ = advance(cells,s,r,.2)
                    e += de
                    w += dw
                    peak = max(peak,s[0].fog)
                ef,wf = inventory(cells,s)
                self.assertLess(abs(e-ef),1e-6)
                self.assertLess(abs(w-wf),1e-12)
                if t==60 and rh==.7:
                    self.assertGreater(peak,0)
                print('step',t,rh,'end C',round(s[0].t,3),'peak fog g/kg',round(peak*1000,4))

    def test_source_sensitivity(self):
        from itertools import product
        from dataclasses import replace
        for op in (.001,.004):
            rows = []
            for power,g,v,o in product((.75,1.25), repeat=4):
                b = replace(Source(),power=.45*power,conductance=.024*g,
                            vapor_coeff=2e-12*v,oxygen=1e-6*o)
                x,y,w,co2,*_ = trial(opening=op,source=b)
                rows.append((x-y,w,co2))
            for col in zip(*rows):
                self.assertGreater(min(col),0)
                print('source sensitivity',op,min(col),max(col))

    def test_reject(self):
        c = Cell()
        s = [initial(c,Room()) for _ in range(2)]
        for kwargs in [dict(vapor=(-.01,0)),dict(forced=(1,0))]:
            with self.assertRaises(ValueError):
                advance([c,c],s,Room(),.1,**kwargs)


if __name__ == '__main__':
    print('opening_m2 vent_m2 T0_C T1_C delta_w_g/kg delta_CO2_ppm Tb_C mix_m3/h err_J err_kg')
    for op in (0,.001,.004):
        for vent in (.0002,.0004,.0008):
            print(op,vent,*(f'{v:.6g}' for v in trial(opening=op,vent=vent)))
    unittest.main()
