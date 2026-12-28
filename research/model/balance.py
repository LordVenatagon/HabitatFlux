"""Signed steady demands for one prescribed state. All loads in SI."""
from dataclasses import dataclass
from itertools import product
from math import isfinite
from habitat import ratio, sat, h, CP_DA, CP_V, H_FG_0

CL = 4180.


@dataclass(frozen=True)
class Boundary:
    t: float
    rh: float
    target: float = 26
    humidity: float = .55
    pressure: float = 101325

    def loads(self,flow,ua,heat,vapor):
        """flow m³/s at inlet, UA W/K, heat W, vapor kg/s at target."""
        if not all(map(isfinite,(*vars(self).values(),flow,ua,heat,vapor))):
            raise ValueError('nonfinite input')
        if min(ua,flow)<0 or self.target<0:
            raise ValueError('requires positive-temperature liquid interface')
        t,p = self.target,self.pressure
        wo,wi = ratio(self.t,self.rh,p),ratio(t,self.humidity,p)
        m = flow*(p-self.rh*sat(self.t))/(287.055*(self.t+273.15))
        water = m*(wo-wi)+vapor
        net = ua*(self.t-t)+heat+m*(h(self.t,wo)-h(t,wi))
        net += vapor*(H_FG_0+CP_V*t)-water*CL*t
        return net,water

    def bounds(self,*ranges):
        if len(ranges)!=4 or any(len(r)!=2 or r[0]>r[1] for r in ranges):
            raise ValueError('four ordered intervals required')
        values = [self.loads(*args) for args in product(*ranges)]
        return tuple((min(x),max(x)) for x in zip(*values))


def fresh_min(co2_source,o2_sink,co2_margin,o2_margin):
    """Input mol/s and allowable dry mole fraction shifts. Output dry mol/s."""
    if not all(map(isfinite,(co2_source,o2_sink,co2_margin,o2_margin))):
        raise ValueError('nonfinite inputs')
    if min(co2_margin,o2_margin)<=0 or min(co2_source,o2_sink)<0:
        raise ValueError('invalid source or margin')
    return max(co2_source/co2_margin,o2_sink/o2_margin)


if __name__=='__main__':
    import sys,csv
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('C RH heat_W water_g_h min_W max_W min_g_h max_g_h'.split())
    x = (3/3600,.8,3,1/3600000)
    for t,rh in product(range(-20,61),(.1,.3,.5,.7,.9)):
        b = Boundary(t,rh)
        q,w = b.loads(*x)
        qr,wr = b.bounds(*[(.8*v,1.2*v) for v in x])
        out.writerow([t,rh,q,w*3600000,*qr,*(a*3600000 for a in wr)])
