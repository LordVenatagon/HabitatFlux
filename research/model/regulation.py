"""Steady feasibility at fixed target. Flow in inlet m3/h, heat W, water g/h."""
from math import isfinite
from balance import Boundary, fresh_min, sat


def gas_floor(b, dry_mol_s):
    density = (b.pressure-b.rh*sat(b.t))/(287.055*(b.t+273.15))
    if not isfinite(dry_mol_s) or dry_mol_s < 0 or density <= 0:
        raise ValueError('invalid dry flow or density')
    return dry_mol_s*.028965*3600/density


def feasible(b, sources, flow, capacities):
    """sources=(UA, sensible, vapor kg/s), capacities=(heat,cool,add,remove)."""
    lo, hi = flow
    heat, cool, add, remove = capacities
    if not all(isfinite(x) and x >= 0 for x in (*flow,*capacities)) or hi < lo:
        raise ValueError('invalid limits')
    a = b.loads(0,*sources)
    z = b.loads(hi/3600,*sources)
    for i, scale, lower, upper, tol in [(0,1,-heat,cool,1e-9),
                                       (1,3.6e6,-add,remove,1e-9)]:
        offset = a[i]*scale
        slope = (z[i]-a[i])*scale/flow[1] if flow[1] else 0
        if slope == 0:
            if not lower-tol <= offset <= upper+tol:
                return None
            continue
        x,y = sorted(((lower-tol-offset)/slope,(upper+tol-offset)/slope))
        lo,hi = max(lo,x),min(hi,y)
        if lo > hi:
            return None
    return lo,hi


if __name__ == '__main__':
    from itertools import product
    sources = (.8,3,1/3.6e6)
    n = fresh_min(5e-6,6e-6,.0005,.001)
    cases = [Boundary(t,r) for t,r in product(range(-20,61),(.1,.3,.5,.7,.9))]
    for caps in [(0,0,0,0),(1000,1000,0,0),(0,0,1000,1000),(50,50,10,10)]:
        print(caps,sum(feasible(b,sources,(gas_floor(b,n),3),caps) is not None
                       for b in cases))
    for t,r in [(-20,.5),(20,.5),(35,.7),(60,.9)]:
        b = Boundary(t,r)
        for f in (gas_floor(b,n),3):
            q,w = b.loads(f/3600,*sources)
            print(t,r,round(f,4),round(q,3),round(w*3.6e6,3))
