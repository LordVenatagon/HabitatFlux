"""Synthetic comparison, all powers in W. No fan or pressure loss model."""
from math import log, isfinite
from balance import Boundary, ratio, h, CP_DA, CP_V, H_FG_0
from limits import gas_floor, recovery, R_V


def loads(b, e=0.):
    """Equal dry flow. Reject supersaturated outlet states on either side."""
    if not 0 <= e <= 1:
        raise ValueError('invalid effectiveness')
    wo = ratio(b.t,b.rh,b.pressure)
    wi = ratio(b.target,b.humidity,b.pressure)
    for f in (e,1-e):
        w = (1-f)*wo+f*wi
        energy = (1-f)*h(b.t,wo)+f*h(b.target,wi)
        t = (energy-H_FG_0*w)/(CP_DA+CP_V*w)
        if w > ratio(t,1,b.pressure)+1e-12:
            return None
    # Only the heat and water differences scale. Gas exchange stays fixed.
    return b.loads((1-e)*gas_floor(b,.01)/3600,.8,3,1/3.6e6)


def thermal(b, q):
    return max(0.,q*(b.t-b.target)/(b.target+273.15))


def compare(b, q, r, alpha=.8, regen=3e6, hot=80., cold=10.):
    """Return condensation, membrane, adsorption input exergies and raw heat."""
    if not (0 < alpha <= 1 and hot > max(b.target,b.t) and r > 0
            and 0 < b.humidity <= 1 and all(map(isfinite,(q,r,regen,hot)))):
        raise ValueError('invalid comparison')
    ti,to,th = b.target+273.15,b.t+273.15,hot+273.15
    if regen*(1-ti/th) < R_V*ti*log(1/b.humidity):
        raise ValueError('regeneration below reversible bound')
    drive,_,left = recovery(b,q,r,cold)
    mem = r*R_V*ti*log(1/(alpha*b.humidity))
    heat = r*regen
    return (drive+thermal(b,-left), mem+thermal(b,q+mem),
            heat*(1-to/th)+thermal(b,q+heat), heat)


if __name__ == '__main__':
    for e in (0,.5):
        valid = wet = 0
        wins = [0]*3
        for t in range(-20,61):
            for rh in (.1,.3,.5,.7,.9):
                b = Boundary(t,rh)
                pair = loads(b,e)
                if pair is None:
                    continue
                valid += 1
                q,r = pair
                if r <= 0:
                    continue
                wet += 1
                row = compare(b,q,r)
                wins[row.index(min(row[:3]))] += 1
                if (t,rh) in [(26,.9),(35,.7),(60,.9)]:
                    print(e,t,rh,*[round(x,4) for x in (q,r*3.6e6,*row)])
        print(e,valid,wet,wins)
    for alpha,regen,cold in [(.2,3e6,10),(.1,3e6,10),(.1,2e6,10),(.1,3e6,5)]:
        counts = [0]*3
        for t in range(-20,61):
            for rh in (.1,.3,.5,.7,.9):
                b = Boundary(t,rh)
                q,r = loads(b)
                if r>0:
                    scores = compare(b,q,r,alpha,regen,cold=cold)[:3]
                    counts[scores.index(min(scores))] += 1
        print(alpha,regen,cold,counts)
