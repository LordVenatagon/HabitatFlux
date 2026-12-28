"""Steady target-reservoir comparisons. SI, deg C, positive heat removed."""
from math import log, isfinite
from balance import Boundary, CL, H_FG_0, CP_V, h, ratio
from regulation import gas_floor
from zone_model import R_V


def limits(b, q, r):
    if not all(map(isfinite,(q,r,b.t,b.target,b.humidity))) or not (
            0 < b.humidity <= 1 and b.t > -273.15 and b.target >= 0):
        raise ValueError('invalid reservoir')
    ti, to = b.target+273.15, b.t+273.15
    phase = r*(H_FG_0+(CP_V-CL)*b.target)
    lift = q*(to/ti-1)
    separation = r*R_V*to*log(1/b.humidity)
    return phase, q-phase, lift, separation, max(0.,lift+separation)


def condensation(b, q, r, cold=10.):
    """Saturated discharge. Liquid warms to target using indoor heat."""
    if not (0 <= cold < b.target and r > 0 and isfinite(r) and isfinite(q)):
        raise ValueError('liquid condensation only')
    wi = ratio(b.target,b.humidity,b.pressure)
    wc = ratio(cold,1.,b.pressure)
    if wc >= wi:
        raise ValueError('no humidity drop')
    flow = r/(wi-wc)
    duty = flow*(h(b.target,wi)-h(cold,wc))-r*CL*cold
    work = duty*max(0.,(b.t-cold)/(cold+273.15))
    return flow,duty,duty-q,work


def recovery(b, q, r, cold=10.):
    """Reject at hotter reservoir, recover usable heat first."""
    _,d,extra,_ = condensation(b,q,r,cold)
    work = d*(max(b.target,b.t)-cold)/(cold+273.15)
    used = min(max(0.,extra),d+work)
    return work,used,extra-used


if __name__ == '__main__':
    cases = wet = reheat = short = 0
    for t in range(-20,61):
        for rh in (.1,.3,.5,.7,.9):
            b = Boundary(t,rh)
            q,r = b.loads(gas_floor(b,.01)/3600,.8,3,1/3.6e6)
            row = limits(b,q,r)
            cases += 1
            if r > 0:
                wet += 1
                c = condensation(b,q,r)
                reheat += c[2]>0
                short += recovery(b,q,r)[2]>0
            if (t,rh) in [(-20,.5),(35,.7),(60,.9),(26,.9)]:
                print(t,rh,*[round(x,5) for x in (q,r*3.6e6,*row,*(c if r>0 else ()))])
    print(cases,wet,reheat,short)
