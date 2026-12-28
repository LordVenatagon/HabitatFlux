"""Hidraulica 3/2014 table 1. RH in percentage points."""
import numpy as np
from habitat import sat

T = np.array([32.8,34.9,45.2,51.5,56.5,59.1,61,61,64.3,64.8,65.6,65.9,65.8])
RH = np.array([35,31.3,22.4,18.1,15.5,14.6,14.1,13.8,13.6,13.4,13.4,13.4,14])
TIME = np.arange(len(T))*15


def compare(minutes):
    t,r = (np.interp(minutes,TIME,a) for a in (T,RH))
    p = np.array([sat(v) for v in t])
    fixed = r[0]*p[0]/p
    sealed = fixed*(273.15+t)/(273.15+t[0])
    errors = [float(np.mean(abs(r[1:]-pred[1:]))) for pred in
              (fixed,sealed,np.full_like(t,r[0]))]
    return t,r,fixed,sealed,errors


if __name__=='__main__':
    for end in (165,90,180):
        print(end,compare(np.linspace(0,end,5)))
    print('native',compare(TIME[:12])[-1])
    print('vapor pressure ratio',RH[11]*sat(T[11])/(RH[0]*sat(T[0])))


def heat_score(values):
    a,b,c,d,e = values
    if a==b or not 0<(c-b)/(b-a)<1:
        raise ValueError('not a decaying increment')
    f = (c-b)/(b-a)
    p = c+f*(c-b)
    q = p+f*f*(c-b)
    return (p,q),(abs(p-d)+abs(q-e))/2,(abs(c-d)+abs(c-e))/2


BOX = (19.7,31.2,32.,32.2,31.9)
if __name__=='__main__':
    from itertools import product
    print(heat_score(BOX))
    diffs = []
    for shifts in product((-.2,.2),repeat=5):
        _,model,base = heat_score(np.array(BOX)+shifts)
        diffs.append(model-base)
    print(min(diffs),max(diffs))
