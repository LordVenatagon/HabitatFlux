"""Rectangular-domain sensitivity and reduced scalar transport. SI units."""
from itertools import product
from math import pi,sqrt,exp,isfinite
import csv
import sys
from balance import Boundary


def measures(dims,r=0.,kind='round'):
    """Interior volume and surface at fixed bounding spans. All 12 edges."""
    x,y,z = dims
    if not all(isfinite(v) for v in (x,y,z,r)) or min(dims)<=0 or not 0<=2*r<=min(dims):
        raise ValueError('invalid span or edge size')
    a,b,c = (v-2*r for v in dims)
    flat = 2*(a*b+b*c+c*a)
    if kind=='round':
        vol = a*b*c+flat*r+pi*r*r*(a+b+c)+4*pi*r**3/3
        area = flat+2*pi*r*(a+b+c)+4*pi*r*r
    elif kind=='bevel':
        vol = x*y*z-2*r*r*(x+y+z)+6*r**3
        area = flat+4*sqrt(2)*r*(x+y+z-4.5*r)
    else:
        raise ValueError('unknown edge')
    return vol,area


def rate(dims,modes,diff,exchange):
    """Decay of cosine mode in a sealed-wall diffusion field with uniform renewal."""
    if len(modes)!=3 or any(not isinstance(i,int) or i<0 for i in modes):
        raise ValueError('three nonnegative mode indices required')
    if not all(isfinite(x) and x>=0 for x in (diff,exchange)):
        raise ValueError('invalid rates')
    volume,_ = measures(dims)
    return exchange/volume+diff*pi*pi*sum((i/d)**2 for i,d in zip(modes,dims))


def amplitude(initial,source,k,t):
    """Constant modal forcing, including undamped inventory limit."""
    from math import expm1
    if t<0 or k<0:
        raise ValueError('negative time or decay')
    if k==0:
        return initial+t*source
    return initial*exp(-k*t)-source*expm1(-k*t)/k


def sweep():
    # Similarity study only. Compare with identical spans before edge trimming.
    for shape,f,kind in product([(1,1,1),(1,1,2),(1,2,2),(1,2,3),(1,1,4)],
                                (.01,.025,.05,.1),('round','bevel')):
        v0,a0 = measures(shape)
        v,a = measures(shape,f,kind)
        worst = flips = 0
        for t,rh in product(range(-20,61),(.1,.3,.5,.7,.9)):
            case = Boundary(t,rh)
            q,w = case.loads(3/3600,.8,3,1/3600000)
            q1,w1 = case.loads(3/3600,.8*a/a0,3,1/3600000)
            if w!=w1:
                raise ArithmeticError('identical vapor budgets expected')
            worst = max(worst,abs(q-q1))
            flips += int(q*q1<0)
        yield ['x'.join(map(str,shape)),f,kind,100*(1-v/v0),100*(1-a/a0),
               100*(v0/v-1),worst,flips]


if __name__=='__main__':
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('aspect fraction edge volume_loss_pct area_loss_pct renewal_gain_pct max_delta_W sign_flips'.split())
    out.writerows(sweep())
