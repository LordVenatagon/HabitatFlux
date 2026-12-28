"""Single-zone reversible moisture storage. SI except temperature in deg C."""
from math import isfinite
import numpy as np
from scipy.integrate import solve_ivp
from response import (M,W,F,OLD,CP_DA,CP_V,Boundary,loads,control,rh)


def run(t,h,c=500.,capacity=.0001,tau=5.,delay=5.,recovery=30.,ds=.5):
    if not (all(map(isfinite,(c,capacity,tau,delay,recovery,ds))) and
            c>=0 and capacity>=0 and min(tau,delay,recovery,ds)>0):
        raise ValueError('invalid buffer or times')
    q,r = loads(Boundary(t,h))

    def exchange(x,y,z):
        return (capacity*max(-1.,min(1.,(rh(x,y)-.55)/.1))-z)/tau

    def free(time,state):
        x,y,z = state
        dz = exchange(x,y,z)
        dy = (r-OLD[1]-F*y-dz)/M
        heat,_ = control(q,r,x,y,0,dy,c)
        dx = (heat-OLD[0])/(M*(CP_DA+CP_V*(W+y))+c)
        return dx,dy,dz

    def temp(time,state):
        return 1-abs(state[0])

    def humid(time,state):
        return .05-abs(rh(*state[:2])-.55)

    def saturated(time,state):
        return 1-rh(*state[:2])
    saturated.terminal = True
    kwargs = dict(max_step=ds,rtol=1e-8,atol=(1e-10,1e-13,1e-13))
    s = solve_ivp(free,(0,delay),(0,0,0),events=(temp,humid,saturated),**kwargs)
    if s.status!=0:
        raise ValueError('outside vapor solution')
    x,y,z = s.y[:,-1]
    kind = min([(a[0],k) for a,k in zip(s.t_events,('T','RH')) if len(a)],
               default=(float('inf'),'-'))[1]
    def reset(time,state):
        u = 1-time/recovery
        return [exchange(x*u,y*u,state[0])]
    kwargs["atol"] = 1e-13
    sol = solve_ivp(reset,(0,recovery),[z],**kwargs)
    if not sol.success:
        raise ValueError('reset failed')
    end = sol.y[0,-1]
    return kind,x,rh(x,y),z,end


def poles(c,capacity,tau):
    """Jacobian at target with steady controls frozen."""
    from response import L
    slope = np.array([(rh(1e-5,0)-rh(-1e-5,0))/2e-5,
                      (rh(0,1e-8)-rh(0,-1e-8))/2e-8,0])
    dz = (capacity*slope/.1-[0,0,1])/tau
    cp = CP_DA+CP_V*W
    return np.linalg.eigvals(np.array([
        (L*dz-[.8+F*cp,0,0])/(M*cp+c),
        (-dz-[0,F,0])/M,dz]))


if __name__=='__main__':
    from collections import Counter
    for cap,tau in [(0,5),(.0001,30),(.0001,5),(.0005,5)]:
        rows = [run(t,h,capacity=cap,tau=tau) for t in range(-20,61)
                for h in (.1,.3,.5,.7,.9)]
        print(cap,tau,Counter(x[0] for x in rows),
              max(abs(x[-1]) for x in rows)*1e6,poles(500,cap,tau))
        print(rows[-1])
