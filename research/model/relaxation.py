"""Prescribed finite-rate vapor exchange at fixed total water and pressure."""
from math import isfinite
import csv
import sys
import numpy as np
from scipy.integrate import solve_ivp
from habitat import CP_DA, CP_V, H_FG_0, FUSION, h, partition, ratio, sat, EPSILON
from saturated import CL, DS, S, L, T, P, BETA, GAMMA, D, NU, ALPHA, CASES

CI = 2100.


def invert(e,q,v):
    """Equilibrate only the condensed phases for a given vapor inventory."""
    if not 0<=v<=q:
        raise ValueError('invalid water inventory')
    m = q-v
    a = e-H_FG_0*v
    c = CP_DA+CP_V*v
    if a < -FUSION*m:
        return (a+FUSION*m)/(c+CI*m),0.,m
    if a > 0:
        return a/(c+CL*m),m,0.
    ice = -a/FUSION
    return 0.,m-ice,ice


def integrate(q,e0,e1,seconds,tau,points=201,method='LSODA'):
    """Linear enthalpy ramp each way. Vapor relaxes toward min(q, saturation)."""
    if not (seconds>0 and tau>=0 and 0<=q and e0>e1 and points>=2):
        raise ValueError('invalid cycle')
    v = partition(e0,q,P)[1]
    history = []
    for first,last in [(e0,e1),(e1,e0)]:
        grid = np.linspace(0,seconds,points)
        def rate(t,y):
            e = first+(last-first)*t/seconds
            temp = invert(e,q,np.clip(y[0],0,q))[0]
            return [(min(q,ratio(temp,1,P))-y[0])/tau]
        if tau:
            result = solve_ivp(rate,(0,seconds),[v],method=method,t_eval=grid,
                               rtol=1e-10,atol=1e-13,max_step=seconds/50)
            if not result.success:
                raise ArithmeticError(result.message)
            vapor = result.y[0]
        for i,e in enumerate(np.linspace(first,last,points)):
            ref = partition(e,q,P)
            v = vapor[i] if tau else ref[1]
            if not isfinite(v) or not -1e-12<=v<=q+1e-12:
                raise ArithmeticError('solver left inventory interval')
            v = min(q,max(0.,v))
            t,liquid,ice = invert(e,q,v)
            residual = h(t,v)+CL*t*liquid+(CI*t-FUSION)*ice-e
            rh = P*v/(EPSILON+v)/sat(t)
            history.append((t,v,liquid,ice,rh,t-ref[0],residual))
    return np.array(history)


def stability(case,height,tau,dl=1e-6,liquid=.001):
    """Warm linear operator on vertical speed, temperature, total water and vapor."""
    if min(tau,liquid,height)<=0 or dl<0:
        raise ValueError('interior warm two-phase state required')
    gt,gq = np.array(CASES[case])/(9.81*np.array([BETA,GAMMA]))
    k2 = 2*(np.pi/height)**2
    c = CP_DA+CP_V*S+CL*liquid
    g = 9.81/2
    return np.array([[-NU*k2,g*BETA,-g/(1+S+liquid),g/(EPSILON+S)],
                     [-gt,-ALPHA*k2-L*DS/(c*tau),0,L/(c*tau)],
                     [-gq,0,-dl*k2,-(D-dl)*k2],
                     [-DS*gt,DS/tau,0,-D*k2-1/tau]])


def cases():
    for start,drop in [(25,1800),(3,9500),(-15,3000),(-20,3000),(55,3000),(60,3000)]:
        q = ratio(start,.98,P)
        e = h(start,q)
        for seconds in (15,60,240):
            for tau in (0,.1,1,10,60):
                a = integrate(q,e,e-drop,seconds,tau)
                yield [start,drop,seconds,tau,*np.round([a[200,0],max(abs(a[:,5])),
                       max(a[:,4]),1000*max(a[:,2]),1000*max(a[:,3]),
                       1000*sum(a[-1,2:4]),max(abs(a[:,6]))],10)]


if __name__=='__main__':
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('start_C drop_J_kg half_s tau_s cold_C max_delta_K peak_RH peak_liquid_gkg peak_ice_gkg final_cond_gkg residual_Jkg'.split())
    writer.writerows(cases())
