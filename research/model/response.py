"""Target-relative dry-air balance. SI, Celsius. Synthetic step from target ambient."""
from math import isfinite
from scipy.integrate import solve_ivp
from paths import Boundary, loads, CP_DA, CP_V, H_FG_0
from habitat import RHO, EPSILON, ratio, sat
from balance import CL

M = .036*RHO
F = .01*.028965
W = ratio(26,.55,101325)
L = H_FG_0+(CP_V-CL)*26
OLD = loads(Boundary(26,.55))


def rh(x,y):
    return 101325*(W+y)/(EPSILON+W+y)/sat(26+x)


def control(q,r,x,y,dx,dy,c):
    cp = CP_DA+CP_V*(W+y)
    water = r-F*y-M*dy
    heat = q+L*(water-r)-(.8+F*cp)*x-(M*cp+c)*dx-M*CP_V*x*dy
    return heat,water


def step(t,h,c=0.,delay=5.,recover=30.,horizon=120.):
    if not all(map(isfinite,(c,delay,recover,horizon))) or not (
            c>=0 and 0<=delay<=horizon and recover>0 and horizon>0):
        raise ValueError('invalid timing or storage')
    q,r = loads(Boundary(t,h))
    def rhs(time,state):
        x,y = state
        dy = (r-OLD[1]-F*y)/M
        heat,_ = control(q,r,x,y,0,dy,c)
        return [(heat-OLD[0])/(M*(CP_DA+CP_V*(W+y))+c),dy]
    def temp(time,state):
        return 1-abs(state[0])
    def humid(time,state):
        return .05-abs(rh(*state)-.55)
    def saturated(time,state):
        return 1-rh(*state)
    saturated.terminal = True
    sol = solve_ivp(rhs,(0,horizon),(0,0),events=(temp,humid,saturated),
                    dense_output=True,rtol=1e-9,atol=(1e-11,1e-14),max_step=2)
    if not sol.success or sol.t[-1]<delay:
        raise ValueError('delay outside vapor-only solution')
    events = [(a[0],name) for a,name in zip(sol.t_events,('T','RH')) if len(a)]
    first,kind = min(events,default=(float('inf'),'-'))
    x,y = sol.sol(delay)
    def ramp(s):
        return control(q,r,x*(1-s),y*(1-s),-x/recover,-y/recover,c)
    a,b,d = (ramp(s)[0] for s in (0,.5,1))
    quad = 2*(a+d-2*b)
    peak = [abs(a),abs(d),abs(q)]
    if quad:
        u = (a-d+quad)/(2*quad)
        if 0<u<1:
            peak.append(abs(ramp(u)[0]))
    water = max(abs(r),abs(ramp(0)[1]),abs(ramp(1)[1]))
    return first,kind,float(x),float(y),float(max(peak)-abs(q)),float((water-abs(r))*3.6e6)


if __name__=='__main__':
    for c in (0,500):
        rows = [step(t,h,c) for t in range(-20,61) for h in (.1,.3,.5,.7,.9)]
        print(c,[sum(v[1]==k for v in rows) for k in ('T','RH','-')],
              [sum(v[0]<=d for v in rows) for d in (1,5,10,30)],min(rows)[0])
        for t,h in [(-20,.5),(35,.7),(60,.9)]:
            f,k,x,y,q,r = step(t,h,c)
            print(t,h,k,*[round(float(z),4) for z in (f,x,100*rh(x,y),q,r)])
