"""Required capacities at fixed dry gas renewal. SI, Celsius."""
from math import expm1, isfinite, log1p
from paths import loads, Boundary
from limits import condensation
from habitat import sat


def contact(rate, difference, flow):
    """Invert rate = flow * difference * (1-exp(-K/flow))."""
    if not all(map(isfinite,(rate,difference,flow))) or min(rate,difference,flow)<=0:
        raise ValueError('positive rates required')
    x = rate/(flow*difference)
    return float('inf') if x>=1 else -flow*log1p(-x)


def swing(rate, half, tau_a, tau_d):
    """Total equilibrium water swing inventory, staggered symmetric cycle."""
    if not all(isfinite(x) and x>0 for x in (rate,half,tau_a,tau_d)):
        raise ValueError('positive times and load required')
    a,d = half/tau_a,half/tau_d
    return rate*2*half*(-expm1(-a-d))/(expm1(-a)*expm1(-d))


def required(b, flow=.002, cold=10., alpha=.8, half=300., tau=300., lift=5.):
    if not (0<alpha<1 and isfinite(lift) and lift>0):
        raise ValueError('invalid driving force')
    q,r = loads(b)
    pv = b.humidity*sat(b.target)
    out = dict(net_W=q,water_g_h=r*3.6e6,net_W_K=abs(q)/lift)
    if r>0:
        minimum,duty,extra,_ = condensation(b,q,r,cold)
        out.update(flow_floor_kg_s=minimum,
                   contact_kg_s=contact(r,r/minimum,flow),
                   cold_W=duty,return_W=extra,
                   membrane_kg_s_Pa=r/((1-alpha)*pv),
                   swing_kg=swing(r,half,tau,tau))
    elif r<0:
        out.update(evap_kg_s_Pa=-r/(sat(b.target)-pv))
    return out


if __name__ == '__main__':
    rows = [required(Boundary(t,rh)) for t in range(-20,61)
            for rh in (.1,.3,.5,.7,.9)]
    for t,rh in [(-20,.5),(35,.7),(60,.9)]:
        print(t,rh,required(Boundary(t,rh)))
    floors = [x['flow_floor_kg_s'] for x in rows if 'cold_W' in x]
    for flow in (.001,.002,.004,.01):
        print(flow,sum(v<flow for v in floors))
    print('max',max(floors),max(x.get('evap_kg_s_Pa',0) for x in rows))
    for cold in (5,10,15):
        for k in (.002,.004,.01):
            need = [required(Boundary(t,rh),.002,cold) for t in range(-20,61)
                    for rh in (.1,.3,.5,.7,.9)]
            print(cold,k,sum(x.get('contact_kg_s',float('inf'))<=k for x in need))
