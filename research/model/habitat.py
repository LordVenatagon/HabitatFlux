"""Two communicating control volumes. SI, degrees C, kg per kg dry air.
All defaults are synthetic test inputs. See NETWORK.md for limits.
"""
from dataclasses import dataclass
from math import exp, sqrt
from zone_model import (EPSILON, CP_DA, CP_V, H_FG_0, saturation_pressure_pa,
                        moist_air_enthalpy_j_kg_da as h)

FUSION = 334000.
RHO = 1.18  # fixed reference dry density


def sat(t):
    if not -40 <= t <= 80:
        raise ValueError("outside screening domain")
    return saturation_pressure_pa(t) if t >= 0 else 610.94 * exp(22.46*t/(272.62+t))


def ratio(t, rh, p):
    if not 0 <= rh <= 1 or not 70000 <= p <= 110000:
        raise ValueError("invalid boundary")
    v = rh*sat(t)
    return EPSILON*v/(p-v)


@dataclass(frozen=True)
class Room:
    t: float = 25
    rh: float = .5
    p: float = 101325
    radiant: float = 25
    dp: float = 0  # imposed loop pressure
    gases: tuple = (.2095, .00042, 0.)  # dry mole fractions


@dataclass(frozen=True)
class Cell:
    size: tuple = (.3, .2, .3)
    vent: float = .0004  # effective area of paired openings
    height: float = .2
    u: float = 2.0  # surface-to-room W/m2/K
    storage: float = 2500.  # J/m2/K
    sorption: float = .001  # kg/m2 at saturation

    @property
    def geometry(self):
        x, y, z = self.size
        if min(x,y,z,self.storage) <= 0 or min(self.vent,self.height,self.u,self.sorption) < 0:
            raise ValueError("invalid cell")
        return RHO*x*y*z, 2*(x*y+x*z+y*z)


@dataclass(frozen=True)
class Source:
    power: float = .45
    capacity: float = 100
    conductance: float = .024
    vapor_coeff: float = 2e-12  # kg/s/Pa
    oxygen: float = 1e-6  # mol/s
    rq: float = .8


@dataclass
class State:
    t: float
    w: float
    gases: tuple
    wall_j: float
    film: float = 0.
    bound: float = 0.
    fog: float = 0.  # retained bulk condensate per dry kg
    ice: float = 0.  # frozen subset of fog


def partition(energy, total, p):
    """Specific enthalpy and total water -> air, vapor, fog and ice per kg dry."""
    if total < 0:
        raise ValueError("negative water")
    dry_t = (energy-H_FG_0*total)/(CP_DA+CP_V*total)
    if dry_t >= -40 and total <= ratio(dry_t,1,p):
        return dry_t,total,0.,0.
    w0 = min(total,ratio(0,1,p))
    wet0 = h(0,w0)
    if wet0-FUSION*(total-w0) <= energy <= wet0:
        return 0.,w0,total-w0,(wet0-energy)/FUSION

    def at(t):
        w = min(total,ratio(t,1,p))
        condensed = total-w
        ice = condensed if t < 0 else 0.
        return h(t,w)+condensed*4180*t-ice*(FUSION+2080*t),w,condensed,ice

    lo,hi = -40.,80.
    if not at(lo)[0] <= energy <= at(hi)[0]:
        raise ValueError("enthalpy outside screening domain")
    for _ in range(54):
        mid = (lo+hi)/2
        if at(mid)[0] < energy:
            lo = mid
        else:
            hi = mid
    return mid,*at(mid)[1:]


def specific(s):
    return h(s.t,s.w)+4180*s.t*s.fog-s.ice*(FUSION+2080*s.t)


def surface(c, s):
    # Invert wall + condensate enthalpy. Liquid water at 0 C is zero.
    cap = c.storage*c.geometry[1] + 4180*s.bound
    if s.wall_j < -FUSION*s.film:
        return (s.wall_j+FUSION*s.film)/(cap+2100*s.film), s.film
    return max(0.,s.wall_j)/(cap+4180*s.film), -min(0.,s.wall_j)/FUSION


def initial(c, r):
    a = c.geometry[1]
    b = a*c.sorption*r.rh
    return State(r.t, ratio(r.t,r.rh,r.p), r.gases, (a*c.storage+4180*b)*r.t, 0., b)


def density(t,w,p):
    return p*(1+w)/(287.055*(273.15+t)*(1+w/EPSILON))


def exchange(area, height, rho1, rho2, dp=0):
    # Balanced loop, dp positive reinforces a warm interior.
    pressure = 9.81*height*(rho2-rho1)+dp
    return .62*area*sqrt(2*abs(pressure)/RHO)


def inventory(cells, states, bird=None, tb=39):
    energy = bird.capacity*tb if bird else 0.
    water = 0.
    for c,s in zip(cells,states):
        m = c.geometry[0]
        energy += m*specific(s)+s.wall_j
        water += m*(s.w+s.fog)+s.film+s.bound
    return energy,water


def advance(cells, states, r, dt, bird=None, tb=39., opening=.001,
            heat=(0.,0.), vapor=(0.,0.), tracer=(0.,0.), forced=(0.,0.)):
    """Explicit conservative update. Positive inputs enter air. No silent clipping."""
    if len(cells)!=2 or len(states)!=2 or dt<=0 or min(opening,*forced)<0:
        raise ValueError("invalid network")
    wr = ratio(r.t,r.rh,r.p)
    rho = [density(s.t,s.w,r.p) for s in states]
    mix = exchange(opening,min(c.height for c in cells),*rho)
    out, flows = [], []
    ej = wk = 0.
    next_tb = tb
    for i,(c,s) in enumerate(zip(cells,states)):
        m,a = c.geometry
        n = states[1-i]
        q = forced[i]+exchange(c.vent,c.height,rho[i],density(r.t,wr,r.p),r.dp)
        flows.append(q)
        f,k = RHO*q,RHO*mix
        if dt*(f+k) > .5*m:
            raise ValueError("reduce timestep for exchange")
        tw,_ = surface(c,s)
        pv = r.p*s.w/(EPSILON+s.w)
        speed = (q+mix)/(c.size[0]*c.size[1])
        wall_air = a*(3+5*sqrt(speed))*(tw-s.t)
        boundary = a*(c.u*(r.t-tw)+.85*5.670374419e-8*
                      ((273.15+r.radiant)**4-(273.15+tw)**4))
        # Surface transfer and reversible sorption. No drainage.
        film = max(-s.film/dt, 2e-8*a*(pv-sat(tw)))
        bound = (a*c.sorption*min(1,pv/sat(tw))-s.bound)/600
        capture = film+bound
        ext_w = f*(wr-s.w)+vapor[i]
        ext_h = f*(h(r.t,wr)-h(s.t,s.w))+heat[i]+vapor[i]*(H_FG_0+CP_V*s.t)
        ej += dt*(ext_h+boundary)
        wk += dt*ext_w
        air_w = ext_w+k*(n.w-s.w)-capture
        air_h = ext_h+k*(h(n.t,n.w)-h(s.t,s.w))+wall_air
        transfer = capture*(H_FG_0+CP_V*tw)
        wall = s.wall_j+dt*(boundary-wall_air+transfer)
        air_h -= transfer
        gas = [0.,0.,tracer[i]]
        if i==0 and bird:
            if min(bird.power,bird.oxygen,bird.rq,bird.vapor_coeff,bird.conductance)<0 or bird.capacity<=0:
                raise ValueError("invalid load")
            dry = bird.conductance*(1+sqrt(speed))*(tb-s.t)
            rad = .003*.9*5.670374419e-8*((tb+273.15)**4-(tw+273.15)**4)
            evap = bird.vapor_coeff*max(0,sat(tb)-pv)*(1+max(0,tb-39)*.2)
            hv = H_FG_0+CP_V*tb
            next_tb += dt*(bird.power-dry-rad-evap*(hv-4180*tb))/bird.capacity
            air_h += dry+evap*hv
            wall += dt*rad
            air_w += evap
            wk += dt*evap
            ej += dt*(bird.power+evap*4180*tb)
            gas[:2] = [-bird.oxygen,bird.oxygen*bird.rq]
        gases = tuple(s.gases[j]+dt/m*(f*(r.gases[j]-s.gases[j])+
                      k*(n.gases[j]-s.gases[j])+.028965*gas[j]) for j in range(3))
        t,w,fog,ice = partition(specific(s)+dt*air_h/m, s.w+s.fog+dt*air_w/m,r.p)
        if min(gases)<0 or sum(gases)>1 or s.bound+dt*bound<0:
            raise ValueError("invalid composition")
        out.append(State(t,w,gases,wall,max(0,s.film+dt*film),s.bound+dt*bound,fog,ice))
    return out,next_tb,(ej,wk),(*flows,mix)
