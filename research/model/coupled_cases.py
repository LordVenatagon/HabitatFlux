"""Verification cases for the reduced rectangular model."""
from coupled import Region,Load,Room,RHO,MOLAR,AXES
from habitat import ratio, h, partition, sat
import numpy as np
import csv,sys

DIMS = [(.3,.3,.3),(.3,.3,.6),(.3,.45,.9)]
MIX = .00025


def source(case):
    return Load(sensible={'dry':.25,'wet':-1.,'frost':-.6}[case],
                vapor=1.2e-7,vapor_c=25.,oxygen=1e-6,carbon=8e-7,tracer=1.e-7)


def experiment(case,dims,n,dt,wall=False):
    length = dims[-1]
    grid = tuple(round(x*n/.3) for x in dims)
    room = {'dry':Room(25,.5),'wet':Room(25,.995),'frost':Room(-2,.99)}[case]
    # Same 120 s renewal time, same source per dry mass at every volume.
    vol = np.prod(dims)
    mass = RHO*vol
    flow = mass/120*287.055*(room.t+273.15)/(room.p-room.rh*sat(room.t))
    b = Region(dims,grid,room,flow,MIX,2 if wall else 0.)
    profile = np.cos(np.pi*(np.arange(grid[-1])+.5)/grid[-1])
    weight = np.broadcast_to(1+.7*profile,grid)
    load = source(case)
    factor = vol/.027
    load = Load(load.sensible*factor,load.vapor*factor,25.,load.oxygen*factor,
                load.carbon*factor,load.tracer*factor)
    for _ in range(round(60/dt)):
        b.step(dt,room,load,weight)
    obs = b.read()
    residual = abs(b.residual())
    if max(residual/[1e-6,1e-12,1e-10,1e-10,1e-10])>1:
        raise ArithmeticError(residual)
    if wall:
        return obs
    # Continuous Neumann solution evaluated at cell centres. Independent time integration.
    k = 1/120
    eta = k+MIX*(np.pi/length)**2
    age = (1-np.exp(-60*k))/k+.7*profile*(1-np.exp(-60*eta))/eta
    rate = np.array([load.sensible+load.vapor*(2501000+1860*25),
                     load.vapor,-load.oxygen*MOLAR,load.carbon*MOLAR,load.tracer*MOLAR])/mass
    w = ratio(room.t,room.rh,room.p)
    exact = np.array([h(room.t,w),w,*room.gases])+age[:,None]*rate
    phase = np.array([partition(e,q,room.p) for e,q in exact[:,:2]])
    t,v,cond,ice = phase.T
    rh = room.p*v/(287.055/461.5+v)/np.array([sat(x) for x in t])
    target = np.column_stack((t,rh,v,cond-ice,ice,exact[:,2:]))
    errors = np.max(abs(obs-target),axis=AXES)*[1,100,1000,1000,1000,1e6,1e6,1e6]
    return [case,'x'.join(map(str,dims)),n,dt,*errors,*residual]


if __name__=='__main__':
    w = csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('case dims n dt T_K RH_pp vapor_gkg liquid_gkg ice_gkg O2_ppm CO2_ppm tracer_ppm J kg O2_mol CO2_mol tracer_mol'.split())
    for case in ('dry','wet','frost'):
        for dims in DIMS:
            for n,dt in ((2,2.),(4,1.),(8,.5)):
                w.writerow(experiment(case,dims,n,dt))
            sys.stdout.flush()
