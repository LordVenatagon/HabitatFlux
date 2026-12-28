"""Conservative rectangular reduction. Dry-mass basis, SI and degrees Celsius."""
from dataclasses import dataclass
import numpy as np
from scipy.fft import dctn,idctn
from habitat import (Room,RHO,EPSILON,CP_DA,CP_V,H_FG_0,h,ratio,FUSION,sat)
from regular_domain import measures
from balance import Boundary,CL

MOLAR = .028965
AXES = (0,1,2)


@dataclass(frozen=True)
class Load:
    sensible: float = 0.       # W
    vapor: float = 0.          # kg/s
    vapor_c: float = 25.
    oxygen: float = 0.         # mol/s consumed
    carbon: float = 0.         # mol/s released
    tracer: float = 0.         # mol/s released
    extract: float = 0.        # net W removed
    drain: float = 0.          # kg/s liquid removed, negative for addition
    liquid_c: float = 25.

    def vector(self):
        if (not np.isfinite(list(vars(self).values())).all() or
                min(self.vapor,self.oxygen,self.carbon,self.tracer,self.liquid_c)<0):
            raise ValueError('invalid load')
        power = (self.sensible-self.extract+self.vapor*(H_FG_0+CP_V*self.vapor_c)
                 -self.drain*CL*self.liquid_c)
        return np.array([power,self.vapor-self.drain,-self.oxygen,self.carbon,self.tracer])


def inlet(r):
    q = ratio(r.t,r.rh,r.p)
    y = np.array([h(r.t,q),q,*r.gases])
    if y.shape!=(5,) or not np.isfinite(y).all() or min(r.gases)<0 or sum(r.gases)>1:
        raise ValueError('invalid boundary')
    return y


def decode(y,p):
    if (not np.isfinite(y).all() or np.any(y[...,1:]< -1e-13) or
            np.any(y[...,2:].sum(axis=-1)>1+1e-13)):
        raise ValueError('invalid inventory')
    flat = y.reshape(-1,5)
    v = np.maximum(flat[:,1],0)
    t = (flat[:,0]-H_FG_0*v)/(CP_DA+CP_V*v)
    cond,ice = np.zeros_like(t),np.zeros_like(t)
    def ps(temp):
        return 610.94*np.exp(np.where(temp>=0,17.625*temp/(temp+243.04),
                                      22.46*temp/(temp+272.62)))
    wet = (t< -40)|(t>80)|(p*v/(EPSILON+v)>ps(np.clip(t,-40,80)))
    if wet.any():
        if p==101325 and np.all((t[wet]>=0)&(t[wet]<60)):
            from phase_flow import equilibrium
            out = equilibrium(flat[wet,0],v[wet])
            t[wet],v[wet],cond[wet] = out[:3]
        else:
            # Monotone enthalpy inversion, including the melting plateau.
            energy,total = flat[wet,0],v[wet]
            def curve(x):
                vapor = np.minimum(total,EPSILON*ps(x)/(p-ps(x)))
                mass = total-vapor
                enthalpy = h(x,vapor)+mass*np.where(x<0,2100*x-FUSION,CL*x)
                return enthalpy,vapor,mass
            lo,hi = np.full_like(total,-40.),np.full_like(total,80.)
            if np.any(energy<curve(lo)[0]-1e-8) or np.any(energy>curve(hi)[0]+1e-8):
                raise ValueError('outside equilibrium range')
            e0,_,m0 = curve(0.)
            plateau = (energy<=e0)&(energy>=e0-FUSION*m0)
            for _ in range(46):
                x = (lo+hi)/2
                below = curve(x)[0]<energy
                lo,hi = np.where(below,x,lo),np.where(below,hi,x)
            x = np.where(plateau,0.,(lo+hi)/2)
            _,v[wet],cond[wet] = curve(x)
            t[wet] = x
            ice[wet] = np.where(plateau,(e0-energy)/FUSION,np.where(x<0,cond[wet],0.))
    rh = p*v/(EPSILON+v)/ps(t)
    return np.column_stack((t,rh,v,cond-ice,ice,flat[:,2:])).reshape(y.shape[:-1]+(8,))


class Region:
    """Uniform balanced renewal, isotropic equal mixing, boundary surface heat flux."""
    def __init__(self,dims,grid,initial,flow=0.,mix=0.,u=0.):
        self.volume,self.area = measures(dims)
        if len(grid)!=3 or any(not isinstance(n,int) or n<1 for n in grid):
            raise ValueError('invalid resolution')
        if not np.isfinite([flow,mix,u]).all() or min(flow,mix,u)<0:
            raise ValueError('invalid transport')
        self.grid,self.p,self.flow,self.u = grid,initial.p,flow,u
        self.y = np.broadcast_to(inlet(initial),(*grid,5)).copy()
        self.mass = RHO*self.volume
        self.count = int(np.prod(grid))
        self.scale = self.mass*np.array([1.,1.,1/MOLAR,1/MOLAR,1/MOLAR])
        self.faces = np.zeros(grid)
        self.wall = np.zeros(grid)
        # Reference sensible conductivity. One-cell directions use a lumped UA.
        self.mix = mix
        k_ref = RHO*mix*(CP_DA+CP_V*self.y[0,0,0,1])
        self.loss = np.zeros(grid)
        for a,(length,n) in enumerate(zip(dims,grid)):
            dx = length/n
            vec = np.moveaxis(self.faces,a,0)
            for side in [0,-1]:
                area = self.volume/(self.count*dx)
                vec[side] += area
                u_face = u/(1+u*dx/(2*k_ref)) if n>1 and k_ref>0 else u
                np.moveaxis(self.wall,a,0)[side] += u_face*area
            lam = 4*mix*(np.sin(np.arange(n)*np.pi/(2*n))/dx)**2
            np.moveaxis(self.loss,a,-1)[:] += lam
        self.budget = np.zeros(5)
        self.start = self.inventory()

    def inventory(self):
        return self.scale*self.y.mean(axis=AXES)

    def read(self):
        return decode(self.y,self.p)

    def demand(self,room,target,load):
        if self.count!=1:
            raise ValueError("uniform demand requires one mixed region")
        if room.p!=self.p or target.p!=self.p or load.vapor_c!=target.t:
            raise ValueError('requires common pressure and vapor at target')
        if load.drain or load.extract:
            raise ValueError('pass uncontrolled sources')
        load.vector()
        b = Boundary(room.t,room.rh,target.t,target.rh,self.p)
        return b.loads(self.flow,self.u*self.area,load.sensible,load.vapor)

    def step(self,dt,room,load=Load(),weight=None):
        if room.p!=self.p or not np.isfinite(dt) or dt<=0:
            raise ValueError('constant pressure and positive dt required')
        source = load.vector()
        if weight is None:
            weight = np.ones(self.grid)
        weight = np.asarray(weight,float)
        if (weight.shape!=self.grid or not np.isfinite(weight).all() or
                weight.min()<0 or weight.mean()<=0):
            raise ValueError('invalid source distribution')
        shape = weight/weight.mean()
        ambient = inlet(room)
        m = self.flow*(self.p-room.rh*sat(room.t))/(287.055*(room.t+273.15))
        k = m/self.mass
        ht = self.wall*self.count/self.mass
        if dt*(k+ht.max()/1006)>.5:
            raise ValueError('reduce external exchange step')
        prop = np.exp(-self.loss[...,None]*dt/2)

        def diffuse(a):
            if not self.loss.any():
                return a
            return idctn(dctn(a,axes=AXES,norm='ortho')*prop,axes=AXES,norm='ortho')

        def external(a):
            wall = ht*(room.t-decode(a,self.p)[...,0])
            dy = k*(ambient-a)+shape[...,None]*source/self.scale
            dy[...,0] += wall
            boundary = k*(ambient-a.mean(axis=AXES))*self.scale+source
            boundary[0] += wall.mean()*self.mass
            return dy,boundary

        old = diffuse(self.y)
        f,q = external(old)
        g,r = external(old+dt*f)
        new = diffuse(old+.5*dt*(f+g))
        decode(new,self.p)
        self.y = new
        self.budget += .5*dt*(q+r)

    def residual(self):
        return self.inventory()-self.start-self.budget
