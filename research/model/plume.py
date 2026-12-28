"""Transient staggered-grid box experiment (SI, Celsius). See PLUME.md."""
import numpy as np
from scipy.fft import dctn, idctn

from habitat import RHO, Source, ratio, sat
from zone_model import CP_DA, CP_V, H_FG_0, EPSILON, moist_air_enthalpy_j_kg_da as h


def mid(x, axis):
    z = np.moveaxis(x, axis, 0)
    return np.moveaxis(.5*(z[1:]+z[:-1]), 0, axis)


def flux(v, a, b, k):
    return v*np.where(v >= 0, a, b) - k*(b-a)


def band(n, lo, hi):
    edges = np.linspace(0, 1, n+1)
    return np.maximum(0, np.minimum(edges[1:], hi)-np.maximum(edges[:-1], lo))/(hi-lo)


class Box:
    def __init__(self, n=10, low=False, flow=3/3600, depth=.2, nu=1e-4,
                 mixing=1e-4, gravity=9.81, source=None, inertia=True, vapor_diff=None):
        if n < 5 or depth <= 0 or min(flow,nu,mixing) < 0:
            raise ValueError("invalid grid or transport")
        self.shape = (2*n, n, max(3, round(depth*n/.3)))
        self.dx = np.array([.6,.3,depth])/self.shape
        self.mass = RHO*np.prod(self.dx)
        if vapor_diff is not None and (not np.isfinite(vapor_diff) or vapor_diff<0):
            raise ValueError("invalid vapor diffusivity")
        self.vapor_diff = mixing if vapor_diff is None else vapor_diff
        self.extra_mix = None
        self.nu,self.mix,self.gravity = nu,mixing,gravity
        self.source,self.inertia = source,inertia
        self.tb = 39.
        self.vel = [np.zeros(np.array(self.shape)+e) for e in np.eye(3,dtype=int)]
        self.eig = np.zeros(self.shape)
        for axis,m in enumerate(self.shape):
            lam = -4*np.sin(np.pi*np.arange(m)/(2*m))**2/self.dx[axis]**2
            np.moveaxis(self.eig,axis,-1)[:] += lam
        self.eig[0,0,0] = 1
        self.probes = []
        for y in (.1,.7):
            mask = np.einsum('i,j,k->ijk',band(2*n,.4,.6),band(n,y,y+.2),
                             band(self.shape[2],.25,.75))
            self.probes.append(mask)
        for side,y in [(0,.1 if low else .7),(-1,.7)]:
            self.vel[0][side] = flow*band(n,y,y+.2)[:,None]/(depth*self.dx[1])
        self.project(1.)
        w = ratio(25,.5,101325)
        self.supply = np.array([h(25,w),w,.2095,.00042,0.,0.])
        self.s = np.broadcast_to(self.supply,self.shape+(6,)).copy()
        self.wall = np.full((2,self.shape[0],self.shape[2]),25.)
        self.film = np.zeros_like(self.wall)
        self.area = self.dx[0]*self.dx[2]
        self.budget = np.zeros(6)

    def div(self):
        return sum(np.diff(v,axis=a)/self.dx[a] for a,v in enumerate(self.vel))

    def project(self,dt):
        rhs = self.div()
        if abs(rhs.mean()) > 1e-10:
            raise ValueError("unbalanced boundary flow")
        modes = dctn(rhs,type=2,norm='ortho')/self.eig
        modes[0,0,0] = 0
        phi = idctn(modes,type=2,norm='ortho')
        for a,v in enumerate(self.vel):
            np.moveaxis(v,a,0)[1:-1] -= np.moveaxis(np.diff(phi,axis=a),a,0)/self.dx[a]
        self.pressure = phi*RHO/dt

    def temp(self):
        return (self.s[...,0]-H_FG_0*self.s[...,1])/(CP_DA+CP_V*self.s[...,1])

    def speed(self):
        return np.sqrt(sum(mid(v,a)**2 for a,v in enumerate(self.vel)))

    def forcing(self, change):
        """Optional internal stresses and resistance before projection."""

    momentum_flux = staticmethod(flux)

    def momentum(self,dt):
        change = []
        for a,v in enumerate(self.vel):
            # Momentum control volumes interior along the component axis.
            acc = np.zeros_like(v)
            for b,u in enumerate(self.vel):
                z = np.moveaxis(v,b,0)
                adv = np.moveaxis(mid(u,a),b,0)
                k = self.nu/self.dx[b]
                if not self.inertia:
                    adv = np.zeros_like(adv)
                if a == b:
                    f = self.momentum_flux(adv,z[:-1],z[1:],k)
                    np.moveaxis(acc,b,0)[1:-1] -= np.diff(f,axis=0)/self.dx[b]
                else:
                    # mid(u,a) is defined at the interior a-faces only.
                    axis = a+1 if a<b else a
                    core = [slice(None)]*3
                    core[axis] = slice(1,-1)
                    zz = z[tuple(core)]
                    f = np.empty_like(adv)
                    f[1:-1] = self.momentum_flux(adv[1:-1],zz[:-1],zz[1:],k)
                    f[0] = -2*k*zz[0]
                    f[-1] = (adv[-1]+2*k)*zz[-1]
                    np.moveaxis(acc,b,0)[tuple(core)] -= np.diff(f,axis=0)/self.dx[b]
            change.append(acc)
        self.forcing(change)
        buoy = self.gravity*((self.temp()-25)/298.15+.608*(self.s[...,1]-self.supply[1]))
        change[1][:,1:-1] += mid(buoy,1)
        for a in range(3):
            self.vel[a] += change[a]*dt
        self.project(dt)

    def inventory(self):
        total = self.s.sum(axis=(0,1,2))*self.mass
        total[0] += self.area*np.sum((2500+4180*self.film)*self.wall)
        total[1] += self.area*self.film.sum()
        if self.source:
            total[0] += self.tb*self.source.capacity
        return total

    def step(self,dt,heat=.2,water=0.,outside=25.):
        def courant():
            extra = 0 if self.extra_mix is None else self.extra_mix.max()
            return dt*(sum(abs(v).max()/d for v,d in zip(self.vel,self.dx))
                       +4*(max(self.nu,self.mix,self.vapor_diff)+extra)*sum(self.dx**-2))
        if dt<=0 or courant()>.85:
            raise ValueError("reduce timestep")
        self.momentum(dt)
        if courant()>.85:
            raise ValueError("reduce timestep")
        ds = np.zeros_like(self.s)
        for a,u in enumerate(self.vel):
            z = np.moveaxis(self.s,a,0)
            v = np.moveaxis(u,a,0)[...,None]
            f = np.zeros(v.shape[:-1]+(6,))
            k = self.mix
            if self.extra_mix is not None:
                k = k + np.moveaxis(mid(self.extra_mix,a),a,0)[...,None]
            f[1:-1] = flux(v[1:-1],z[:-1],z[1:],k/self.dx[a])
            if self.vapor_diff!=self.mix:
                # Correct both dry-basis vapor and its transported enthalpy.
                # A shared turbulent increment cancels out of this difference.
                correction = (self.mix-self.vapor_diff)*np.diff(z[...,1],axis=0)/self.dx[a]
                f[1:-1,...,1] += correction
                f[1:-1,...,0] += correction*(H_FG_0+CP_V*mid(np.moveaxis(self.temp(),a,0),0))
            if a==0:
                f[0] = v[0]*self.supply
                f[-1] = v[-1]*z[-1]
                self.budget += dt*self.mass/self.dx[a]*(f[0]-f[-1]).sum(axis=(0,1))
            np.moveaxis(ds,a,0)[:] -= np.diff(f,axis=0)/self.dx[a]
        ds[...,4] += 1
        self.budget[4] += dt*self.mass*np.prod(self.shape)
        t,w = self.temp(),self.s[...,1]
        pv = 101325*w/(EPSILON+w)
        mask = self.probes[0]
        src = np.array([heat+water*(H_FG_0+CP_V*25),water,0.,0.,0.,0.])
        ext = src.copy()
        rad = 0.
        if self.source:
            b = self.source
            dry = b.conductance*(1+np.sqrt(np.sum(mask*self.speed())))*(self.tb-np.sum(mask*t))
            evap = b.vapor_coeff*max(0,sat(self.tb)-np.sum(mask*pv))*(1+.2*max(0,self.tb-39))
            rad = .003*.9*5.670374419e-8*((self.tb+273.15)**4-np.mean((self.wall+273.15)**4))
            vapor = evap*(H_FG_0+CP_V*self.tb)
            src[:4] += [dry+vapor,evap,-.028965*b.oxygen,.028965*b.oxygen*b.rq]
            ext = src.copy()
            ext[0] += b.power+evap*4180*self.tb-dry-vapor
            self.tb += dt*(b.power-dry-rad-vapor+evap*4180*self.tb)/b.capacity
        ds += mask[...,None]*src/self.mass
        self.budget += dt*ext
        for i,y in enumerate((0,-1)):
            tw = self.wall[i]
            if tw.min()<=0:
                raise ValueError("ice requires phase extension")
            ps = 610.94*np.exp(17.625*tw/(tw+243.04))
            capture = np.maximum(-self.film[i]/dt,2e-8*(pv[:,y]-ps))
            q = 3*(t[:,y]-tw)+capture*(H_FG_0+CP_V*tw)
            ds[:,y,:,0] -= self.area*q/self.mass
            ds[:,y,:,1] -= self.area*capture/self.mass
            boundary = 2*(outside-tw)
            self.budget[0] += dt*self.area*boundary.sum()
            energy = (2500+4180*self.film[i])*tw+dt*(boundary+q+rad/(2*self.area*tw.size))
            self.film[i] += dt*capture
            self.wall[i] = energy/(2500+4180*self.film[i])
        self.s += dt*ds
        t,w = self.temp(),self.s[...,1]
        if (not np.isfinite(self.s).all() or self.s[...,1:].min() < -1e-12
                or np.any(101325*w/(EPSILON+w)>610.94*np.exp(17.625*t/(t+243.04)))):
            raise ValueError("invalid state or fog outside spatial domain")

    def probes_now(self):
        return np.array([[np.sum(m*f) for f in (self.speed(),self.temp()-25,
                         1000*(self.s[...,1]-self.supply[1]),self.s[...,4],self.s[...,5])]
                         for m in self.probes])
