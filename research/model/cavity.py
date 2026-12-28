"""Betts and Bokhari low-delta-T test. No measured profiles used here."""
import numpy as np
from plume import Box,flux,mid
from resistance import Screen


class Cavity(Box):
    cold,hot = 15.1,34.7

    def forcing(self,change):
        if self.cs:
            Screen.forcing(self,change)

    def __init__(self,n,ny,nz,nu,mixing,cs=0.):
        self.shape = (n,ny,nz)
        self.dx = np.array([.076,2.18,.52])/self.shape
        self.nu,self.mix,self.gravity = nu,mixing,9.81
        self.vel = [np.zeros(np.array(self.shape)+e) for e in np.eye(3,dtype=int)]
        self.extra_mix = None
        self.cs,self.peak = cs,0.
        self.drag = [0.]*3
        self.eig = np.zeros(self.shape)
        for axis,m in enumerate(self.shape):
            lam = -4*np.sin(np.pi*np.arange(m)/(2*m))**2/self.dx[axis]**2
            np.moveaxis(self.eig,axis,-1)[:] += lam
        self.eig[0,0,0] = 1
        self.inertia = True
        self.s = np.zeros(self.shape+(2,))
        self.supply = np.zeros(2)
        self.t = np.full(self.shape,24.9)

    def temp(self):
        return self.t

    def evolve(self,dt):
        self.momentum(dt)
        extra = 0 if self.extra_mix is None else self.extra_mix.max()
        cfl = dt*(sum(abs(v).max()/d for v,d in zip(self.vel,self.dx))
                  +4*(max(self.nu,self.mix)+extra)*sum(self.dx**-2))
        if cfl>.9:
            raise ValueError(cfl)
        change = np.zeros_like(self.t)
        for a,u in enumerate(self.vel):
            z = np.moveaxis(self.t,a,0)
            v = np.moveaxis(u,a,0)
            f = np.zeros_like(v)
            k = self.mix/self.dx[a]
            interior = k
            if self.extra_mix is not None:
                interior += np.moveaxis(mid(self.extra_mix,a),a,0)/self.dx[a]
            f[1:-1] = flux(v[1:-1],z[:-1],z[1:],interior)
            if a==0:
                f[0] = 2*k*(self.cold-z[0])
                f[-1] = 2*k*(z[-1]-self.hot)
            if a==1 and getattr(self,"conducting",False):
                end = (self.cold+(self.hot-self.cold)*(np.arange(self.shape[0])+.5)/self.shape[0])[:,None]
                f[0] = 2*k*(end-z[0])
                f[-1] = 2*k*(z[-1]-end)
            np.moveaxis(change,a,0)[:] -= np.diff(f,axis=0)/self.dx[a]
        self.t += dt*change

    def profile(self):
        nz = self.shape[2]//2
        y = self.shape[1]//2
        return np.stack([self.t[:,y,nz],mid(self.vel[1],1)[:,y,nz]],axis=1)


def predict(job):
    n,ny,nz,nu,mix,dt,*cs = job
    b = Cavity(n,ny,nz,nu,mix,*cs)
    history = []
    for _ in range(3):
        avg = np.zeros((n,2))
        steps = round(20/dt)
        for j in range(steps):
            b.evolve(dt)
            avg += b.profile()/steps
        history.append(avg)
    return job,history


JOBS = [(12,81,3,1e-4,1e-4,.02),(12,81,3,1.5e-5,2.1e-5,.02),
        (20,121,3,1e-4,1e-4,.01),(20,121,3,1.5e-5,2.1e-5,.01),
        (20,121,7,1.5e-5,2.1e-5,.01,.17),(20,121,7,1.5e-5,2.1e-5,.01)]


if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    import json
    with ProcessPoolExecutor(4) as pool:
        for job,hist in pool.map(predict,JOBS):
            print(json.dumps([job,np.array(hist).tolist()]),flush=True)
