"""Sensitivity only. No experimental data read in simulation."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from cavity import Cavity
from plume import mid


class Wall(Cavity):
    def forcing(self,change):
        if not self.length:
            return
        # Trial shear-dependent diffusivity for cross-gap transport only.
        dy = self.dx[0]
        x = np.arange(1,self.shape[0])*dy
        ell = np.minimum(.41*np.minimum(x,.076-x),self.length)[:,None,None]
        shear = np.diff(self.vel[1],axis=0)/dy
        eddy = ell**2*abs(shear)
        stress = eddy*shear
        change[1][:,1:-1] += np.diff(np.pad(stress[:,1:-1],((1,1),(0,0),(0,0))),axis=0)/dy
        self.cross = mid(eddy,1)/.85

    def evolve(self,dt):
        old = self.t.copy()
        super().evolve(dt)
        if self.length:
            if dt*self.cross.max()/self.dx[0]**2>.25:
                raise ValueError("eddy limit")
            f = self.cross*np.diff(old,axis=0)/self.dx[0]
            self.t += dt*np.diff(np.pad(f,((1,1),(0,0),(0,0))),axis=0)/self.dx[0]


def run(job):
    tag,n,ny,dt,end,nu,length = job
    b = Wall(n,ny,3,nu,2.1e-5)
    b.conducting,b.length = end,length
    history = []
    steps = round(20/dt)
    for window in range(3):
        avg = np.zeros((n,ny,2))
        for _ in range(steps):
            b.evolve(dt)
            avg[:,:,0] += b.t[:,:,1]/steps
            avg[:,:,1] += mid(b.vel[1][:,:,1],1)/steps
        if abs(b.div()).max()>1e-8 or not np.isfinite(avg).all():
            raise ArithmeticError(tag)
        history.append(avg)
    np.savez_compressed(tag+'.npz',profiles=history)
    return tag,abs(avg[:,ny//2,1]).max()


JOBS = [(label,20,121,.01,end,nu,ell) for label,end,nu,ell in [
    ('base',False,1.5e-5,0),('end',True,1.5e-5,0),
    ('stress',False,1e-4,0),('wall',False,1.5e-5,.004)]]
JOBS += [('step',20,121,.005,False,1.5e-5,0),
         ('gap',32,121,.005,False,1.5e-5,0),
         ('height',20,181,.005,False,1.5e-5,0)]


JOBS += [('combined',20,121,.01,False,1e-4,.004),
         ('stress_fine',32,121,.005,False,1e-4,0)]

if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        for result in pool.map(run,JOBS):
            print(result,flush=True)
