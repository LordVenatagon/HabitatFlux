"""Warm spatial relaxation using the same conserved fluxes as Warm."""
from concurrent.futures import ProcessPoolExecutor
import csv
import sys
import numpy as np
from phase_flow import Warm,CP_DA,CP_V,H_FG_0,CL,P,saturation,density,shift,back,D,NU,ALPHA


class Lag(Warm):
    def __init__(self,n,tau,g=9.81):
        super().__init__(n,g=g)
        if not np.isfinite(tau) or tau<=0:
            raise ValueError('positive finite relaxation time required')
        self.tau = tau
        self.v = self.q.copy()

    @staticmethod
    def state(e,q,v):
        l = q-v
        if v.min()<0 or l.min() < -1e-14 or not np.isfinite(e+q+v).all():
            raise ValueError('invalid partition')
        t = (e-H_FG_0*v)/(CP_DA+CP_V*v+CL*l)
        if t.min()<=0 or t.max()>60:
            raise ValueError('warm conditions only')
        return t,v,l,density(t,v,P)*(1+q)/(1+v)

    def step(self,dt,power):
        def forward(e,q,u,v):
            t,_,l,rho = state = self.state(e,q,v)
            cfl = dt*(np.sum(abs(u).max(axis=(1,2)))/self.d+
                      4*max(NU,D,ALPHA,self.dl)/self.d**2+1/self.tau)
            if dt<=0 or cfl>.75 or dt/self.tau>.1:
                raise ValueError('reduce timestep')
            de,dq,du = self.transport(e,q,u,state)
            dv = (np.minimum(q,saturation(t))-v)/self.tau
            for i,a in enumerate(u):
                r = shift(v,i)
                f = a*np.where(a>=0,v,r)+D*(v-r)/self.d
                dv -= (f-back(f,i))/self.d
            return e+dt*(de+power),q+dt*dq,u+dt*du,v+dt*dv
        y = self.e,self.q,self.vel,self.v
        trial = forward(*forward(*y))
        new = tuple(.5*(a+b) for a,b in zip(y,trial))
        self.state(new[0],new[1],new[3])
        self.e,self.q,self.vel,self.v = new


def run(job):
    n,dt,tau = job
    b = Lag(n,tau)
    e0,q0 = b.e.mean(),b.q.mean()
    speed = err = water = peak = 0.
    for sign in (-1,1):
        power = sign*30*(1+.15*np.cos(b.x[:,None]))
        for j in range(round(60/dt)):
            b.step(dt,power)
            t,v,l,rho = b.state(b.e,b.q,b.v)
            peak = max(peak,l.mean())
            speed = max(speed,np.sqrt((b.vel**2).sum(axis=0).mean()))
            expected = e0-(1800 if sign==1 else 0)+sign*30*(j+1)*dt
            err = max(err,abs(b.e[:,:n].mean()-expected))
            water = max(water,abs(b.q[:,:n].mean()-q0))
        if sign<0:
            cold = t.mean()
    if err>1e-6 or water>1e-12 or abs(b.div(b.vel)).max()>1e-9:
        raise ArithmeticError('conservation')
    return [*job,cold,peak*1000,speed,l.mean()*1000,err,water]


if __name__=='__main__':
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('n dt tau cold_C peak_liquid_gkg peak_rms_ms final_cond_gkg err_Jkg err_kgkg'.split())
    with ProcessPoolExecutor(4) as pool:
        for row in pool.map(run,[(n,dt,tau) for tau in (1,10,60)
                                for n,dt in [(12,.1),(18,.1),(18,.05),(24,.05)]]):
            writer.writerow(row)
            sys.stdout.flush()
