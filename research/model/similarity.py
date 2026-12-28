"""Dimensionless square-cavity verification of Box.momentum and projection."""
import numpy as np
from plume import Box,flux
from concurrent.futures import ProcessPoolExecutor

# de Vahl Davis 1983, table V: midline horizontal/vertical speed and mean Nu
REF = {1000:(3.649,3.697,1.118),10000:(16.178,19.617,2.243),
       100000:(34.73,68.59,4.519),1000000:(64.63,219.36,8.800)}


def central(v,a,b,k):
    return v*(a+b)/2-k*(b-a)


class Square(Box):
    def __init__(self,n,ra,scheme):
        self.shape = (n,n,1)
        self.dx = np.array([1/n,1/n,1e8])
        self.nu = .71
        self.gravity = ra*self.nu*298.15
        self.inertia = True
        self.vel = [np.zeros(np.array(self.shape)+e) for e in np.eye(3,dtype=int)]
        lam = -4*n*n*np.sin(np.pi*np.arange(n)/(2*n))**2
        self.eig = (lam[:,None]+lam[None,:])[...,None]
        self.eig[0,0,0] = 1
        self.s = np.zeros(self.shape+(2,))
        self.supply = np.zeros(2)
        self.theta = np.broadcast_to(.5-(np.arange(n)[:,None]+.5)/n,(n,n)).copy()
        self.n = n
        self.momentum_flux = self.scalar_flux = {'central':central,'upwind':flux}[scheme]

    def temp(self):
        return 25+self.theta[...,None]

    def advance(self):
        n = self.n
        vmax = sum(abs(v).max() for v in self.vel)
        dt = .78/(6*n*n+vmax*n)
        self.momentum(dt)
        change = np.zeros_like(self.theta)
        for a in (0,1):
            z = np.moveaxis(self.theta,a,0)
            v = np.moveaxis(self.vel[a][...,0],a,0)
            f = np.zeros_like(v)
            f[1:-1] = self.scalar_flux(v[1:-1],z[:-1],z[1:],n)
            if a==0:
                f[0] = 2*n*(.5-z[0])
                f[-1] = 2*n*(z[-1]+.5)
            np.moveaxis(change,a,0)[:] -= n*np.diff(f,axis=0)
        self.theta += dt*change
        return dt

    def metrics(self):
        n = self.n
        return np.array([abs(self.vel[0][n//2]).max(),abs(self.vel[1][:,n//2]).max(),
                         2*n*(.5-self.theta[0]).mean()])


def run(job):
    ra,n,scheme = job
    b = Square(n,ra,scheme)
    prev = b.metrics()
    time = 0
    ok = 0
    for j in range(30000):
        time += b.advance()
        if j%100==99:
            m = b.metrics()
            delta = max(abs(m-prev)/np.array(REF[ra]))
            ok = ok+1 if delta<1e-6 else 0
            prev = m
            if not np.isfinite(m).all() or abs(b.theta).max()>.501:
                raise ArithmeticError(job)
            if ok>=3:
                break
    return [*job,j+1,round(time,6),*np.round(m,6),*np.round(100*(m/REF[ra]-1),4),
            float(delta),float(abs(b.div()).max()),ok>=3]


if __name__=='__main__':
    import csv,sys
    jobs = [(r,n,s) for n in (16,32,48) for r in REF for s in ('upwind','central')
            if not (n==16 and r==1000000)]
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('Ra n scheme steps time u v Nu err_u_pct err_v_pct err_Nu_pct drift div stable'.split())
    with ProcessPoolExecutor(4) as pool:
        for row in pool.map(run,jobs):
            writer.writerow(row)
            sys.stdout.flush()
