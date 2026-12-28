"""Interior Smagorinsky stresses and permeable geometry for plume.Box."""
from itertools import combinations
import numpy as np
from plume import Box, mid, band


def interior(axis):
    index = [slice(None)]*3
    index[axis] = slice(1,-1)
    return tuple(index)


class Screen(Box):
    def __init__(self,n,share,geometry='empty',cs=None,rate=8.):
        if not 0<=share<=1 or rate<0 or (cs is not None and cs<0):
            raise ValueError("invalid supply, resistance or closure")
        self.cs = cs
        super().__init__(n,nu=.0001 if cs is None else 1.5e-5,
                         mixing=.0001 if cs is None else 2.1e-5)
        inlet = np.zeros(n)
        for y,f in ((.2,share),(.8,1-share)):
            if f:
                inlet += f*band(n,y-.1*f,y+.1*f)
        self.vel[0][0] = (3/3600)*inlet[:,None]/(.2*self.dx[1])
        self.project(1.)
        x,y,z = np.ogrid[tuple(slice(m) for m in self.shape)]
        x,y,z = ((a+.5)*d for a,d in zip((x,y,z),self.dx))
        block = np.zeros(self.shape,dtype=bool)
        if geometry in ('lower','upper','pair'):
            for center in {'lower':[.06],'upper':[.24],'pair':[.06,.24]}[geometry]:
                block |= ((x-.18)**2+(y-center)**2<.03**2) & (abs(z-.10)<.08)
        elif geometry!='empty':
            raise ValueError("unknown geometry")
        self.drag = [rate*mid(block.astype(float),a) for a in range(3)]
        self.peak = 0.

    def forcing(self,change):
        for a in range(3):
            change[a][interior(a)] -= self.drag[a]*self.vel[a][interior(a)]
        if not self.cs:
            return
        diag = [np.diff(u,axis=a)/self.dx[a] for a,u in enumerate(self.vel)]
        norm2 = 2*sum(d*d for d in diag)
        shear = {}
        for a,b in combinations(range(3),2):
            g = (np.diff(self.vel[a][interior(a)],axis=b)/self.dx[b]
                 +np.diff(self.vel[b][interior(b)],axis=a)/self.dx[a])
            pad = [(0,0)]*3
            pad[a] = pad[b] = (1,1)
            shear[a,b] = np.pad(g,pad)
            norm2 += mid(mid(shear[a,b]**2,a),b)
        eddy = (self.cs*np.prod(self.dx)**(1/3))**2*np.sqrt(norm2)
        self.peak = max(self.peak,float(eddy.max()))
        self.extra_mix = eddy/.7
        for a in range(3):
            change[a][interior(a)] += np.diff(2*eddy*diag[a],axis=a)/self.dx[a]
        for (a,b),g in shear.items():
            edge = g[interior(a)][interior(b)]
            edge *= mid(mid(eddy,a),b)
            change[a][interior(a)] += np.diff(g[interior(a)],axis=b)/self.dx[b]
            change[b][interior(b)] += np.diff(g[interior(b)],axis=a)/self.dx[a]

    def step(self,dt,**kw):
        if dt*max(d.max() for d in self.drag)>.5:
            raise ValueError("reduce drag timestep")
        super().step(dt,**kw)


def trial(job):
    b = Screen(*job)
    b.s[...,5] = 1.
    base = b.inventory()
    for _ in range(2400):
        b.step(.025)
    err = abs(b.inventory()-base-b.budget)
    if err[0]>1e-6 or max(err[1:])>1e-9 or abs(b.div()).max()>1e-9:
        raise ArithmeticError(err)
    c = b.s[...,5]
    return (*job,*b.probes_now()[:,4],c.mean(),np.quantile(c,.95),c.max(),
            (c>.2).mean(),b.peak)


if __name__=='__main__':
    import csv,sys
    from concurrent.futures import ProcessPoolExecutor
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('n share geometry Cs A B mean p95 max fraction_over_20pct peak_eddy'.split())
    jobs = [(20,f,g,cs) for g,cs in [('empty',None),('empty',0.),('empty',.17),
                                     ('lower',.17),('upper',.17),('pair',.17)]
            for f in (0,.5,1)]
    with ProcessPoolExecutor(4) as pool:
        for row in pool.map(trial,jobs):
            writer.writerow(row)
            sys.stdout.flush()
