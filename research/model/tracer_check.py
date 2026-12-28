"""Parallel limited tracer on the same face velocities as the upwind reference."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from plume import mid
from resistance import Screen


def slope(z):
    d = np.diff(z,axis=0)
    a,b = d[:-1],d[1:]
    s = np.zeros_like(z)
    s[1:-1] = .5*(np.sign(a)+np.sign(b))*np.minimum(abs(a),abs(b))
    return s


def limited_step(box,c,dt):
    delta = np.zeros_like(c)
    loss = 0.
    for a,u in enumerate(box.vel):
        z = np.moveaxis(c,a,0)
        v = np.moveaxis(u,a,0)
        s = slope(z)
        speed = v[1:-1]
        donor = np.where(speed>=0,z[:-1]+.5*s[:-1],z[1:]-.5*s[1:])
        k = box.mix
        if box.extra_mix is not None:
            k += np.moveaxis(mid(box.extra_mix,a),a,0)
        f = np.zeros_like(v)
        f[1:-1] = speed*donor-k*np.diff(z,axis=0)/box.dx[a]
        if a==0:
            f[-1] = v[-1]*z[-1]
            loss = f[-1].sum()*dt/box.dx[a]
        np.moveaxis(delta,a,0)[:] -= np.diff(f,axis=0)/box.dx[a]
    c += delta*dt
    if not (-1e-10 <= c.min() and c.max() <= 1+1e-10):
        raise ArithmeticError("tracer bounds")
    return loss


def run(share):
    b = Screen(20,share,'empty',.17)
    b.s[...,5] = 1
    c = np.ones(b.shape)
    lost = 0.
    for _ in range(2400):
        b.step(.025)
        lost += limited_step(b,c,.025)
    if abs(c.sum()+lost-c.size)>1e-7:
        raise ArithmeticError("tracer inventory")
    return share, [tuple(round(float(x),5) for x in
                   (np.sum(t*b.probes[0]),np.sum(t*b.probes[1]),t.mean(),np.quantile(t,.95)))
                   for t in (b.s[...,5],c)]


if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        for row in pool.map(run,[0,.5,1]):
            print(row,flush=True)
