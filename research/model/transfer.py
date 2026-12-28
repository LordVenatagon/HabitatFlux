"""Frozen coefficients. Cross-condition speed extrema and end-region check."""
from concurrent.futures import ProcessPoolExecutor
import csv
import sys
import numpy as np
from wall_study import Wall
from plume import mid
from score_wall import observations

JOBS = [('base',39.9,20,121,.005,False),('selected',39.9,20,121,.005,False),
        ('selected',39.9,32,121,.005,False),('selected',39.9,20,121,.005,True),
        ('selected',19.6,20,121,.01,False),('selected',19.6,20,121,.01,True),
        ('selected',19.6,20,181,.005,False)]


def setup(job):
    label,delta,n,ny,dt,end = job
    selected = label=='selected'
    b = Wall(n,ny,3,7e-5 if selected else 1.5e-5,2.1e-5)
    b.length = .004 if selected else 0.
    b.conducting = end
    b.cold,b.hot = 24.9-delta/2,24.9+delta/2
    return b


def run(job):
    b = setup(job)
    _,delta,n,ny,dt,_ = job
    steps = round(20/dt)
    history = []
    for block in range(3):
        avg = np.zeros((n,ny))
        for _ in range(steps):
            b.evolve(dt)
            avg += mid(b.vel[1][:,:,1],1)/steps
        if not np.isfinite(avg).all() or abs(b.div()).max()>1e-8:
            raise ArithmeticError(job)
        history.append(avg)
    center = history[-1][:,ny//2]
    np.savez_compressed(f"transfer_{job[0]}_{delta}_{n}_{ny}_{int(b.conducting)}.npz",center=center,upper_field=history[-1])
    drift = np.max(abs(center-history[-2][:,ny//2]))
    pos = .9*ny-.5
    j = int(pos)
    upper = history[-1][:,j]*(1-(pos-j))+history[-1][:,j+1]*(pos-j)
    row = [*job,center.max(),center.min(),drift,upper.max(),upper.min()]
    if delta==19.6:
        y,data = list(observations())[-1]
        assert y==.9
        x,v = np.array(data[1]).T
        pred = np.interp(x,np.r_[0,(np.arange(n)+.5)*76/n,76],np.r_[0,upper,0])
        row.extend([max(abs(pred)),max(abs(v)),np.mean(abs(pred-v))])
    else:
        row.extend(['']*3)
    return row


if __name__=='__main__':
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('model delta n ny dt conducting vmax vmin drift top_max top_min top_sample_peak top_measured top_MAE'.split())
    with ProcessPoolExecutor(4) as pool:
        for row in pool.map(run,JOBS):
            writer.writerow(row)
            sys.stdout.flush()
