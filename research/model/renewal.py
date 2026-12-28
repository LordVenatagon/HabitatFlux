"""Finite-window apparent renewal. Same physical flow for all conserved fields."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from plume import Box,h


def run(job):
    n,depth,low,ach,delta,warm = job
    volume = .6*.3*depth
    duration = 3600/ach
    b = Box(n,low,flow=volume/duration,depth=depth)
    steps = 2*int(np.ceil(duration/(2*(.12 if n<=6 else .05))))
    dt = duration/steps
    b.s[...,5] = 1
    b.supply[0] = h(25+delta,b.supply[1])
    if warm:
        b.s[...,5] = 0.
        for _ in range(steps):
            b.step(dt,heat=0.)
        b.s[...,5] = 1.
    start = b.inventory()[5]
    for i in range(steps):
        b.step(dt,heat=0.)
        if i+1==steps//2:
            half = b.s[...,5].mean()
    c = b.s[...,5]
    err = abs(b.inventory()[5]-start-b.budget[5])/start
    if err>1e-9 or c.min()<=0 or c.max()>1+1e-9:
        raise ArithmeticError('tracer balance')
    return (*job,*(-np.log([half**2,c.mean(),*(np.sum(m*c) for m in b.probes)])),err)


def jobs():
    for n in (6,10):
        for depth,ach,delta in [(.2,24.55,0),(.3,24.55,0),(.2,49.1,0),
                                (.2,24.55,-2),(.2,24.55,2)]:
            for low in (False,True):
                yield n,depth,low,ach,delta,False


    for n,warm in [(10,True),(14,False)]:
        for delta in (0,-2,2):
            for low in (False,True):
                yield n,.2,low,24.55,delta,warm

if __name__=='__main__':
    import csv,sys
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('n depth low ach delta warm half mean lower upper residual'.split())
    with ProcessPoolExecutor(6) as pool:
        for row in pool.map(run,jobs()):
            out.writerow(row)
            sys.stdout.flush()
