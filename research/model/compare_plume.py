"""Paired transient washout, equal volume flow. Run as a script."""
from concurrent.futures import ProcessPoolExecutor
from plume import Box, Source
import numpy as np


def run(job):
    n,low,dt,mode = job
    b = Box(n,low,gravity=0 if mode=='neutral' else 9.81,
            inertia=mode!='linear',source=Source() if mode=='body' else None)
    b.s[...,5] = 1.
    base = b.inventory()
    for j in range(round(60/dt)):
        b.step(dt)
    error = abs(b.inventory()-base-b.budget)
    if error[0]>1e-6 or max(error[1:])>1e-9 or abs(b.div()).max()>1e-9:
        raise ArithmeticError(error)
    return job,b.probes_now().round(6).tolist()


if __name__ == '__main__':
    with ProcessPoolExecutor(4) as pool:
        jobs = [(n,low,dt,mode) for n,dt,mode in
                [(10,.05,'heat'),(10,.05,'neutral'),(10,.05,'linear'),
                 (10,.05,'body'),(10,.025,'heat'),(15,.025,'heat'),
                 (20,.025,'heat')] for low in (False,True)]
        for args,result in pool.map(run,jobs):
            print(args,result,flush=True)
