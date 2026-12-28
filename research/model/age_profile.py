"""H2: decay integral from a uniform tracer after one nominal turnover."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from plume import Box,h

# AIVC 1999 paper 054, Table 1, B and C only. Minutes.
OBS = ((.8,18,4,79,3),(1.7,4,2,37,3),(2.2,3,3,25,4),(3.5,3,2,11,2))


def profile(n):
    tau = 3600/24.55
    steps = int(np.ceil(tau/(.15 if n==6 else .11)))
    dt = tau/steps
    b = Box(n,True,flow=.036/tau)
    b.supply[0] = h(23,b.supply[1])
    for _ in range(steps):
        b.step(dt,heat=0.)
    b.s[...,5] = 1.
    start = b.inventory()[5]
    integral = np.zeros(b.shape)
    def read(c):
        return [float(np.sum(m*c)) for m in b.probes]+[float(c.mean())]
    for cycle in range(1,31):
        for _ in range(steps):
            integral += b.s[...,5]*(dt/2)
            b.step(dt,heat=0.)
            integral += b.s[...,5]*(dt/2)
        if cycle==1:
            one = read(b.s[...,5])
        if cycle==6:
            six = read(integral/tau)
        if cycle>=8 and b.s[...,5].max()<1e-5:
            break
    tail = b.s[...,5].max()
    err = abs(b.inventory()[5]-start-b.budget[5])/start
    if tail>=1e-5 or err>1e-9:
        raise ArithmeticError((tail,err))
    return n,cycle,*one,*six,*read(integral/tau),tail,err


if __name__=='__main__':
    import csv,sys
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('n periods c_low c_high c_avg six_low six_high six_avg age_low age_high age_avg residual_max balance'.split())
    with ProcessPoolExecutor(2) as pool:
        out.writerows(pool.map(profile,[6,8]))
