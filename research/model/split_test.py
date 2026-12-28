"""Split the same open area and flow between high and low slots."""
from concurrent.futures import ProcessPoolExecutor
from plume import Box, band
import numpy as np


def run(job):
    n, share, k = job
    b = Box(n, nu=k, mixing=k)
    inlet = np.zeros(n)
    # Fixed centre lines. Fractional coverage allows sub-cell edges.
    for y, fraction in ((.2,share),(.8,1-share)):
        if fraction:
            inlet += fraction*band(n,y-.1*fraction,y+.1*fraction)
    b.vel[0][0] = (3/3600)*inlet[:,None]/(.2*b.dx[1])
    b.project(1.)
    b.s[...,5] = 1
    initial = b.inventory()
    for _ in range(2400):
        b.step(.025)
    err = abs(b.inventory()-initial-b.budget)
    if err[0]>1e-6 or max(err[1:])>1e-9 or abs(b.div()).max()>1e-9:
        raise ArithmeticError(err)
    return job,b.probes_now()[:,[0,1,4]].round(5).tolist(),round(b.s[...,5].max(),5)


if __name__ == '__main__':
    with ProcessPoolExecutor(4) as pool:
        jobs = [(n,share,k) for n,k in [(10,1e-4),(15,1e-4),(20,1e-4),(30,1e-4),
                                        (10,5e-5),(10,2e-4)]
                for share in (0,.5,1) if n==30 or k!=1e-4 or share==.5]
        for result in pool.map(run,jobs):
            print(result,flush=True)
