"""Wall heat exchange benchmark independent of the time solver."""
import csv
import sys
import numpy as np
from scipy.optimize import brentq
from coupled import Region, Room, RHO, CP_DA, CP_V, h
from coupled_cases import DIMS,MIX


def robin(dims,n,dt,u=2.,legacy=False):
    grid = tuple(round(x*n/.3) for x in dims)
    b = Region(dims,grid,Room(),mix=MIX,u=u)
    if legacy:
        b.wall = u*b.faces
    cp = CP_DA+CP_V*b.y[0,0,0,1]
    mode = np.ones(grid)
    loss = 0.
    for a,(length,m) in enumerate(zip(dims,grid)):
        bi = u*length/(2*RHO*cp*MIX)
        root = brentq(lambda x:x*np.tan(x)-bi,0,np.pi/2-1e-10)
        k = 2*root/length
        loss += MIX*k*k
        x = length*((np.arange(m)+.5)/m-.5)
        np.moveaxis(mode,a,-1)[:] *= np.cos(k*x)
    b.y[...,0] = h(25+mode,b.y[...,1])
    b.start = b.inventory()
    for _ in range(round(60/dt)):
        b.step(dt,Room())
    expected = mode*np.exp(-60*loss)
    err = np.max(abs(b.read()[...,0]-25-expected))
    return ['x'.join(map(str,dims)),n,dt,loss,err,err/expected.max(),abs(b.residual()[0])]


if __name__=='__main__':
    w = csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('dims n dt rate_s absolute_K relative_to_remaining budget_J'.split())
    for dims in DIMS:
        for n,dt in [(2,2.),(4,1.),(8,.5),(16,.25)]:
            w.writerow(robin(dims,n,dt,legacy='--legacy' in sys.argv))
