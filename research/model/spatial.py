"""Steady 2-D pressure-driven screening model. SI units. See SPATIAL.md."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve


@dataclass(frozen=True)
class Case:
    length: float = .6
    height: float = .3
    depth: float = .2
    flow: float = 3 / 3600
    inlet: tuple = (.7, .9)   # fractions of height from floor
    outlet: tuple = (.7, .9)
    diffusivity: float = .0001
    mobility: float = .01    # m²/(Pa s), arbitrary uniform resistance
    load: float = .2         # W, distributed in probe A
    wall_u: float = 2.       # W/(m² K), top and bottom only


def solve(c=Case(), n=40):
    """Return grid fields (bottom row first), probe means and global residuals."""
    if n < 10 or min(c.length,c.height,c.depth,c.flow,c.diffusivity,c.mobility)<=0 or c.wall_u<0:
        raise ValueError("invalid geometry or transport parameters")
    nx = 2*n
    dx,dy = c.length/nx,c.height/n
    vol = dx*dy*c.depth
    ids = np.arange(n*nx).reshape(n,nx)
    count = ids.size
    left,right = ids[:,:-1].ravel(),ids[:,1:].ravel()
    bottom,top = ids[:-1,:].ravel(),ids[1:,:].ravel()
    i,j = np.r_[left,bottom],np.r_[right,top]
    scale = c.depth*np.r_[np.full(left.size,dy/dx),np.full(bottom.size,dx/dy)]

    def band(bounds, size):
        a,b = bounds
        if not 0 <= a < b <= 1:
            raise ValueError("invalid fractional interval")
        edges = np.linspace(0,1,size+1)
        return np.maximum(0,np.minimum(edges[1:],b)-np.maximum(edges[:-1],a))/(b-a)

    incoming,outgoing = np.zeros(count),np.zeros(count)
    incoming[ids[:,0]] = c.flow*band(c.inlet,n)
    outgoing[ids[:,-1]] = c.flow*band(c.outlet,n)
    rows,cols = np.r_[i,i,j,j],np.r_[i,j,i,j]

    def operator(a,b):
        return coo_matrix((np.r_[a,-b,-a,b],(rows,cols)),shape=(count,count)).tocsc()

    g = c.mobility*scale
    lap = operator(g,g)
    p = np.zeros(count)
    p[1:] = spsolve(lap[1:,1:],(incoming-outgoing)[1:])
    q = g*(p[i]-p[j])
    ux = np.column_stack((incoming[ids[:,0]],q[:left.size].reshape(n,-1),
                          outgoing[ids[:,-1]]))/(dy*c.depth)
    uy = np.pad(q[left.size:].reshape(n-1,nx),((1,1),(0,0)))/(dx*c.depth)
    u,v = (ux[:,1:]+ux[:,:-1])/2,(uy[1:]+uy[:-1])/2

    # First-order upwind plus centered diffusion. Clean inlet, advective exhaust.
    d = c.diffusivity*scale
    transport = operator(d+np.maximum(q,0),d+np.maximum(-q,0))+diags(outgoing)
    age = spsolve(transport,np.full(count,vol))
    probes = [np.outer(band(y,n),band((.4,.6),nx)).ravel()
              for y in ((.1,.3),(.7,.9))]
    sink = np.zeros(count)
    sink[ids[[0,-1]]] = c.wall_u*dx*c.depth
    capacity = 1.18*1006  # J/(m³ K)
    rise = spsolve(capacity*transport+diags(sink),c.load*probes[0])
    fields = dict(u=u,v=v,speed=np.hypot(u,v),age=age.reshape(n,nx),
                  rise=rise.reshape(n,nx),pressure=p.reshape(n,nx))
    means = np.array([[w@fields[key].ravel() for key in ('speed','age','rise')]
                      for w in probes])
    residual = (np.max(np.abs(lap@p-incoming+outgoing))/c.flow,
                abs(outgoing@age-count*vol)/(count*vol),
                abs(capacity*(outgoing@rise)+sink@rise-c.load))
    return fields,means,residual


if __name__ == '__main__':
    for n in (20,40,80):
        for label,inlet in [('high',(.7,.9)),('low',(.1,.3))]:
            _,means,res = solve(Case(inlet=inlet),n)
            print(n,label,'A/B: speed m/s, age s, rise K',means.round(5).tolist(),max(res))
