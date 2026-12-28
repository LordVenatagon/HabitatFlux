"""Probe spatial refinement under nonzero sensible wall exchange."""
import csv
import sys
import numpy as np
from coupled_cases import DIMS,experiment


def runs():
    for case in ('dry','wet','frost'):
        for dims in DIMS:
            prev = None
            for n,dt in ((2,2.),(4,1.),(8,.5),(8,.25)):
                y = experiment(case,dims,n,dt,wall=True)
                t,rh,v,l,i,o,c,z = np.moveaxis(y,-1,0)
                metrics = np.array([t.mean(),t.min(),t.max(),rh.mean()*100,
                                    l.mean()*1000,i.mean()*1000,c.max()*1e6])
                error = ['']*7 if prev is None else abs(metrics-prev)
                yield [case,'x'.join(map(str,dims)),n,dt,*metrics,*error]
                prev = metrics


if __name__=='__main__':
    w = csv.writer(sys.stdout,lineterminator='\n')
    keys = 'Tmean Tmin Tmax RH_pct liquid_gkg ice_gkg CO2max_ppm'.split()
    w.writerow(['case','dims','n','dt',*keys,*['change_'+k for k in keys]])
    w.writerows(runs())
