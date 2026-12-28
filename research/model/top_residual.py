"""Evaluate signed speed extrema at measured upper locations."""
from score_wall import observations
from transfer import JOBS
import csv
import sys
import numpy as np


def peaks():
    height,data = list(observations())[-1]
    x,v = np.array(data[1]).T
    for model,d,n,ny,dt,end in JOBS:
        if d!=19.6:
            continue
        with np.load(f'transfer_{model}_{d}_{n}_{ny}_{int(end)}.npz') as f:
            z = f['upper_field']
        a = height*ny-.5
        j = int(a)
        y = z[:,j]*(1-(a-j))+z[:,j+1]*(a-j)
        pred = np.interp(x,np.r_[0,(np.arange(n)+.5)*76/n,76],np.r_[0,y,0])
        for label,fn in [('down',np.argmin),('up',np.argmax)]:
            m,r = fn(v),fn(pred)
            yield [ny,end,label,x[m],v[m],x[r],pred[r],pred[m]]


if __name__=='__main__':
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('ny conducting side measured_x measured_v predicted_x predicted_v at_measured_x'.split())
    writer.writerows(peaks())
