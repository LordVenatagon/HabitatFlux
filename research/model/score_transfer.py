"""Secondary experimental comparison with approximate digitization error bounds."""
from pathlib import Path
import csv
import numpy as np
from transfer import JOBS

# Manual experimental marker centers from Fig 2b. No numerical model curve.
XY = [(144,855),(152,870),(161,880),(169,890),(178,889),(186,886),
      (203,871),(220,856),(236,849),(253,836),(270,827),(287,812),
      (329,783),(371,758),(413,743),(455,713),(497,692),(533,678),
      (583,647),(617,626),(634,612),(651,592),(668,581),(685,573),
      (693,561),(701,560),(709,559),(718,558),(726,559),(735,571),(744,586)]
DX = 76/640
DV = .4/350


def measurements():
    x,y = np.array(XY).T
    return (x-127)*DX,(724-y)*DV


def score(profile):
    x,v = measurements()
    n = len(profile)
    nodes = np.r_[0,(np.arange(n)+.5)*76/n,76]
    def predict(u):
        return np.interp(u,nodes,np.r_[0,profile,0])
    pred = predict(x)
    # Bound MAE for independent shifts up to two pixels on each axis.
    lo,hi = x-2*DX,x+2*DX
    values = [predict(lo),predict(hi)]
    for node in nodes:
        values.append(predict(np.clip(node,lo,hi)))
    low = np.min(values,axis=0)-v-2*DV
    high = np.max(values,axis=0)-v+2*DV
    least = np.maximum(0,np.maximum(low,-high))
    most = np.maximum(abs(low),abs(high))
    return [np.mean(abs(pred-v)),least.mean(),most.mean(),pred.max(),pred.min()]


def report():
    for model,delta,n,ny,dt,end in JOBS:
        if delta!=39.9:
            continue
        path = Path(f'transfer_{model}_{delta}_{n}_{ny}_{int(end)}.npz')
        with np.load(path) as f:
            yield [model,n,end,*score(f['center'])]


if __name__=='__main__':
    import sys
    w = csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('model n conducting mae lower upper sampled_max sampled_min'.split())
    w.writerows(report())
