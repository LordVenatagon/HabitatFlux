"""Parameter selection from the centre traverse only, before external scoring."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import csv
import numpy as np
from score_wall import OBS,evaluate
from wall_study import run


def jobs():
    for nu in (15,40,70,100):
        for cap in (0,2,4):
            yield (f'fit_{nu}_{cap}',20,121,.01,False,nu*1e-6,cap*.001)


def load(tag):
    with np.load(tag+'.npz') as f:
        return f['profiles']


def loss(t,v):
    return t/19.6+v/.14


def fit():
    rows = []
    for tag,n,ny,dt,end,nu,cap in jobs():
        t,v = evaluate(load(tag),.5,OBS)
        rows.append([tag,nu,cap,t[0],v[0],v[1],loss(t[0],v[0])])
    return sorted(rows,key=lambda x:x[-1])


if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        for result in pool.map(run,jobs()):
            print(result,flush=True)
    with open('fit.csv','w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('case nu cap_m T_MAE V_MAE peak_V loss'.split())
        writer.writerows(fit())
