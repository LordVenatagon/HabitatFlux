"""Score precomputed predictions at instrument locations. No model fitting."""
import csv
from pathlib import Path
import numpy as np
from wall_study import JOBS
from score_cavity import OBS


def observations():
    extra = {}
    with Path(__file__).with_name('traverses.csv').open() as f:
        for r in csv.DictReader(f):
            key = float(r['height']),r['component']
            extra.setdefault(key,[]).append((float(r['x_mm']),float(r['value'])))
    for y in (.4,.9):
        yield y,(extra[y,'mt'],extra[y,'mv'])


def evaluate(history,y,data):
    _,n,ny,_ = history.shape
    pos = y*ny-.5
    j = int(pos)
    profile = history[:,:,j,:]*(1-(pos-j))+history[:,:,j+1,:]*(pos-j)
    nodes = np.r_[0,(np.arange(n)+.5)*76/n,76]
    for i,ends in enumerate(((15.1,34.7),(0.,0.))):
        x,obs = np.array(data[i]).T
        pred = [np.interp(x,nodes,np.r_[ends[0],p[:,i],ends[1]]) for p in profile]
        err = pred[-1]-obs
        yield [np.mean(abs(err)),max(abs(pred[-1])),max(abs(obs)),
               max(abs(pred[-1]-pred[-2]))]


if __name__=='__main__':
    for tag,*_ in JOBS:
        if not Path(tag+'.npz').exists():
            raise FileNotFoundError(tag)
        history = np.load(tag+'.npz')['profiles']
        for y,data in [(.5,OBS),*observations()]:
            t,v = evaluate(history,y,data)
            print(tag,y,*np.round([t[0],*v],5))
