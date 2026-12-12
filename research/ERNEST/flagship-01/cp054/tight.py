"""Monotone time-grid tightening with analytic lapse weights and terminal remainder."""
import csv,math
import numpy as np
from bridge import G,H,interval_pack,er,pair,bridge,INTERVAL
from functools import lru_cache
assert INTERVAL is not None, 'run interval_constants.py first'
def norma(b):
    return np.array([1.,np.hypot(1,b[1]),b[1]])
def wc(t,W):
    return t if t<=2*W else 2*W+W*np.log((t-W)/W)
def av(t,R,b):
    return min((er(b,t,R,n) for n in (2,3,4)),key=lambda v:pair(v,norma(H if b==G else G)))
def alias(T,R,W,step):
    grid=np.linspace(0,T,int(np.ceil(T/step))+1)
    A=0.
    for a,b in zip(grid[:-1],grid[1:]):
        A+=2*(wc(b,W)-wc(a,W))*(pair(av(b,R,H),norma(G))+pair(norma(H),av(b,R,G)))
    return A
def late(T,W,step,E=512.):
    grid=np.linspace(T,E,int(np.ceil((E-T)/step))+1)
    A=0.
    for a,b in zip(grid[:-1],grid[1:]):
        L=np.min([np.minimum(norma(G),interval_pack(G,a,a-W,n)) for n in [1,2,3,4]],axis=0)
        Hh=np.min([np.minimum(norma(H),interval_pack(H,a,a-W,n)) for n in [1,2,3,4]],axis=0)
        A+=2*(wc(b,W)-wc(a,W))*pair(Hh,L)
    rem=bridge(E,3*E,W)[-3]
    return A,rem
if __name__=='__main__':
    with open('tight.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('T R step alias_integrated late_to_512 late_after_512 late_total'.split())
        for step in [4,1.]:
            L,Rm=late(128,6,step)
            for R in [300,360]:
                a=[128,R,step,alias(128,R,6,step),L,Rm,L+Rm]
                w.writerow(a);f.flush();print(a,flush=True)
