"""Replace radial mass quadrature with independent exact primitive (tabulated densely)."""
import csv
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicHermiteSpline
import wave
class ExactWave(wave.Wave):
    def __init__(self,W):
        super().__init__(W)
        xx=np.linspace(-1,1,32769)
        y=wave.bump(xx)[1]**2
        zz=cumulative_simpson(y,x=xx,initial=0)
        self.spline=CubicHermiteSpline(xx,zz,y)
    def metric(self,t,r):
        W=self.W;A=self.A
        z=(t+r)/W;v=(t-r)/W
        a,d=wave.bump(z);b,e=wave.bump(v);chi=A*(a-b)
        dt=A*(d-e)/(r*W);dr=(A*(d+e)/W-chi/r)/r
        dz=self.spline(np.clip(z,-1,1))-self.spline(np.clip(v,-1,1))
        mass=4*np.pi*A*A/W*dz-2*np.pi*chi*chi/r
        q=mass/r**2+2*np.pi*r*(dt*dt+dr*dr)
        rev=-cumulative_simpson(q[::-1],x=-r[::-1],initial=0)[::-1]
        return rev-mass[-1]/r[-1],mass/r,mass,dt,dr
if __name__=='__main__':
    wave.Wave=ExactWave
    with open('scan.csv') as f:
        W=float(max((r for r in csv.DictReader(f) if float(r['offset'])==0),key=lambda r:float(r['envelope_abs_eps05']))['W'])
    cfg=[(W,32,128,dr,dt,0.) for dr,dt in [(.025,.025),(.0125,.025),(.025,.0125),(.0125,.0125)]]
    cfg += [(W,40,152,.020,.020,0.)]
    with open('exact.csv','w',newline='') as f:
        out=csv.writer(f);out.writerow(wave.HEADER)
        for c in cfg:
            v=wave.radial(*c);out.writerow(v);f.flush();print(v,flush=True)
