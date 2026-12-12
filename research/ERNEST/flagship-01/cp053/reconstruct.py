"""Independent CP052 metric solver on a CP053 optimized waveform."""
import csv,sys,numpy as np
import cp052_wave as direct
from core import shape
from pathlib import Path
src='refine.csv'
with open(src) as f:
    data=[r for r in csv.DictReader(f) if float(r['T'])==40 and int(r['N'])==13]
best=max(data,key=lambda r:float(r['witness']))
g=direct.Wave
def run(target,cfg):
    W,T,R,dr,dt=cfg
    N=len(target)
    xx,ww=np.polynomial.legendre.leggauss(230)
    dp=shape(xx*W,W,N)[1]@target
    E=4*np.pi*W*(ww@dp**2)
    target=target/np.sqrt(E)
    class Family(g):
        def __init__(self,W):
            self.W=W
        def fields(self,t,r):
            b,d=shape(t+r,W,N);c,e=shape(t-r,W,N)
            u=((b-c)@target)/r
            pt=((d-e)@target)/r
            pr=(((d+e)@target)-u)/r
            return pt,pr
    direct.Wave=Family
    z=direct.radial(W,T,R,dr,dt,0.)
    return dict(zip(direct.HEADER,z))
if __name__=='__main__':
    cfg=[float(best[x]) for x in ('W','T','R','dr','dt')]
    a=np.array([float(best['coef'+str(i)]) for i in range(13)])
    d=run(a,cfg)
    b=run(np.array([1.]),cfg)
    u=abs(d['envelope_Re']+1j*d['envelope_Im'])/max(d['max_lapse'],d['max_a'])
    rel=abs(u/float(best['witness'])-1)
    assert rel<.002,(u,rel)
    raw=abs(b['envelope_Re']+1j*b['envelope_Im'])
    assert abs(raw/float(best['cp052_raw'])-1)<.002
    print('best width',cfg[0],'shape matrix ratio',best['witness'],'direct ratio',u,'relative discrepancy',rel)
    print('simple bump',best['cp052_raw'],raw)
    print('optical direct normalized',[d[k]/d['max_lapse'] for k in direct.HEADER[-6:]])
    print('direct sampled mass and flux residuals',d['Eerr'],d['Herr'])
