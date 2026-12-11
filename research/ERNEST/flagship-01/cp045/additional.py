"""Compact map checks and weighted optical budget; run after verify.py."""
import csv
import mpmath as m
from verify import f,ray, n, put

def smooth(x):
    if x<=0:return m.mpf(0)
    if x>=1:return m.mpf(1)
    return 1/(1+m.exp(1/x-1/(1-x)))
def chi(x): return 1-smooth(abs(x)-8)
def bump(x):
    if abs(x)>=1:return m.mpf(0)
    return m.exp(1-1/(1-x*x))
def run():
    with open("additional.csv","w",newline="") as out:
        w=csv.writer(out); w.writerow(["test","parameters","values..."])
        m.mp.dps=30
        a=m.mpf(".5")
        g=lambda x:f(x,a)*chi(x)
        D=m.quadgl(lambda x:-m.expm1(2*g(x)),[-9,-8,-2,0,2,8,9])
        for W in (2,4,8):
            area=lambda B: W*m.quadgl(lambda x: m.expm1(2*B*bump(x)),[-1,0,1])
            lo,hi=0,1
            for _ in range(88):
                mi=m.mpf(lo+hi)/2
                if area(mi)<D: lo=mi
                else:hi=mi
            B=(lo+hi)/2
            Eg=m.quadgl(lambda x:m.diff(g,x)**2,[-9,-8,-2,0,2,8,9])/(12*m.pi)
            Eb=B*B/W*m.quadgl(lambda x:m.diff(bump,x)**2,[-1,0,1])/(12*m.pi)
            put(w,"compact_core_deficit_B_energy_core_bump_residual",[a,W],[D,B,Eg,Eb,area(B)-D])
            assert abs(area(B)-D)<m.mpf("1e-22")
        for v,u in [(1,-6),(1,.5),(1.5,-6),(1.5,1),(2,-6),(2,1.5)]:
            v,u=map(m.mpf,(v,u))
            h=lambda x:4*m.pi*(v-x)*ray(x,v,a)
            I=[m.quadgl(h,[u,(u+v)/2,v],maxdegree=k) for k in (4,6)]
            put(w,"first_order_focus_coefficient_weighted",[a,v,u],I)
            assert abs(I[0]-I[1])<m.mpf("1e-7")
if __name__=="__main__":run()
