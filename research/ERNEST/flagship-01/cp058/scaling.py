"""Constructive small-support prepared classical spinor scaling at first marginality."""
import csv,numpy as np
from numpy import pi
from scipy.optimize import brentq
from mixed import Slice,scalar,bump,C
from cp057_slice import critical
class Profile:
    def __init__(self,s):
        self.s=s;self.end=2*s
        self.eta=1/3-(4/27+.02)*s*s
    def stress(self,r):
        z=(np.sqrt(8)/(self.s)*bump(r/(2*self.s)))**2*C
        return z*(1-3*self.eta-self.eta**2*r*r),-self.eta*z,0*z
if __name__=='__main__':
    xi=.8
    a,x,_=critical(xi,3e-12,.018,1e-5)
    limit=(16/3)*x*x*float(bump(x/2))**2
    assert limit>1
    print('limit',a,x,limit)
    with open('scaling.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('support resolution eta strength R_over_s q ADM_over_s contrast_ratio spatial_theta_slope n_theta_plus_times_s2 Kplus Kminus rho_min h_mismatch exterior_match below_q above_q'.split())
        for s in [.3,.2,.1,.04,.015]:
            for itr,tol,step in [(0,3e-10,.024),(1,3e-12,.012)]:
                P=Profile(s)
                m=lambda A:Slice(P,1.,s,A,tol,step*s)
                assert m(0).peak()[0]<1
                A=brentq(lambda A:m(A).peak()[0]-1,0,1.2,xtol=2e-12)
                D=m(A);q,r=D.peak();rho,J,Pr=D.diagnostics(r);d,p,_=P.stress(r)
                Kp=rho+Pr-2*J;Km=rho+Pr+2*J
                gate=4*pi*r*r*(d-p)
                sl=1/r**2-8*pi*(rho-J);dn=-1/r**2-8*pi*(Pr-J)
                out=D.check()
                row=[s,itr,P.eta,A,r/s,q,D.M/s,gate,sl,dn*s*s,Kp,Km,out[1],out[3],out[5],m(A*(1-1e-4)).peak()[0],m(A*(1+1e-4)).peak()[0]]
                w.writerow(row);f.flush();print(row,flush=True)
