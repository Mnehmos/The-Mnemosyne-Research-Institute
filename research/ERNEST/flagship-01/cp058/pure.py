"""Prepared neutral Dirac family, independent quadrature at first marginality."""
import csv,numpy as np
from numpy import pi
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from mixed import Matter,Slice
if __name__=='__main__':
 with open('pure.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('profile tol outer_step Rcritical lambda_critical q_critical ADM rho J Pr theta_minus Kplus Kminus contrast_ratio n_theta_plus min_density independent_h_match ADM_match below_q above_q'.split())
    for n in ['analytic030','analytic032']:
        M=Matter(n,240,.008)
        def Q(r):
            return 8*pi*quad(lambda z:z*z*M.stress(z)[0],0,r,epsabs=1e-13)[0]/r
        top=minimize_scalar(lambda r:-Q(r),bounds=(.05,.49),method='bounded',options={'xatol':1e-13})
        lam=1/(-top.fun)
        for tol,step in [(1e-9,.038),(3e-12,.013)]:
            D=Slice(M,lam,.26,0.,tol,step)
            q,r=D.peak();den,J,P=D.diagnostics(r)
            o=D.check()
            w.writerow([n,tol,step,r,lam,q,D.M,den,J,P,-4/r,den+P-2*J,den+P+2*J,4*pi*r*r*(den-P),-1/r**2-8*pi*(P-J),o[1],o[3],o[5],Slice(M,lam*.9999,.26,0.,tol,step).peak()[0],Slice(M,lam*1.0001,.26,0.,tol,step).peak()[0]])
            f.flush()
