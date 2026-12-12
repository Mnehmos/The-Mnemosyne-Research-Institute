"""Independent threshold integral, sensitivity and marginal-slope checks."""
import csv,numpy as np
from numpy import pi
from scipy.integrate import quad,solve_ivp
from scipy.optimize import minimize_scalar
from slice import Data,critical,fields,G
def analytic():
    def q(x):
        return 4*pi/x*quad(lambda r:r*r*fields(r,1.,0)[2]**2,0,x,epsabs=1e-13)[0]
    a=minimize_scalar(lambda r:-q(r),bounds=(.2,.98),method='bounded',options={'xatol':2e-13})
    z=critical(0,2e-12,.012,1e-5)
    assert abs(z[0]-(q(a.x))**(-.5))<2e-9
    return a.x,float(q(a.x)**(-.5)),float(z[0])
def build(A,xi,r):
    d=Data(A,xi,2e-12,.015)
    def f(x,y):
        q=float(d.qinside(x));rr,J,*_=fields(x,1.,xi)
        s=np.sqrt(q)
        return [16*pi*G*x*A*(rr-s*J)+(-1/x-4*pi*G*x*A*A*J/s)*y[0]]
    y=solve_ivp(f,(d.r0,r),[8*pi*G*A*d.r0**2/3],method='DOP853',rtol=1e-11,atol=1e-13,max_step=.018,dense_output=True)
    assert y.success
    z=float(y.y[0,-1]); assert z>0
    return d,z
def run():
    a=analytic()
    with open('analytic.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('R_from_quad A_from_quad A_from_ODE'.split());w.writerow(a)
    with open('sensitivity.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('xi epsilon Rcritical z_dq_dA theta_plus_ratio theta_slope_pred local_time_linear_coefficient'.split())
        for xi in (0.,.4,.8):
            A,r,q=critical(xi,2e-12,.012,1e-5);d,z=build(A,xi,r)
            for eps in (.01,.001,.0001,.00001):
                D=Data(A*(1-eps),xi,2e-12,.015)
                t=2*(1-np.sqrt(D.qinside(r)))/r
                w.writerow([xi,eps,r,z,t/eps,A*z/r,A*z*r/2])
    with open('horizon_slopes.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('xi A_ratio R_horizon FD_dtheta_plus_dl analytic_dtheta_plus_dl outer_derivative outgoing_derivative'.split())
        for xi in (0.,.4,.8):
            A,*_=critical(xi,2e-12,.012,1e-5)
            for fact in (1.0001,1.02,1.3):
                D=Data(A*fact,xi)
                roots=D.horizons(D.taper1+.3)
                for r in roots:
                    vals=D.eval(np.array([r])); S=vals[2,0];dd=1e-5
                    a,b=D.eval(np.array([r-dd,r+dd]))[11];s=S*(b-a)/(2*dd)
                    rho,J,Pi,Ph=fields(r,A*fact,xi)
                    k=-8*pi*G*(Pi+Ph)**2;l=-2/r**2
                    exact=(k-l)/2
                    assert abs(s-exact)<2e-6
                    w.writerow([xi,fact,r,s,exact,l,k])
if __name__=='__main__':run()
