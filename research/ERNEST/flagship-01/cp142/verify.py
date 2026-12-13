"""Independent nonlinear path-action tests plus physical Ward integrals."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre
from pathlib import Path
from derive import S,rho,pz,pt,Tc,null,sigma,S1,S2,Q0,alpha,c

aD=11/360;cD=1/20
tt=S.symbols('t',real=True)
m=S.exp(1-1/(1-tt*tt))
mjet=S.lambdify(tt,[m,S.diff(m,tt),S.diff(m,tt,2)],'numpy',cse=True)
F=S.lambdify([sigma,S1,S2,Q0,alpha,c],[rho,pz,pt,null,Tc],'numpy',cse=True)
def bump(t):
    if abs(t)>=1:return np.array([0.,0.,0.])
    return np.array(mjet(t),float)
def sigmajet(t,eps,w):
    return eps*bump(t/w)*np.array([1.,1/w,1/w**2])
def vtest(t,c0,scale,k):
    jet=bump((t-c0)/scale)*np.array([1.,1/scale,1/scale**2])
    # A deliberate asymmetric metric test function.
    q=t-c0
    return jet*(1+k*q)+np.array([0,k*jet[0],2*k*jet[1]])

# Nonlinear path integral, independently built from curvature invariants,
# without accessing linearized action or the target EL expressions.
xx,wx=roots_legendre(22);ux=(xx+1)/2;uw=wx/2
def dens(t,delta,side,eps,width,b,c0,scale,k):
    sg,sg1,sg2=sigmajet(t,eps,width)
    n=np.zeros(3);z=n.copy();v=n.copy()
    (n,z,v)[side][:]=delta*vtest(t,c0,scale,k)
    nn=n[0]+ux*sg
    ll=z[0]+ux*sg
    vv=v[0]+ux*sg
    invN=np.exp(-nn)
    zz1=z[1]+ux*sg1;vv1=v[1]+ux*sg1
    nn1=n[1]+ux*sg1
    u=invN*zz1;V=invN*vv1
    X=invN*invN*(z[2]+ux*sg2-nn1*zz1)+u*u
    Y=invN*invN*(v[2]+ux*sg2-nn1*vv1)+V*V
    P=u*V;Q=V*V+np.exp(-2*vv)/b**2
    cur=2*(X+2*Y+2*P+Q)
    rr=4*(X*X+2*Y*Y+2*P*P+Q*Q)
    rc=(X+2*Y)**2+(X+2*P)**2+2*(Y+P+Q)**2
    w=rr-2*rc+cur*cur/3
    e=rr-4*rc+cur*cur
    return float(sg*np.dot(uw,np.exp(nn+ll+2*vv)*(cD*w-aD*e)))

def vary(eps,width,b,c0,scale,k):
    low=max(-width,c0-scale);high=min(width,c0+scale)
    intq=lambda f:quad(f,low,high,epsabs=2e-11,epsrel=2e-11,limit=200)[0]
    rows=[]
    for side in range(3):
        f=lambda d:intq(lambda t:dens(t,d,side,eps,width,b,c0,scale,k))
        signs=[-1.,1.,2.]
        ex=signs[side]*intq(lambda t:F(*sigmajet(t,eps,width),1/b**2,aD,cD)[side]*
                            vtest(t,c0,scale,k)[0])
        h=1.5e-4
        val=(f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h)
        err=abs(ex-val)
        assert err<3e-9*(1+abs(ex)), (eps,width,b,side,ex,val,err)
        rows.append(dict(direction=['lapse','longitudinal','sphere'][side],numerical=val,
                         from_closed_form=ex,abs_error=err))
    return rows

def affine(eps,width,b):
    def f(t):
        sig,p,q=sigmajet(t,eps,width)
        a=np.exp(sig);H=p/a;J=(q-p*p)/a**2;K=1/(b*b*a*a)
        zz=F(sig,p,q,1/b**2,aD,cD)[3]/(16*np.pi**2*a**4)
        # dt_cosmic/a = d(conformal time); affinely weighted integral uses this.
        compact=-(K*H*H/40+11*H**4/1080)/(2*np.pi**2)
        return zz,compact,-2*J,-2*H*H
    z=[quad(lambda t:f(t)[k],-width,width,epsabs=1e-13,limit=200)[0] for k in range(4)]
    assert abs(z[0]-z[1])<2e-12 and abs(z[2]-z[3])<2e-12 and z[0]<0 and z[2]<0
    h0=float(F(*sigmajet(0.,eps,width),1/b**2,aD,cD)[3]/(16*np.pi**2*np.exp(4*eps)))
    assert h0*eps>0.
    # Exact Ward trace shown separately in derive.py; this test integrates another invariant.
    return dict(eps=eps,width=width,b=b,affine_quantum=z[0],affine_rewritten=z[1],
                affine_Rkk=z[2],affine_Rkk_rewritten=z[3],turning_longitudinal_null=h0,
                ratio_G_point01_8piG_Tkk_over_Rkk=8*np.pi*.01*z[0]/z[2])

if __name__=='__main__':
    cases=[(.14,1.1,1.8,-.12,.42,.5),(-.21,1.7,2.9,.30,.54,-.4),
           (.31,1.4,.72,0.,.33,.8),(-.17,.8,1.1,-.14,.30,1.2),
           (.14,1.7,8.,.4,.33,0.),(-.2,2.,2.,-.3,.6,-.7)]
    var=[dict(case=x,tests=vary(*x)) for x in cases]
    aff=[affine(*x[:3]) for x in cases]
    worst=max(k['abs_error'] for x in var for k in x['tests'])
    res=dict(variation=var,affine=aff,worst_path_action_derivative_error=worst)
    Path('result.json').write_text(json.dumps(res,indent=2)+'\n')
    print('Nonlinear action variations:',sum(len(x['tests']) for x in var),'maximum absolute difference',worst)
    for z in aff:print(z)
