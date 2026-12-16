import json
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from fractions import Fraction as F

def leg(n,a,b):
    x,w=leggauss(n)
    return a+(x+1)*(b-a)/2, (b-a)*w/2
def grid(n):
    z,w=zip(*(leg(n,a,b) for a,b in [(-1,-.65),(-.65,.65),(.65,1)]))
    return np.concatenate(z),np.concatenate(w)
def window(z):
    t=np.minimum(1,(1-abs(z))/.35)
    q=t**3*(10-15*t+6*t*t)
    dq=np.where(abs(z)>.65,-np.sign(z)*30*t*t*(1-t)**2/.35,0.)
    return q,dq
def diamond(n):
    z,w=grid(n);u=z[:,None];v=z[None,:];ww=w[:,None]*w[None,:]
    r=2+.15*u*u+.2*v*v+.025*u*v
    ru=.30*u+.025*v; rv=.40*v+.025*u
    f=np.exp(.31*u-.23*v); b=1+.14*u;c=1-.17*v
    qu,du=window(u);qv,dv=window(v)
    W=qu*qv/(4*np.pi*r*r)
    results={}
    for tag,ruv,R2,A,C,L,P,dP in [
      ('incoming',rv,.4,-.23,b,qu,qv,dv),('outgoing',ru,.3,.31,c,qv,qu,du)]:
        S=C/f*ruv; theta=2*S/r
        tkk=-(C/f)**2*(R2-A*ruv)/(4*np.pi*r)
        vol=float(np.sum(ww*4*np.pi*f*r*r*W*tkk))
        # ∫ q'(λ)θ dλ is ∫ dq/dcoordinate θ dx.
        endpoint=float(np.sum(ww*C*L*dP*theta))
        square=float(np.sum(ww*C*L*P*theta*theta*f/C))
        res=abs(8*np.pi*vol-(endpoint-.5*square))
        assert res<2e-12 and vol<0
        assert np.all(theta[np.broadcast_to(dP>0,theta.shape)]<0)
        assert np.all(theta[np.broadcast_to(dP<0,theta.shape)]>0)
        results[tag]=dict(geometric_sampling=vol,endpoint_term=endpoint,expansion_square=square,identity_error=res)
    return results
def ff(r):
    return 1-2/r+.64/r**2+r**2/64
def fR(r):
    return 2/r**2-1.28/r**3+r/32
def fRR(r):
    return -4/r**3+3.84/r**4+1/32
def thin(n,a,ell):
    y,w=leg(n,-1,1)
    h=(15*y*y-5*y**4+y**6)/16
    hp=(30*y-20*y**3+6*y**5)/16
    j=15/8*(1-y*y)**2
    r=a+ell*h; rr=j/ell; f=ff(r); fx=fR(r)*hp; fxx=fRR(r)*hp**2+fR(r)*rr
    # Maxwell plus cosmological background obey rho+p_r=0.
    rho=((1-f*hp*hp)/r**2-(fx*hp+2*f*rr)/r)/(8*np.pi)
    pr=(-(1-f*hp*hp)/r**2+fx*hp/r)/(8*np.pi)
    pt=(fxx/2+(fx*hp+f*rr)/r)/(8*np.pi)
    # Subtract the exact dyonic Maxwell and AdS vacuum from the effective source.
    rho_em=.64/(8*np.pi*r**4); rho_cos=-3/(64*8*np.pi)
    proper=[float(np.sum(w*ell/x/np.sqrt(f))) for x in [np.ones_like(f)]]
    surface=[float(w@(ell*y/np.sqrt(f))) for y in [rho-rho_em-rho_cos,pr+rho_em+rho_cos,pt-rho_em+rho_cos]]
    radial=float(w@(-j/(4*np.pi*r)))
    direct=float(w@(ell*(rho+pr)/f))
    assert abs(radial-direct)<1e-12
    assert -1/(2*np.pi*a)<=radial<=-1/(2*np.pi*(a+11*ell/16))
    junction=[-np.sqrt(ff(a))/(2*np.pi*a),0.,(fR(a)/2+ff(a)/a)/(4*np.pi*np.sqrt(ff(a)))]
    return dict(radius=a,width_parameter=ell,proper_width=proper[0],normalized_integral=radial,
                shell_limit=float(-1/(2*np.pi*a)),surface=surface,distributional_surface=list(map(float,junction)),direct_error=abs(radial-direct))
def main(n):
    phi={0:F(15,8),2:F(-15,4),4:F(15,8)}
    h={2:F(15,16),4:F(-5,16),6:F(1,16)}
    moment=sum(F(2,i+j+1)*a*b for i,a in h.items() for j,b in phi.items())
    ri=brentq(ff,.35,.45)
    near=[thin(n,ri-d,d*d/4) for d in [1e-2,1e-3,1e-4,1e-5]]
    sx,sw=leg(n,-1,1)
    h=(15*sx*sx-5*sx**4+sx**6)/16
    j=15/8*(1-sx*sx)**2
    joint={}
    for eta in [0.25,1.0,1.4]:
        factor=float((sw@(j/np.sqrt(1-eta*h)))/2)
        predicted=-np.sqrt(-fR(ri))*factor/(8*np.pi)
        checks=[]
        for d in [1e-3,1e-4,1e-5,1e-6]:
            diag=thin(n,ri-d,eta*d)
            checks.append(dict(delta=d,scaled_pressure=float(np.sqrt(d)*diag['surface'][2]), radial_budget=diag['normalized_integral']))
        assert abs(checks[-1]['scaled_pressure']/predicted-1)<5e-5
        joint[str(eta)]=dict(amplification_over_iterated_limit=factor,predicted=float(predicted),checks=checks)
    rows=[thin(n,.25,ell) for ell in [.03,.01,.003,.001,1e-4]]
    assert abs(rows[-1]['surface'][0]/rows[-1]['distributional_surface'][0]-1)<.001
    assert abs(rows[-1]['surface'][2]/rows[-1]['distributional_surface'][2]-1)<.001
    # Exact mean counterexample, flat orbit-space metric, S starts at -1 for all rays;
    # gain 3u on u∈[0,1] gives mean endpoint +1/2 although u<1/3 fails.
    assert F(-1)+F(3,2)==F(1,2)
    return dict(diamond=diamond(n),thin_shell=rows,inner_horizon=float(ri),near_inner_horizon=near,
                thin_first_moment=str(moment),joint_approach=joint,mean_counterexample=dict(mean_exit=.5,nonturning_width_fraction='1/3'))
if __name__=='__main__':
    a,b=main(48),main(88)
    ss=[]
    for k in ('thin_shell','near_inner_horizon'):
        for x,y in zip(a[k],b[k]):
            ss+=[abs(x['normalized_integral']-y['normalized_integral'])]
            ss += [abs(q-r) for q,r in zip(x['surface'],y['surface'])]
    ss += [abs(a['joint_approach'][k]['checks'][-1]['scaled_pressure']-v['checks'][-1]['scaled_pressure']) for k,v in b['joint_approach'].items()]
    assert max(ss)<2e-11
    print(json.dumps(dict(**b,quadrature_refinement_max=max(ss)),indent=2))
