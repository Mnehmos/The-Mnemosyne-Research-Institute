"""Smooth CP133 surrogate: finite Gaussian convolution, then local exact jet repair."""
import base64, io, json
from pathlib import Path
from math import factorial
import numpy as np
from scipy.special import eval_hermitenorm, roots_legendre, expit
from scipy.interpolate import BPoly, CubicHermiteSpline, CubicSpline
from geom import evaluate, z, sjet, F, mul, variable

if Path('jet_profiles.npz').exists():
    source=np.load('jet_profiles.npz')
else:
    chunks=sorted(Path('.').glob('jet_profiles-*.b64'))
    if not chunks: raise FileNotFoundError('CP133 profile data not found')
    source=np.load(io.BytesIO(base64.b64decode(''.join(x.read_text().strip() for x in chunks),validate=True)))
R=50.;G=.01;r0=source['radius']
target=[[source[k][480] for k in keys] for keys in
        [('U','Ur','Urr'),('Ut','Utr'),('Lt','Ltr'),('logLtt',)]]
q=1/(8*np.pi*G*R**2)
def profile(step):
    sl=slice(None,None,step); r=r0[sl]
    y=lambda k:source[k][sl]
    vals=[BPoly.from_derivatives(r,np.stack([y('U'),y('Ur'),y('Urr')],axis=1)),
          CubicHermiteSpline(r,y('Ut'),y('Utr')),CubicHermiteSpline(r,y('Lt'),y('Ltr')),
          CubicSpline(r,y('logLtt'))]
    x,w=roots_legendre(18)
    xm=(r[1:]+r[:-1])[:,None]/2+(r[1:]-r[:-1])[:,None]/2*x
    wm=(r[1:]-r[:-1])[:,None]/2*w
    y=np.array([f(xm.ravel()) for f in vals])
    return vals, xm.ravel(), wm.ravel(), y
def gder(rr,sigma,x,w,y,N=5):
    u=(np.atleast_1d(rr)[:,None]-x)/sigma
    weighted=w*np.exp(-u*u/2)/(np.sqrt(2*np.pi)*sigma)
    return np.stack([np.einsum('ij,kj->ik',weighted*eval_hermitenorm(n,u)*(-1/sigma)**n,y)
                     for n in range(N)],axis=2)
def fix_poly(delta,r,deg=4,scale=.9):
    """Repair Taylor coefficients up to order 2; evaluate derivatives including window."""
    # gaussian sixth-power envelope => contact derivatives of order <=5 unchanged.
    from numpy.polynomial import Polynomial as P
    u=P([r-R,1.]); body=sum((c/factorial(i))*u**i for i,c in enumerate(delta))
    ef=-(u/scale)**6
    dif=np.array([ef.deriv(i)(0.)/factorial(i) for i in range(deg+1)])
    e=np.array([np.exp(dif[0])]+[0.]*deg)
    for j in range(1,deg+1): e[j]=sum(i*dif[i]*e[j-i] for i in range(1,j+1))/j
    polys=np.array([body.deriv(i)(0.)/factorial(i) for i in range(deg+1)])
    return np.convolve(e,polys)[:deg+1]*np.array([factorial(i) for i in range(deg+1)])
def collect(step,sigma,method):
    fun,x,w,y=profile(step)
    rr=np.linspace(48,52,161);rall=np.r_[R,rr]
    smooth=gder(rall,sigma,x,w,y)
    if method=="r4":
        smooth=(4*smooth-gder(rall,2*sigma,x,w,y))/3
    if method=="r6":
        smooth=(64*smooth-20*gder(rall,2*sigma,x,w,y)+gder(rall,4*sigma,x,w,y))/45
    constraints=[]
    for k,t in enumerate(target):
        delta=np.asarray(t)-smooth[0,k,:len(t)]
        constraints.append(delta.tolist())
        for i,r in enumerate(rall):smooth[i,k]+=fix_poly(delta,r)
    # radial patch is identically one in this comparison neighborhood.
    # At t=0 the time switch is one for every preparation duration.
    stats=[]
    for r,jet in zip(rall,smooth):
        U0,Ut,Lt,Ltt=jet
        Kr=-Lt[0]-U0[1]
        nKr=-Ltt[0]-2*U0[0]*Lt[1]-Ut[1]-U0[0]*U0[2]
        Hnn=Ut[0]+U0[0]*U0[1]; Hss=Kr*U0[0]; Hns=-Lt[0]
        C=U0[0]**2
        Ein=np.array([C/r**2-2*Hss/r,-C/r**2-2*Hnn/r,
                      (-Hnn+Hss)/r+nKr-Kr**2,2*Hns/r])
        stats.append(Ein)
    ref=[]
    for r in rr:
        f0,f1,f2,f3=fun
        U0,Ur,Urr,Ut,Utr,Lt,Ltr,Ltt=f0(r),f0(r,1),f0(r,2),f1(r),f1(r,1),f2(r),f2(r,1),f3(r)
        Kr=-Lt-Ur;nKr=-Ltt-2*U0*Ltr-Utr-U0*Urr
        Hnn=Ut+U0*Ur;Hss=Kr*U0;Hns=-Lt;C=U0**2
        ref.append([C/r**2-2*Hss/r,-C/r**2-2*Hnn/r,(-Hnn+Hss)/r+nKr-Kr**2,2*Hns/r])
    err=np.max(abs((np.asarray(stats[1:])-ref)*R**2),axis=0)
    U,ell=z(),z()
    U0,Ut,Lt,Ltt=smooth[0]
    for k in range(5):
        U[F[0,k,0]]=U0[k]/factorial(k)
        if k<=3:
            U[F[1,k,0]]=Ut[k]/factorial(k)
            ell[F[1,k,0]]=Lt[k]/factorial(k)
        if k<=2:ell[F[2,k,0]]=Ltt[k]/(2*factorial(k))
    v=evaluate(U,ell,R)
    assert np.max(abs((v['Einstein']-stats[0])*R**2))<1e-8,(v,stats[0])
    def proj(ten):return np.array([ten[0]+ten[3],ten[1]+ten[3]])/q
    out=dict(step=step,sigma=sigma,method=method,curvature_over_q=(v['Einstein']*R**2).tolist(),
             max_slice_discrepancy_over_q=err.tolist(),repair=constraints,
             ER_over_q=(v['ER']/q).tolist(),EC_over_q=(v['EC']/q).tolist(),
             ER_XZ_over_q=proj(v['ER']).tolist(),EC_XZ_over_q=proj(v['EC']).tolist(),
             box_R_over_q=v['boxSc']/q, checks={k:float(v[k]) for k in v if 'error' in k})
    assert max(abs(x) for x in out['checks'].values())<1e-11
    # fourth-jet perturbations at exactly the repaired CP133 contact.
    b=3.e-4
    for gt,pred in [((4,0,0),[0.,-4*b/3]),((3,1,0),[4*b/3,-4*b])]:
        eps=ell.copy(); eps[F[gt]]+=b/(factorial(gt[0])*factorial(gt[1]))
        vv=evaluate(U,eps,R)
        assert np.max(abs(vv['Einstein']-v['Einstein']))<1e-13
        assert np.max(abs(proj(vv['EC']-v['EC'])-np.array(pred)/q))<1e-9
    return out

def controls():
    zero=z()
    X=evaluate(zero,zero,50.,theta=.97)
    assert max(abs(X['Sc']),*abs(X['ER']),*abs(X['EC']))<1e-12,X
    H=.11; rr=variable(1,R); HH=sjet(H)
    Q=evaluate(mul(HH,rr),zero,R,theta=.97)
    assert max(abs(Q['Sc']-12*H*H),*abs(Q['ER']),*abs(Q['EC']))<1e-11,Q
    HH[F[1,0,0]]=.019; HH[F[2,0,0]]=.007
    DD=evaluate(mul(HH,rr),zero,R,theta=.88)
    assert max(abs(DD['Sc']-6*(2*H*H+.019)),*abs(DD['EC']))<1e-11,DD
    # For metric f(R), n^2 derivative of scalar is ordinary FLRW proper time derivative.
    dH=.019; ddH=2*.007; dddH=0
    dR=6*(4*H*dH+ddH); ddR=6*(4*dH*dH+4*H*ddH+dddH)
    E00=2*DD['Sc']*(-3*(dH+H*H))+.5*DD['Sc']**2+6*H*dR
    Eii=2*DD['Sc']*(dH+3*H*H)-.5*DD['Sc']**2-2*ddR-4*H*dR
    assert np.max(abs(DD['ER']-np.array([E00,Eii,Eii,0])))<1e-11,DD
    return 'flat/de Sitter/nonstationary FLRW (independent scalar and E_R formulas), all at non-equatorial theta'
if __name__=='__main__':
    tests=controls()
    rows=[collect(step,sigma,method) for step in [1,2,4] for method in ["gaussian","r4","r6"]
          for sigma in [.025,.05,.10,.20]]
    Path('result.json').write_text(json.dumps(dict(control=tests,rows=rows),indent=2)+'\n')
    for z0 in rows:
        print(z0['step'],z0['sigma'],z0['method'],max(z0['max_slice_discrepancy_over_q']),z0['ER_XZ_over_q'],z0['EC_XZ_over_q'])
