import numpy as np,json
from pathlib import Path
from scipy.special import roots_legendre,spherical_jn,expit
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import legvander
from scipy.integrate import solve_ivp, cumulative_simpson
from scipy.optimize import brentq
from cp129_core import frame,solve
R=50.; z=.01;n=52
d=frame(R,0,n,[1,2,4,8,12],34); ss,C=solve(d,'inward')
K=d['k'];kap=np.r_[np.arange(1,K+1),-np.arange(1,K+1)]; g=d['g']
print('CP129 reproduced',ss,flush=True)
F=d['Q']@C@d['Q'].swapaxes(1,2)
x,w=roots_legendre(n)
assert abs(ss['lower']-1.0817938555)<1e-5
def profile(rr,nn):
    xf,wf=roots_legendre(nn); p=(1+xf)/2
    # Lift discrete coefficient columns to continuous orthonormal Lagrange modes.
    L=((legvander(xf,n-1)*(np.arange(n)+.5))@legvander(x,n-1).T)*np.sqrt(wf[:,None]*w)
    print("lift gram", np.max(abs(L.T@L-np.eye(n))),flush=True); assert np.max(abs(L.T@L-np.eye(n)))<2e-10
    norm=p*np.sqrt(wf/np.pi)/np.sqrt(2)
    l=np.where(kap>0,abs(kap),abs(kap)-1);ll=np.where(kap>0,abs(kap)-1,abs(kap))
    # Solve quadratic stress forms exactly in low angular-radial rank, and
    # retain all angular channels of the actual CP129 state at every radius.
    vals,V=np.linalg.eigh(F)
    coef=(L@V)*np.sqrt(np.maximum(vals,0))[:,None,:]
    nr=len(x)
    coef*=norm[None,:,None]; cf1=coef;cf2=coef*(-np.sign(kap))[:,None,None]
    packed=np.concatenate([cf1,cf1*p[None,:,None],cf2,cf2*p[None,:,None]],axis=2)
    # Gather by l for cheap batched products across all channels.
    lv=np.arange(K+1)[:,None]; dr=[]
    for r in rr:
        t=p*r
        jt=spherical_jn(lv,t); jtd=spherical_jn(lv,t,True)*p
        def mul(z,c):return (z[:,None,:]@c).squeeze(1)
        v1,e1=np.split(mul(jt[l],packed[:,:,:2*nr]),2,axis=1)
        v2,e2=np.split(mul(jt[ll],packed[:,:,2*nr:]),2,axis=1)
        f1=mul(jtd[l],cf1); f2=mul(jtd[ll],cf2)
        ro=np.sum((v1.conj()*e1+v2.conj()*e2).real,axis=1)
        pr=np.sum((v1.conj()*f2-v2.conj()*f1).real,axis=1)
        jj=np.sum((v1.conj()*(f1-e2)+v2.conj()*(f2+e1)).imag,axis=1)/2
        norms=[np.sum((abs(v1)**2+abs(v2)**2),axis=1)@g,
               np.sum((abs(e1)**2+abs(e2)**2),axis=1)@g,
               np.sum((abs(f1)**2+abs(f2)**2),axis=1)@g]
        dr.append(np.r_[np.array([ro@g,pr@g,jj@g])/(4*np.pi),norms])
    pos=np.maximum(vals,0)
    totalN=np.sum(g[:,None]*pos)
    totalE2=np.sum(g[:,None,None]*abs(L@V)**2 *pos[:,None,:]*p[None,:,None]**2)
    return np.array(dr),totalN,totalE2
def test(rr,pf,totN,totE2):
    ro,pr,j=map(lambda a:CubicSpline(rr,a),pf[:,:3].T)
    q=d['q']
    # C(R)=1 and C' = 0 require rho_d(R)=q-rho_f-j_f.
    reserve=q-ro(R)-j(R)
    assert reserve>0
    def flux(r,c):return ro(r)+np.sqrt(max(0.,float(c[0])))*j(r)
    def path(start,end,init,dust):
        def ode(r,c):
            return [8*np.pi*z*r*(flux(r,c)+dust(r))-c[0]/r]
        return solve_ivp(ode,(start,end),[init],rtol=2e-9,atol=2e-11,
                         dense_output=True,max_step=.17)
    def shell_min(y):
        return 8*np.pi*z*cumulative_simpson((ro(y)-np.abs(j(y)))*y*y,x=y,initial=0.)
    bis=rr[rr<=R]; out=rr[rr>=R]; aux=shell_min(rr)
    # Exterior unavoidable violation, independent of extra dust: rC(r)
    # at least R + lower integrated matter flux under |u|<=1.
    unavoidable_ext=R+aux[rr>=R]-np.interp(R,rr,aux)-out
    # Interior unavoidable violations also follow from the regular center.
    unavoidable_int=aux[rr<=R]-bis
    if np.max(unavoidable_int[1:])>2e-4 or np.max(unavoidable_ext)>2e-4:
        return dict(necessary_ext_positive=float(max(unavoidable_ext)),necessary_int_positive=float(max(unavoidable_int)),
                    worst_int_radius=float(bis[np.argmax(unavoidable_int)]),worst_ext_radius=float(out[np.argmax(unavoidable_ext)]),
                    reserve_frac=float(reserve/q),X=float((ro(R)+j(R))/q),Y=float((-pr(R)-j(R))/q))
    eps=.002
    # For added dust c(r) is monotone in its amplitude (scalar ODE comparison).
    # The uniform core bump vanishes well before R so target dust remains fixed.
    def inner(r):return np.exp(-1/max(1e-99,1-(r/42)**2)+1) if r<42 else 0.
    ans=[]
    partial=cumulative_simpson(pf[:,3:]*rr[:,None]**2,x=rr,axis=0,initial=0)[-1]
    nt,et,dt=np.maximum(0,np.r_[totN,totE2,totE2]-partial)
    tail=2*z*(1.5*np.sqrt(nt*et)+.5*np.sqrt(nt*dt))
    def smooth_switch(r):
        if r<=35:return 0.
        if r>=40:return 1.
        u=(r-35)/5
        return float(expit(1/(1-u)-1/u))
    for width in [.125,.25,.5]:
        edge=lambda r:reserve*np.exp(-((r-R)/width)**2)*smooth_switch(r)
        outer=path(R,float(out[-1]),1,edge)
        def shoot(a,full=False):
            dust=lambda r:edge(r)+a*q*inner(r)
            ini=8*np.pi*z/3*(ro(0)+dust(0))*eps**2
            v=path(eps,R,ini,dust)
            return v if full else v.y[0,-1]-1.
        if shoot(0)>0: ans.append(dict(width=width,baseline_overshoots=shoot(0)));continue
        h=1.
        while shoot(h)<0 and h<128:h*=2
        amp=brentq(shoot,0,h,xtol=3e-12)
        v=shoot(amp,True)
        # Compare margins excluding 0.125 contribution around the target.
        ri=np.linspace(eps,R-.125,4000); re=np.linspace(R+.125,out[-1],5000)
        ci=v.sol(ri)[0]; ce=outer.sol(re)[0]
        ans.append(dict(width=width,amp=amp,max_inner=float(max(ci)),inner_peak_r=float(ri[np.argmax(ci)]),
                        min_inner=float(min(ci)),max_outer=float(max(ce)),outer_peak_r=float(re[np.argmax(ce)]),
                        min_outer=float(min(ce)),c_end=float(ce[-1]),rC_end=float(out[-1]*ce[-1]),
                        near=[float(v.sol(R-h)[0]-1) for h in (.1,.01)]+
                             [float(outer.sol(R+h)[0]-1) for h in (.01,.1)]))
    return dict(necessary_ext_positive=float(max(unavoidable_ext)),necessary_int_positive=float(max(unavoidable_int)),
                rows=ans,totN=totN,totE2=totE2,partial=partial.tolist(),tail_abs_bound=float(tail),reserve_frac=float(reserve/q),X=float((ro(R)+j(R))/q),Y=float((-pr(R)-j(R))/q))
ans=[]
for step,nn,end in [(.25,80,120),(.125,116,180)]:
    rr=np.arange(0,end+step/2,step)
    pf,tn,te=profile(rr,nn)
    save=test(rr,pf,tn,te);save.update(step=step,quad=nn,end=end)
    print(json.dumps(save),flush=True)
    ans.append(save)
    if nn==116: np.savez_compressed('profiles.npz',radius=rr,stress=pf,covariance=F)
    Path('result.json').write_text(json.dumps(ans,indent=2)+'\n')
