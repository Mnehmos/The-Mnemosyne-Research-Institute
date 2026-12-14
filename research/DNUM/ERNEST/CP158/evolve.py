import json
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from matplotlib import pyplot as plt
Q=.8; H=.1; MU=.25; R0=.39
R,g=sp.symbols('R g')
s=MU/R;b=s+g; fi=1-H**2*R*R
u=(fi/b-b)/2;lam=u*g+g*g/2
M=R/2*(1+Q*Q/R**2-g*(fi/b-s));B=b*sp.diff(M,R)/MU;c=4*b/MU
geom=sp.lambdify((R,g),[u,lam,M,B,c,sp.diff(u,R),sp.diff(u,g),sp.diff(lam,R),sp.diff(lam,g)],'numpy')
bi0=(2-Q*Q/R0-H*H*R0**3+MU*MU/R0)/(2*MU)
g0=bi0-np.sqrt(bi0*bi0-(1-H*H*R0*R0))-MU/R0
kappa=lambda r:(Q*Q-r*r)/(2*r**3)
A0=2e-5
def start(rate,power,ampl=A0):
    global j,logj,ode
    logj=lambda v: np.log(ampl)-rate*v-power*np.log1p(v) if ampl else np.zeros_like(v)-np.inf
    j=lambda v:np.exp(logj(v))
    def shell_rhs(v,y):
        R,L=y;g=np.exp(L/2);u,lam,M,B,c,*_=geom(R,g)
        return [u*g,2*B+c*np.exp(logj(v)-L)]
    ode=solve_ivp(shell_rhs,(0,61),[R0,np.log(g0*g0)],method='DOP853',rtol=2.5e-13,atol=2.5e-14,max_step=.10,dense_output=True)
    assert ode.success and R0<ode.y[0,-1]<.43
    return 2*kappa(ode.y[0,-1])
def boundary(t):
    r,L=ode.sol(t);g=np.exp(L/2);w=g*g
    u,lam,M,B,c,ur,ug,lr,lg=geom(r,g)
    gp=g*(B+c*np.exp(logj(t)-L)/2);dr=u*g
    la_prime=lr*dr+lg*gp
    A=lam/(2*r)-(1-Q*Q/r**2)/(4*r)
    Lv=(la_prime-w*A+j(t)/r)/(2*lam)
    Rpp=(ur*dr+ug*gp)*g+u*gp
    return r,w,u,lam,Lv,dr,Rpp,2*gp/g
def patch(V0,N):
    D=1.20
    v=V0+np.arange(N+1)*D/N; h=D/N
    r,W,u,lam,Lv,dr,d2r,dlogW=boundary(v); eps=W[0]
    mid=.5*(v[1:]+v[:-1]); rm,Wm,um,lam_m,Lvm,drm,_,_=boundary(mid)
    y=np.full((N+1,N+1),np.nan);L=np.full_like(y,np.nan); np.fill_diagonal(y,0);np.fill_diagonal(L,0)
    def F(y,L,yw,yV,rS,rSp,Ww):
        rr=rS+eps*y; vp=rSp+eps*yV; om=np.exp(2*L)
        return (-yw*vp/rr-(Ww/eps)*om*(1-Q*Q/rr**2)/(4*rr),
               eps*yw*vp/rr**2+Ww*om*(1-2*Q*Q/rr**2)/(4*rr**2))
    inx=np.arange(N)
    H1,H2=F(0.,0.,-Wm/(2*eps),Wm/(2*eps),rm,drm,Wm)
    y[inx,inx+1]=h*(W[:-1]+W[1:])/(4*eps)-.5*h*h*H1
    L[inx,inx+1]=h*(Lv[:-1]+Lv[1:])/2-.5*h*h*H2
    for d in range(2,N+1):
        a=np.arange(N+1-d); b=a+d
        yy=y[a+1,b]+y[a,b-1]-y[a+1,b-1]
        zz=L[a+1,b]+L[a,b-1]-L[a+1,b-1]
        yi,zi=yy.copy(),zz.copy()
        for c in range(3):
            yw=(y[a+1,b]+y[a+1,b-1]-yi-y[a,b-1])/(2*h)
            yV=(yi+y[a+1,b]-y[a,b-1]-y[a+1,b-1])/(2*h)
            yh=(yi+y[a+1,b]+y[a,b-1]+y[a+1,b-1])/4
            zh=(zi+L[a+1,b]+L[a,b-1]+L[a+1,b-1])/4
            A,B=F(yh,zh,yw,yV,rm[b-1],drm[b-1],Wm[a])
            yi=yy-h*h*A;zi=zz-h*h*B
        y[a,b]=yi;L[a,b]=zi
    # Fourth-order centered derivatives wherever source data exist.
    i,jj=np.where((np.arange(N+1)[None,:]-np.arange(N+1)[:,None]>=4))
    ok=(i>=2)&(jj<=N-2);i,jj=i[ok],jj[ok]
    def diagder(f,axis,order):
        def val(d):
            return f[i+d,jj] if axis==0 else f[i,jj+d]
        if order==1:return (val(-2)-8*val(-1)+8*val(1)-val(2))/(12*h)
        return (-val(-2)+16*val(-1)-30*val(0)+16*val(1)-val(2))/(12*h*h)
    yw,yv,Lw,Lv_=[diagder(f,a,1) for f,a in [(y,0),(y,1),(L,0),(L,1)]]
    yww,yvv=[diagder(y,a,2) for a in (0,1)]
    rr=r[jj]+eps*y[i,jj];nu=eps*yw/W[i];l=dr[jj]+eps*yv
    Cu=yww-(2*Lw+dlogW[i])*yw+j(v[i])/(rr*eps)
    Cv=(d2r[jj]+eps*yvv-2*Lv_*l+j(v[jj])/rr)/np.sqrt(eps)
    ff=-4*nu*l*np.exp(-2*L[i,jj]);mass=rr/2*(1+Q*Q/rr**2-ff)
    # use last (interior) ingoing ray; increasing lag corresponds to smaller w.
    same=jj==N-2
    lag=(v[jj]-v[i])[same]; order=np.argsort(lag)
    rlocal=rr[same][order];ydiff=y[i,jj][same][order];lv=l[same][order];nv=nu[same][order];cs=L[i,jj][same][order]
    d=lag[order]; bmin=(Q*Q-r[-1]**2)/(2*r[-1]**3)
    root=float(np.interp(0.,nv,d)) if nv[0]<0<nv[-1] else None
    return dict(V0=V0,N=N,root=root,nu_04=float(np.interp(.4,d,nv)),nu_08=float(np.interp(.8,d,nv)),
      min_lambda_over_g=float(np.min(lv)/np.sqrt(eps)),Cw=float(np.max(abs(Cu))),Cv=float(np.max(abs(Cv))),
      late_rate=float(-dlogW[-1]),late_beta=float(-Lv[-1])),(d,nv,lv/np.sqrt(eps),ydiff*eps/W[N-2])
def limit(d,k,om):
    z=np.expm1(-om*d/2)
    return -.5-k/om*z, (.5-k/om)*np.expm1(om*d)/om+2*k/om**2*np.expm1(om*d/2)
def main():
    from scipy.optimize import brentq
    crit=brentq(lambda rate:start(rate,0)-rate,2,10,xtol=3e-14)
    # Box certificate: B <= -1 on R in [.39,.43], 0<=g<=.13;
    # c<=13 and u<=1 on this box. Use same variation bound as report.
    assert g0<.13
    rows=[];fig,ax=plt.subplots(1,2,figsize=(7.8,2.55),layout='constrained')
    for tag,rate,p,amp in [('slow',.5*crit,0,A0),('critical',crit,0,A0),('fast',1.5*crit,0,A0),('vacuum',crit,0,0)]:
        twok=start(rate,p,amp);k=twok/2;om=min(rate,twok) if amp else twok
        for v in (12.,28.,55.):
            for n in (96,192,384):
                row,cur=patch(v,n)
                d,nu,l,rise=cur; ln,lr=limit(d,k,om)
                row.update(case=tag,kappa=k,source_rate=rate,p=p,mu_err=float(np.max(abs(ln-nu))),
                   width_rel_error=float(np.max(abs(lr-rise))/max(1,np.max(abs(lr)))))
                rows.append(row)
            assert abs(rows[-1]['nu_08']-rows[-2]['nu_08'])<.002,rows[-1]
            assert rows[-1]['Cw']<.2 and rows[-1]['Cv']<.2,rows[-1]
        assert rows[-1]['mu_err']<(.05 if tag=='critical' else .005),rows[-1]
        if tag=='slow': assert rows[-1]['nu_04']>0 and np.interp(.4,d,rise)>0
        else: assert rows[-1]['nu_04']<0 and rows[-1]['nu_08']<0
        a=ax[0].plot(d,nu,label=tag)[0];ax[0].plot(d,ln,':',color=a.get_color())
        ax[1].semilogy(d,abs(rise),color=a.get_color(),label=tag);ax[1].semilogy(d,abs(lr),':',color=a.get_color())
        print(tag,rows[-1])
    ax[0].legend(fontsize=7);ax[0].axhline(0,color='gray',lw=.6)
    ax[0].set(xlabel='Adapted lag d',ylabel='Ingoing null derivative')
    ax[1].set(xlabel='Adapted lag d',ylabel='Absolute radius offset / W(V)')
    fig.savefig('threshold.png',dpi=190)
    with open('result.json','w') as f:json.dump(rows,f,indent=2);f.write('\n')
if __name__=='__main__':main()
