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
def j(v):return 2e-5/(1+v)**3
def shell_rhs(v,y):
    R,L=y;g=np.exp(L/2);u,lam,M,B,c,*_=geom(R,g)
    return [u*g,2*B+c*j(v)/(g*g)]
ode=solve_ivp(shell_rhs,(0,3002),[R0,np.log(g0*g0)],method='LSODA',rtol=8e-13,atol=8e-14,max_step=.5,dense_output=True)
assert ode.success
def boundary(t):
    r,L=ode.sol(t);g=np.exp(L/2);w=g*g
    u,lam,M,B,c,ur,ug,lr,lg=geom(r,g)
    gp=g*(B+c*j(t)/(2*w));dr=u*g
    la_prime=lr*dr+lg*gp
    A=lam/(2*r)-(1-Q*Q/r**2)/(4*r)
    Lv=(la_prime-w*A+j(t)/r)/(2*lam)
    Rpp=(ur*dr+ug*gp)*g+u*gp
    return r,w,u,lam,Lv,dr,Rpp,2*gp/g
def patch(V0,N):
    D=.60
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
    root=float(np.interp(0.,nv,d))
    assert nv[0]<0<nv[-1] and np.min(lv)>0
    ds=.41; ns=float(np.interp(ds,d,nv)); rr0=float(np.interp(ds,d,ydiff))
    assert ns>0 and rr0>0
    curv=j(v[i])*j(v[jj])/(W[i]*W[i]*rr**4)*np.exp(-4*L[i,jj])
    out=dict(V0=V0,N=N,ingoing_root_lag=root,predicted_lag=1/bmin,nu_at_lag_041=ns,
      positive_areal_width_eps_at_041=rr0,min_lambda_over_g=float(np.min(lv)/np.sqrt(eps)),lapse_log_max=float(np.max(abs(cs))),
      Cw_scaled_max=float(np.max(abs(Cu))),Cv_scaled_max=float(np.max(abs(Cv))),mass_min=float(np.min(mass)),mass_max=float(np.max(mass)),
      product_invariant_overall_max=float(np.max(curv)))
    return out,(d,nv,lv/np.sqrt(eps),ydiff)
def main():
    rows=[];fig,ax=plt.subplots(1,2,figsize=(7.8,2.6),layout='constrained')
    for v in (30.,120.,600.,2400.):
        vals=[]
        for N in (96,192,384):
            r,s=patch(v,N);rows.append(r);vals.append(r)
        assert abs(vals[-1]['ingoing_root_lag']-vals[-2]['ingoing_root_lag'])<2e-5
        assert vals[-1]['Cw_scaled_max']<3e-4 and vals[-1]['Cv_scaled_max']<3e-4
        d,n,l,rr=s
        ax[0].plot(d,n,label=f'V≈{v:g}')
        ax[1].plot(d,rr,label=f'V≈{v:g}')
    for y,a in zip(('Ingoing null derivative r_U','(r−R_shell)/g_start²'),ax):
        a.set(xlabel='Emission-time lag',ylabel=y);a.axhline(0,color='gray',lw=.6)
    ax[0].legend(fontsize=6)
    fig.savefig('collar.png',dpi=180)
    with open('result.json','w') as f:json.dump(rows,f,indent=2);f.write('\n')
    for r in rows:print(r['V0'],r['N'],r['ingoing_root_lag'],r['predicted_lag'],r['positive_areal_width_eps_at_041'],r['Cw_scaled_max'],r['Cv_scaled_max'])
if __name__=='__main__':main()
