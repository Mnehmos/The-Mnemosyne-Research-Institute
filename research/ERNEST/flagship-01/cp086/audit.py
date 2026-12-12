import json,math
import numpy as np
from scipy.special import roots_legendre, beta, jv, gamma, gammaln
from scipy.integrate import quad
from scipy.optimize import brentq
from packets_cp084 import intervals, coeff

C=1/(4*np.pi**2)
AD=11/360
BETA=AD/(16*np.pi**2)
def fun(x,n=8):
    return np.maximum(0.,1-x*x)**n/beta(.5,n+1)
def norm_rule(lo,hi,n):
    x,w=roots_legendre(n);return (hi+lo)/2+(hi-lo)*x/2,(hi-lo)*w/2
def fourier(x,n,norm=1.):
    if abs(x)<1e-6:
        return norm*beta(.5,n+1)*(1-x*x/(2*(2*n+3)))
    return norm*np.sqrt(np.pi)*gamma(n+1)*(2/abs(x))**(n+.5)*jv(n+.5,abs(x))
def closed_moment(n,p,norm):
    nu=n+.5; lam=2*nu-p
    val=(np.log(np.pi)+2*gammaln(n+1)+2*nu*np.log(2)
         +gammaln(lam)+gammaln(nu+(1-lam)/2)-lam*np.log(2)
         -2*gammaln((lam+1)/2)-gammaln(nu+(1+lam)/2))
    return float(norm**2*np.exp(val))
def constants(n,cutoff):
    fv=lambda p:fourier(p,n,1/beta(.5,n+1))
    gv=lambda p:fourier(p,n//2,1/np.sqrt(beta(.5,n+1)))
    def integral(power,f):
        return sum(quad(lambda p:p**power*f(p)**2,x,min(x+8,cutoff),epsabs=2e-13)[0]
                   for x in range(0,cutoff,8))
    q=closed_moment(n//2,3,1/np.sqrt(beta(.5,n+1)))/(6*np.pi)
    A=closed_moment(n,5,1/beta(.5,n+1))
    qr=integral(3,gv)/(6*np.pi)
    ar=integral(5,fv)
    B=np.pi*beta(.5,2*n+1)/beta(.5,n+1)**2
    Bnumeric=integral(0,fv)
    assert abs(B-Bnumeric)<1e-9
    num=8*C*q*np.sqrt(2*np.pi/beta(.5,n+1))
    pa=2*C*np.sqrt(A*B/15)
    return dict(n=n,q=q,A=A,B=B,occupation=num,pair=pa,total=num+pa,
                std_width=1/np.sqrt(2*n+3),at_unit_rms=(num+pa)/(2*n+3)**1.75, q_tail_error=abs(q-qr), A_tail_error=abs(A-ar))

# CP084 free particle centered at the selected angular direction and pulse origin.
def field_v(v,u):
    v,u=np.broadcast_arrays(v,u)
    A=np.zeros_like(v,dtype=complex);B=np.zeros_like(v,dtype=complex)
    for coef,I in zip(coeff,intervals):
        x,w=norm_rule(*I,16);w=w/np.sqrt(I[1]-I[0])
        K=np.exp(-1j*v[...,None]*x)
        A+=coef*(K@(w*np.sqrt(x)))
        B+=coef*(K@(w*x**1.5))
    return 2*C*np.real(A.conj()*B)*np.sinc(u/(2*np.pi))**2

def geometry(v,u,tau,warp):
    T=(v+u)/2
    ar=1-T/tau
    W=np.exp(warp*np.cos(9*(v-20)))
    H=ar**3*W**3/((v-u)/2)
    dlog=(-3/(2*tau*ar)-1/(v-u)-27*warp*np.sin(9*(v-20)))
    dlogu=(-3/(2*tau*ar)+1/(v-u))
    return H,dlog,dlogu,ar

def rough_geometry(v,u,tau,warp,axis):
    H,dv,du,ar=geometry(v,u,tau,warp)
    return H,dv if axis==0 else du,ar

def direct(tau,warp,axis,n=8,Lv=2.5,Lu=2.0,N=96):
    # x longitudinal and y transverse-in-null-plane offsets, both from center.
    Lx,Ly=(Lv,Lu) if axis==0 else (Lu,Lv)
    x,wx=norm_rule(-Lx,Lx,N);y,wy=norm_rule(-Ly,Ly,N)
    fx=fun(x/Lx,n)/Lx;fy=fun(y/Ly,n)/Ly
    cy,wy=wy*fy,wy
    def uv(x,y):
        return (20+x,-20+y) if axis==0 else (20+y,-20+x)
    v,u=uv(x[None,:],y[:,None])
    H,dlog,ar=rough_geometry(v,u,tau,warp,axis)
    # Profile of the chosen ray in a reflected copy.
    source=field_v(x[None,:],y[:,None])
    ref=4*BETA/(tau**4 * ar**4)
    state=float(cy@(source@(wx*fx))); bg=float(cy@(ref@(wx*fx))) if warp==0 else None
    # Integrate each optical response derivative -source/H from its left boundary.
    # Independently average the resulting q primitive against -dW.
    z,wz=norm_rule(0.,1.,N)
    prim=np.zeros((N,N))
    for i in range(0,N,8):
        sl=slice(i,i+8)
        xs=-Lx+(x[None,sl,None]+Lx)*z
        ys=y[:,None,None]
        vv,uu=uv(xs,ys)
        H0,_,_=rough_geometry(vv,uu,tau,warp,axis)
        prim[:,sl]=-(x[None,sl]+Lx)*((field_v(xs,ys)/H0)@wz)
    dfx=(-2*n*x/Lx**2)*np.maximum(0.,1-(x/Lx)**2)**(n-1)/(Lx*beta(.5,n+1))
    Wprime=H*(dfx[None,:]+fx[None,:]*dlog)
    intparts=float(cy@((-prim*Wprime)@wx))
    assert abs(intparts+state)<max(3e-14,abs(state)*1e-7), (axis,tau,warp,state,intparts)
    counts=[];positive_area=[]
    for yy in y:
        def wder(xx):
            vv,uu=uv(xx,yy);h,dl,_=rough_geometry(vv,uu,tau,warp,axis)
            return dl-2*n*xx/(Lx**2-xx*xx)
        g=np.linspace(-Lx+1e-7,Lx-1e-7,1700)
        ds=wder(g)
        rr=[brentq(wder,g[i],g[i+1]) for i in np.flatnonzero(ds[:-1]*ds[1:]<0)]
        vv,uu=uv(np.array(rr),yy)
        vals=fun(np.array(rr)/Lx,n)/Lx*rough_geometry(vv,uu,tau,warp,axis)[0]
        counts.append(len(rr));positive_area.append(float(np.sum(vals[::2])-np.sum(vals[1::2])))
    M=float(cy@positive_area)
    Hc=float(geometry(20.,-20.,tau,warp)[0])
    uncompensated=float(cy@((source/H)@(fx*wx)))*Hc
    return dict(tau=tau,warp=warp,direction='v' if axis==0 else 'u',Lv=Lv,Lu=Lu,
                flat_state=state,curved_primitive_integration_by_parts=intparts,M=M,
                state_edge_gain_over_4piG=-state/M,
                total_edge_gain_over_4piG=-(state+bg)/M if warp==0 else None,
                ref_flat_weighted_stress=bg, extrema=[min(counts),max(counts)],
                frozen_weight_source=uncompensated)

def main():
    K=[constants(n,640) for n in (4,6,8,10,12,16)]
    K2=[constants(n,1280) for n in (4,6,8,10,12,16)]
    err=max(k["q_tail_error"] for k in K2)
    assert err<2e-5
    cases=[direct(tau,w,d,N=96 if w else 56) for tau,w in [(6.,0.),(8.,0.),(12.,0.),(8.,.25)] for d in [0,1]]
    B=[direct(tau,w,d,N=128 if w else 80) for tau,w in [(6.,0.),(8.,0.),(12.,0.),(8.,.25)] for d in [0,1]]
    errs=max(abs(x['state_edge_gain_over_4piG']-y['state_edge_gain_over_4piG']) for x,y in zip(cases,B))
    assert errs<1e-9
    # Summed anomaly can mask the state contribution.
    assert B[0]['total_edge_gain_over_4piG']<0 and B[4]['total_edge_gain_over_4piG']>0
    wide=lambda L:direct(24.,0.,0,Lv=L,Lu=1.5,N=56)['flat_state']
    r=brentq(wide,2.5,20.)
    shifts=[]
    for eps in [-.08,0.,.08]:
        x=direct(24.,0.,0,Lv=r+eps,Lu=1.5,N=80)
        shifts.append(x)
    assert any(x['flat_state']*x['frozen_weight_source']<0 for x in shifts)
    return dict(compact_constants=K2,constants_cutoff_difference=err,cases=B,quadrature_error=errs,
                near_cancellation_width=r,frozen_false_sign_cases=shifts)
if __name__=='__main__':print(json.dumps(main(),indent=2))
