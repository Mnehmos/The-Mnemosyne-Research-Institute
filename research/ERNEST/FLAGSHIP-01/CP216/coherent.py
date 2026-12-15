#!/usr/bin/env python3
"""Full coherent first-order stress matrix on a fixed gate; independent of the comparator."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw

def test(k,ne,nx,edges,rtol):
    x0=3-2*np.log(2.)
    top=k/np.sqrt(27.)
    Dspan=.78*np.sqrt(k)
    boundaries=[(top-Dspan,top-.5*Dspan),(top-.5*Dspan,top),(top,top+Dspan),(top+Dspan,.65*k),(.65*k,1.9*k)]
    assert all(0<lo<hi for lo,hi in boundaries)
    E=np.concatenate([lo+(hi-lo)*(np.arange(ne)+.5)/ne for lo,hi in boundaries])
    dE=np.concatenate([np.full(ne,(hi-lo)/ne) for lo,hi in boundaries])
    ne=len(E)
    h=5.5
    y=np.linspace(-h,h,nx)
    def data(x):
        u=lambertw(np.exp(.5*x-1)).real
        r=2*(1+u); f=u/(1+u)
        return r,f,k*np.sqrt(f)/r
    def rhs(x,z):
        v=data(x)[2]
        a,b=z.reshape((2,ne))
        return (1j*np.array([E*a-v*b,v*a-E*b])).ravel()
    def fl(a,b):
        return abs(a)**2-abs(b)**2
    ans=[]
    central=[]
    for q,sgn in zip(edges,(-1,1)):
        r,f,v=data(q)
        vp=v*(3-r)/r**2
        p=np.sqrt(E*E-v*v)
        A=E*vp/(4*p**3)
        t=np.arctanh(v/E)/2
        c=np.cosh(t);s=np.sinh(t)
        a,b=(np.ones(ne),1j*A) if sgn==1 else (-1j*A,np.ones(ne))
        U=np.array([c*a+s*b,s*a+c*b])
        U/=np.sqrt(abs(fl(*U)))
        res=solve_ivp(rhs,(q,x0-sgn*h),U.ravel(),method='DOP853',rtol=rtol,atol=rtol*.05,
                      max_step=0.53/E.max(),dense_output=True)
        assert res.success
        ans.append(res.sol(x0+y).reshape(2,ne,nx))
        central.append(res.sol(x0).reshape(2,ne))
    L,R=central
    flip=lambda A:np.conjugate(A[::-1])
    det=lambda A,B:A[0]*B[1]-A[1]*B[0]
    W=det(L,R)
    # Normalize by exact unit incoming flux of the seeds: the flip Wronskians
    # are +/-1 algebraically, not estimated by differences of large squares.
    T=-1/W
    rr=-det(L,flip(R))/W
    rl=det(R,flip(L))/W
    U=np.stack([ans[0],ans[1]],axis=0)*T[None,None,:,None]
    tp=np.abs(T)**2
    flux=max(np.max(abs(abs(rr)**2+tp-1)),np.max(abs(abs(rl)**2+tp-1)),
             np.max(abs(fl(*U[0])+tp[:,None])),np.max(abs(fl(*U[1])-tp[:,None])))
    raw_flux=max(np.max(abs(fl(*ans[0])+1)),np.max(abs(fl(*ans[1])-1)))
    drift=np.max(abs(det(*ans)/W[:,None]-1))
    # Check incoming/reflected reconstruction at the matching point scaled
    # by the outgoing columns; the physical currents are checked separately.
    join=max(np.max(np.abs(T*L-flip(R)-rr*R)/(1+np.abs(T*L)+np.abs(R))),
             np.max(np.abs(T*R-flip(L)-rl*L)/(1+np.abs(T*R)+np.abs(L))))
    r,f,v=data(x0+y)
    D=1j*np.stack((E[None,:,None]*U[:,0]-v*U[:,1],v*U[:,0]-E[None,:,None]*U[:,1]),axis=1)
    w=(1-(y/h)**2)**8/(f*r*r)*(y[1]-y[0])
    out=[]
    for sgn in (-1,1):
        ix=(1+sgn)//2
        norm=np.sqrt(dE/(2*np.pi*E))[:,None]
        phase=np.exp(-1j*sgn*E[:,None]*y)
        F=(U[:,ix]*phase*norm).reshape(2*ne,nx)
        dF=((sgn*D[:,ix]-1j*E[:,None]*U[:,ix])*phase*norm).reshape(2*ne,nx)
        K=1j/2*((F.conj()*w)@dF.T-(dF.conj()*w)@F.T)
        herm=np.max(abs(K-K.conj().T))
        vals=np.linalg.eigvalsh(K)
        ee=np.tile(E,2)
        near=ee<top+Dspan
        sub=ee<top
        high=ee>=top+Dspan
        far=ee>=.65*k
        near_norm=float(np.linalg.norm(K[np.ix_(near,high)],2))
        sub_norm=float(np.linalg.norm(K[np.ix_(sub,high)],2))
        far_norm=float(np.linalg.norm(K[np.ix_(near,far)],2))
        out.append(dict(sign=sgn,min=float(vals[0]),max=float(vals[-1]),
                   near_to_above_norm=near_norm,sub_to_above_norm=sub_norm,near_to_high_norm=far_norm,
                   hermitian_error=float(herm)))
    return dict(k=k,D=float(Dspan),ne=ne,nx=nx,flux_error=float(flux),raw_unit_flux_error=float(raw_flux),wronskian_relative_drift=float(drift),matching_scaled_residual=float(join),min_transmission=float(tp.min()),rays=out)

def main():
    out=[]
    for k in (80,128,256):
        boundary_1=test(k,10,3401,(-25.,34.),5e-11)
        boundary_2=test(k,10,3401,(-31.,42.),2e-12)
        t_ref=test(k,10,5201,(-31.,42.),2e-12)
        e_ref=test(k,16,5201,(-31.,42.),2e-12)
        td=max(abs(x['min']-y['min']) for x,y in zip(t_ref['rays'],boundary_2['rays']))
        ed=max(abs(x['min']-y['min']) for x,y in zip(t_ref['rays'],e_ref['rays']))
        bd=max(abs(x['min']-y['min']) for x,y in zip(boundary_1['rays'],boundary_2['rays']))
        assert td<1e-7 and bd<2e-5 and e_ref['flux_error']<3e-7 and e_ref['wronskian_relative_drift']<3e-7 and e_ref['matching_scaled_residual']<1e-8
        out.append(dict(boundary_1=boundary_1,boundary_2=boundary_2,time_refined=t_ref,energy_refined=e_ref,time_diff=td,energy_diff=ed,boundary_diff=bd))
        print(k,td,ed,bd,flush=True,file=__import__('sys').stderr)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
