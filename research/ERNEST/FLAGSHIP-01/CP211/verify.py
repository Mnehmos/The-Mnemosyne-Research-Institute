#!/usr/bin/env python3
"""Finite matrix diagnostic from the first-order equation; analytic paper is separate."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw

def test(k,ne,nx,edges,rtol):
    x0=3-2*np.log(2.)
    top=k/np.sqrt(27.)
    boundaries=[(top-1.5,top),(top,top+1.5),(top+1.5,.62*k),(.62*k,1.6*k),(1.6*k,3.4*k)]
    assert all(0<lo<hi for lo,hi in boundaries)
    E=np.concatenate([lo+(hi-lo)*(np.arange(ne)+.5)/ne for lo,hi in boundaries])
    dE=np.concatenate([np.full(ne,(hi-lo)/ne) for lo,hi in boundaries])
    ne=len(E)
    y=np.linspace(-3.,3.,nx)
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
        res=solve_ivp(rhs,(q,x0-sgn*3),U.ravel(),method='DOP853',rtol=rtol,atol=rtol*.05,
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
    w=(1-(y/3)**2)**8/(f*r*r)*(y[1]-y[0])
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
        near=ee<top+1.5
        sub=ee<top
        high=ee>=top+1.5
        far=ee>=1.6*k
        near_norm=float(np.linalg.norm(K[np.ix_(near,high)],2))
        sub_norm=float(np.linalg.norm(K[np.ix_(sub,high)],2))
        far_norm=float(np.linalg.norm(K[np.ix_(near,far)],2))
        out.append(dict(sign=sgn,min=float(vals[0]),max=float(vals[-1]),
                   near_to_above_norm=near_norm,sub_to_above_norm=sub_norm,near_to_high_norm=far_norm,
                   hermitian_error=float(herm)))
    return dict(k=k,ne=ne,nx=nx,flux_error=float(flux),raw_unit_flux_error=float(raw_flux),wronskian_relative_drift=float(drift),matching_scaled_residual=float(join),min_transmission=float(tp.min()),rays=out)

def main():
    out=[]
    for k in (16,32,64):
        coarse=test(k,4,769,(-21.,26.),1e-8)
        fine=test(k,7,1537,(-28.,32.),1.3e-13)
        time_refined=test(k,7,2305,(-28.,32.),1.3e-13)
        diff=max(abs(x['near_to_above_norm']-y['near_to_above_norm']) for x,y in zip(fine['rays'],time_refined['rays']))
        assert diff<3e-9 and time_refined["flux_error"]<4e-7 and time_refined["wronskian_relative_drift"]<4e-7 and time_refined["matching_scaled_residual"]<2e-10 and max(a["hermitian_error"] for a in time_refined["rays"])<1e-12, (k,diff,time_refined["flux_error"],time_refined["wronskian_relative_drift"],time_refined["matching_scaled_residual"])
        out.append(dict(coarse=coarse,fine=fine,time_refined=time_refined,cross_norm_refine_error=float(diff),top=float(k/np.sqrt(27.))))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
