import numpy as np, json
from scipy.special import roots_legendre,spherical_jn
from scipy.integrate import cumulative_simpson
from scipy.optimize import minimize_scalar
C=1/(2*np.pi**2)
BINS=[(.17,.27),(.87,.97)]

def setup(N):
    x,w=roots_legendre(N)
    f=np.exp(1-1/(1-x*x))
    return [(k:=(b+a+(b-a)*x)/2,W:=(b-a)*w/2,f/np.sqrt(W@(f*f))) for a,b in BINS]

def amps(t,r,R,data,s,mirror=1):
    k,w,g=data
    # Phase and sign of the imaginary lower radial component follow the 3D Fourier transform.
    P=np.exp(-1j*s*(t[:,None]-mirror*R)*k)
    j=k*r[:,None]
    b0,b1=spherical_jn(0,j),s*spherical_jn(1,j)
    h=w*k*g
    stack=lambda a,b:np.array([a@h,b@h])
    return (stack(P*b0,P*b1),stack(P*b0*(-1j*s*k),P*b1*(-1j*s*k)),
            stack(-P*k*spherical_jn(1,j),P*k*s*spherical_jn(1,j,derivative=True)))

def kern(U,V):
    u,ut,ur=U;v,vt,vr=V
    ident=lambda u,v:np.sum(u.conj()*v,axis=0)
    alpha=lambda u,v:1j*(u[0].conj()*v[1]-u[1].conj()*v[0])
    H=lambda a,b,ip:1j*(ip(u,b)-ip(a,v))/2
    rho=H(ut,vt,ident);pr=-H(ur,vr,alpha)
    J=(H(ut,vt,alpha)-H(ur,vr,ident))/2
    pp=lambda z,s:z[0]+1j*s*z[1]
    rows=[rho,pr,J,(rho-pr)/2,rho+pr-2*J,rho+pr+2*J]
    for idx,s in [(4,1),(5,-1)]:
        f=pp(u,-s);g=pp(v,-s)
        fa=pp(ut+s*ur,-s);ga=pp(vt+s*vr,-s)
        assert np.max(np.abs(rows[idx]-1j*(f.conj()*ga-fa.conj()*g)/2))<2e-14
    return C*np.array(rows)

def basis(R,t,r,S,phi=np.pi,block=220):
    t,r=np.broadcast_arrays(t,r);shape=t.shape;t,r=t.ravel(),r.ravel()
    results=[]
    for i in range(0,t.size,block):
        pts=(t[i:i+block],r[i:i+block])
        # Form a time-reversed duplicate without requiring orthogonal reflected modes in one species.
        U=amps(*pts,R,S[0],1);V=amps(*pts,R,S[1],-1)
        U2=amps(-pts[0],pts[1],R,S[0],1);V2=amps(-pts[0],pts[1],R,S[1],-1)
        pop=(kern(U,U)-kern(V,V)).real;pop2=(kern(U2,U2)-kern(V2,V2)).real
        coh=2*np.real(np.exp(-1j*phi)*kern(U,V));coh2=2*np.real(np.exp(-1j*phi)*kern(U2,V2))
        flip=[0,1,2,3,5,4]
        b=lambda M: M[flip]*np.array([1,1,-1,1,1,1])[:,None]
        results.append(np.stack([pop+b(pop2),coh+b(coh2)]))
    return np.concatenate(results,axis=2).reshape(2,6,*shape)

def op(R,L,S,n=100):
    tt,ww=roots_legendre(n);t=tt*L
    ys=[basis(R,t,R+s*t,S)[:,i] for s,i in [(1,4),(-1,5)]]
    return np.array([-4*np.pi*L*((R+s*t)*z)@ww for s,z in zip([1,-1],ys)])

def energy(S):
    return 4*sum(W@(k*g*g) for k,W,g in S)

def sample(R,N,dr):
    S=setup(N); en=energy(S)
    r=np.arange(0,R+900+dr,dr)
    B=basis(R,0.,r,S)
    m=cumulative_simpson(4*np.pi*r*r*B[:,0],x=r,axis=1,initial=0)
    c=np.divide(2*m,r,out=np.zeros_like(m),where=r>0)
    # Spin-filled, time-reflected stress gives J=0 at t=0 exactly.
    assert np.max(np.abs(B[:,2]))<1e-16
    tt=np.linspace(-3,3,25);rr=R+np.linspace(-6,6,25);h=.001
    dd=lambda fn: (-fn(2*h)+8*fn(h)-8*fn(-h)+fn(-2*h))/(12*h)
    b=basis(R,tt,rr,S);dt=dd(lambda z:basis(R,tt+z,rr,S));drr=dd(lambda z:basis(R,tt,rr+z,S))
    ward=[float(np.max(np.abs(z)*rr**2)) for z in [dt[:,0]+drr[:,2]+2*b[:,2]/rr,dt[:,2]+drr[:,1]+2*(b[:,1]-b[:,3])/rr]]
    def arr(L):return op(R,L,S)[1]
    opt=minimize_scalar(lambda L:-arr(L)[1],bounds=(.02,1.3),method='bounded')
    L=opt.x; gain=float(-opt.fun);gains=op(R,L,S)
    # Large-R shell mass change tests the leading chiral identity.
    shell=(np.interp(R-2*L,r,m[1])-np.interp(R+2*L,r,m[1]))
    occ=[]
    for n in [1e-8,1e-6,1e-4,.001,.01,.05,.1,.25,.5,1.]:
        amp=np.sqrt(n*(1-n))
        A=amp*gains[:,1]+n*gains[:,0]
        cap=np.max(np.abs(amp*c[1]+n*c[0]))
        occ.append(dict(n=n,E=n*en,gain=A.tolist(),gain_over_E=float(A[1]/(en*n)),peak_comp=float(cap),
                    negative_mass=float(np.min(n*m[0]+amp*m[1])),weak_rescale_margin=float(.1*A[1]/(cap*np.sqrt(.9)))))
    return dict(R=R,order=N,dr=dr,energy_full=en,integrated_population_mass=m[0,-1],
                integrated_coherence_mass=m[1,-1],ward=ward,point=basis(R,0.,R,S).tolist(),
                max_coherence_gain=gain,L=L,shell_drop=float(shell),Rgain=float(R*gain),
                max_comp=np.max(np.abs(c),axis=1).tolist(),occ=occ,
                gain_window=[(x,op(R,x,S)[1].tolist()) for x in [.25,.5,1,2,4,8,16,32,64] if x<R/2])
if __name__=='__main__':
    def flat(L,S):
        x,w=roots_legendre(150);t=2*L*x
        v=[]
        for k,W,g in S:
            z=np.exp(-1j*t[:,None]*k)
            v.append((z@(W*g),z@(W*k*g)))
        (G,G1),(H,H1)=v
        K=-C/2*np.real(G*H1-G1*H)
        return -8*np.pi*2*L*(w@K)
    M=minimize_scalar(lambda L:-flat(L,setup(180)),bounds=(.02,1.3),method='bounded')
    cases=[sample(R,N,dr) for R,N,dr in [(50,140,.1),(100,180,.06),(100,240,.03),(300,260,.08),(800,360,.1)]]
    for r in cases:
        assert max(r['ward'])<1e-9,r['ward']
        assert r['max_coherence_gain']>0
        assert abs(r['integrated_coherence_mass'])<1e-5
        assert abs(r['integrated_population_mass']-r['energy_full'])<1e-4
        assert np.max(np.abs(np.array(r['occ'][1]['gain'])-r['occ'][1]['gain'][0]))<1e-16
        assert abs(r['Rgain']-r['shell_drop'])<.00018
    print(json.dumps(dict(cases=cases, asymptotic=dict(L=M.x,Rgain=-M.fun)),indent=2))
