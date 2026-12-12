import json
import numpy as np
from scipy.special import spherical_jn as j, roots_legendre
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar, minimize
from axial_cp070 import grid, matrices, optimal, profiles
from source_cp065 import checkstress, g
eps=.1
S=8*np.pi

def inputs(R,L,n,u):
    gd=grid(n,L,1.);p,E,dw,_,_=gd
    F,O=matrices(R,gd)
    U=u*R/(2*(1-eps))
    z=[];d=[];local=[];qrs=[]
    for X,sgn in [(F,1.),(O,-1.)]:
        ZE=np.array([[sgn,1/R],[1/R,-sgn]])
        Y=X*E
        H=np.vstack([X,Y]);Q,_=np.linalg.qr(H.T,mode='reduced')
        qrs.append(Q)
        Z=S*R*R*U*X.T@ZE@X
        D=S*R*R*U*(X.T@Y+Y.T@X)
        z.append(Z);d.append(D);local.append((Q.T@Z@Q,Q.T@D@Q))
    C=optimal(R,gd)[0]
    credit=S*R*R*g*(C*U)**2 # F=-Delta d, half the null correction
    return gd,U,z,d,local,1+credit,qrs

def top(a):
    return float(eigh(a,subset_by_index=[a.shape[0]-1,a.shape[0]-1],eigvals_only=True)[0])

def local_opt(R,L,n,u,control=False):
    gd,U,Z,D,A,b,Q=inputs(R,L,n,u)
    def fun(t):return t*b+max(0.,*(top(z-t*d) for z,d in A))
    opt=minimize_scalar(fun,bounds=(0,3),method='bounded',options={'xatol':2e-12})
    t=opt.x if opt.fun<fun(0) else 0.
    val=fun(t)
    if control:
        assert abs(val-t*b-max(0.,*(top(z-t*d) for z,d in zip(Z,D))))<1e-10
    row=dict(R=R,L=L,u=u,Ecap=U,Fcap=b-1,trace_only=fun(0),lagrange_density=t,trace_density=val)
    if control:
        row['local_eigs_agree']=True
    return row

def regional(R,L,n,u,nr, sharpen="integrated"):
    gd,U,Z,D,A,b,Q=inputs(R,L,n,u);p,E,dw,a,bb=gd
    def cum(rad):
        x,w=roots_legendre(nr)
        rs=(1+x)*rad/2
        V=rs[:,None]*np.sqrt(w[:,None]*rad/2)*np.sqrt(dw/(2*E))*np.sqrt(S)
        j0=j(0,rs[:,None]*p);j1=j(1,rs[:,None]*p)
        out=[]
        for l0,l1 in [(V*j0*a,V*j1*bb),(V*j0*bb,V*j1*a)]:
            M=l0.T@l0+l1.T@l1
            out.append(M*(E[:,None]+E)/2)
        return out
    Cs=[cum(r) for r in (R,R+1/L,R+2/L,R+4/L,R+8/L)]
    I=np.eye(n)
    # Region R..infinity, then R..S each. Signed kinetic energy kept.
    radii=[R+h/L for h in (1,2,4,8)]
    caps=[]
    for rr in radii:
        if sharpen=="uniform":
            Q0=np.sqrt(9*np.arcsinh(L)**2-np.arctan(L)**2)/(4*np.pi**2)
            integral=Q0**2*(1/R-1/rr)
        elif sharpen=="integrated":
            x,w=roots_legendre(32)
            tt=(R+rr+(rr-R)*x)/2
            cc=np.array([optimal(t,gd)[0] for t in tt])
            integral=(rr-R)/2*np.dot(w,tt**2*cc**2)
        else:integral=np.inf
        caps.append(min(eps,4*np.pi*g*U*integral))
    X=[[U*((1-eps)*I-Cs[0][i]),*[U*(cj[i]-Cs[0][i]-cap*I) for cj,cap in zip(Cs[1:],caps)]] for i in range(2)]
    Bs=np.array([(u-1)*R/2,*(h/(2*L) for h in (1,2,4,8))])
    # Scale the regional coefficients to be O(1) at useful λ.
    # Exterior bound may have zero RHS; use U rather than dividing by RHS.
    X=[np.array(x)/U for x in X];Bs/=U
    ell=local_opt(R,L,n,u);best=[ell['trace_density'],np.r_[ell['lagrange_density'],np.zeros(len(Bs))]]
    def eval(y,mode='both'):
        off=y[0]*b+y[1:]@Bs
        J=[z-y[0]*d-np.tensordot(y[1:],x,axes=(0,0)) for z,d,x in zip(Z,D,X)]
        vals=[top(j) for j in J]
        k=int(np.argmax(vals))
        val=off+max(0.,vals[k])
        if val<best[0]:best[:]=[val,y.copy()]
        if mode=='value':return val
        if vals[k]<0:return val,np.r_[b,Bs]
        _,v=eigh(J[k],subset_by_index=[n-1,n-1]);v=v[:,0]
        grad=np.r_[b-v@D[k]@v,Bs-np.array([v@xi@v for xi in X[k]])]
        return val,grad
    for s in (0.,1.,5.):
        minimize(eval,np.r_[ell['lagrange_density'],np.full(len(Bs),s)],method='L-BFGS-B',
                 bounds=[(0.,None)]*(1+len(Bs)),jac=True,options={'maxiter':80,'ftol':1e-11})
    val,y=best;val=eval(y,'value')
    return dict(R=R,L=L,u=u,n=n,nr=nr,local=ell['trace_density'],regional=val,dual=y.tolist(),
                binding=eps,shell_cap_mode=sharpen,shell_binding_fraction_caps=caps,free_energy_cap=U,outer_radii=radii)

def witness(R,L,u):
    # This optimizer only addresses the local convex dual. Reconstruct a principal branch
    # at the optimizer, which may exceed one of the relaxed inequalities at a tie.
    n=256
    val=local_opt(R,L,n,u,True)
    gd,U,Z,D,A,b,Q=inputs(R,L,n,u)
    t=val['lagrange_density'];eigvec=[eigh(z-t*d) for z,d in A]
    k=np.argmax([x[0][-1] for x in eigvec])
    v=Q[k]@eigvec[k][1][:,-1]
    zo=float(v@Z[k]@v); dd=float(v@D[k]@v)
    f,o=(v,np.zeros_like(v)) if k==0 else (np.zeros_like(v),v)
    # Pure parity: A vanishes identically (clean free-only control).
    w=min(1-eps,1/dd) if dd>0 else 1-eps
    rr=np.unique(np.r_[np.linspace(0,2*R+12,2601),R])
    vec,dv,aa,H,P=profiles(rr,gd,np.sqrt(U*w)*f,np.sqrt(U*w)*o);i=np.searchsorted(rr,R)
    z=4*np.pi*R*R*(H[i]-P[i]);dd=S*R*R*H[i]
    assert abs(z-w*zo)<1e-9
    mat=checkstress(vec[i]*[1,1j,1,1j],dv[i]*[1,1j,1,1j],[0,0,1],R,-g)[2]
    assert max(abs(mat[0,0]-H[i]),abs(mat[3,3]-P[i]),np.max(abs(aa)))<5e-14
    from scipy.integrate import cumulative_simpson
    C=cumulative_simpson(S*rr**2*H,x=rr,initial=0)
    qr=np.divide(C,rr,out=np.zeros_like(rr),where=rr>0)
    return dict(R=R,L=L,u=u,z=z,dR=dd,nominal_scalar_density_missing=1-dd,spinor_qR=qr[i],spinor_min_q=min(qr),
                spinor_max_q=max(qr),spinor_mass_ratio_infty=2*U*w/R,
                q_at_neighbors=np.interp([R+h/L for h in (1,2,4,8)],rr,qr).tolist(),min_energy_density=H.min(),
                branch=('even' if k==0 else 'odd'))
if __name__=='__main__':
    from itertools import product
    runs=[]; controls=[]
    for R,L,u in product((1.57134840263677,3.,6.,9.,16.,24.,32.,48.,64.,96.),(.5,1.,2.,4.),(1.,1.25,2.)):
        a=local_opt(R,L,160,u)
        nr=max(220,int(.8*R*L))
        b=local_opt(R,L,nr,u)
        # n=160 already overresolves the p oscillations at |pR|=384 for products j_l² (period π).
        if abs(a['trace_density']-b['trace_density'])>2e-8:
            c=local_opt(R,L,2*nr,u)
            assert abs(b['trace_density']-c['trace_density'])<2e-8
            controls.append([R,L,u,a['trace_density'],b['trace_density'],c['trace_density']])
        runs.append(b)
    print(json.dumps(dict(local=runs,refinement_controls=controls,
                         witness=[witness(*a) for a in [(32.,4.,1.25),(48.,4.,1.25),(64.,2.,1.25),(96.,1.,1.25),(64.,4.,2.)]]),indent=2,default=lambda a:a.item()))
