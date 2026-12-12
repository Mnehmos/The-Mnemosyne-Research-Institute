import json, numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from sector_cp082 import sector,destroy

def lowdata(e,C,M,q,cap=1,k=0.):
    B,_,E0,H1,S=sector(e,C,M,1.,cap,q)
    L=np.array([i for i,(_,a,b) in enumerate(B) if max(a,b)==0])
    G=np.array([i for i,(_,a,b) in enumerate(B) if max(a,b)>0])
    if k: H1=np.diag(E0)+k*(H1-np.diag(E0))
    return B,E0,H1,S,L,G

def projection_data(e,C,M,rows,q=2):
    B,E0,H,S,L,G=lowdata(e,C,M,q)
    Bm,im,Em,Hm,Sm=sector(e,C,M,0.,1,q-1)
    E=E0[L];dif=E0[G,None]-E[None,:]
    V=H-np.diag(E0)
    U1=-V[np.ix_(G,L)]/dif
    U2=-(V[np.ix_(G,G)]@U1)/dif
    sk=U1.conj().T@S[np.ix_(G,G)]@U1+S[np.ix_(L,G)]@U2
    sk=sk+U2.conj().T@S[np.ix_(G,L)]
    fk=np.zeros_like(sk); maprows=[]
    for r in rows:
        A=destroy(r,B,im)
        C1=A[:,G]@U1
        fk+=C1.conj().T@(C1*(-Em[:,None]+E[None,:]/2))+E[:,None]/2*(C1.conj().T@C1)
        maprows.append(A[:,L])
    f=np.vstack(maprows)
    return fk,sk,E,f

def darkness(f,E):
    out=[];ens=[]
    for x in np.unique(np.round(E,10)):
        I=np.flatnonzero(abs(E-x)<1e-10)
        mat=f[:,I];s,U=eigh(mat.conj().T@mat)
        Z=np.eye(len(E))[:,I]@U[:,s<1e-10]
        if Z.shape[1]:
            out.append(Z)
            ens.extend([E[I[0]]]*Z.shape[1])
    return np.column_stack(out),np.array(ens)

def model(e,C,M,rows):
    F,S,E,A=projection_data(e,C,M,rows)
    f,s,_,_=projection_data(e,C,M,rows,q=0)
    D,Ed=darkness(A,E)
    contrast=lambda a,b:D.conj().T@(a-b[0,0]*np.eye(len(E)))@D
    return contrast(F,f),contrast(S,s),Ed,D

def kernel(H,E,L,style='gauss'):
    x=(E[:,None]-E[None,:])*L
    return H*(np.exp(-x*x/2) if style=='gauss' else np.sinc(x/np.pi))

def loweig(x):
    return float(eigh(x,eigvals_only=True,subset_by_index=[0,0])[0])

def summary(f,s,Ed):
    H=f+s
    return dict(dim=len(Ed),Ef=Ed.tolist(),zero=loweig(H),ferm=loweig(f),
                scalar=loweig(s),dephase=loweig(H*(abs(Ed[:,None]-Ed[None,:])<1e-10)),
                gaussian=[loweig(kernel(H,Ed,T)) for T in [.1,.3,1,3,10,30,100]])

def chiral(m,p,q):
    I=np.eye(2);Z=np.zeros_like(I)
    sig=[np.array(s,complex) for s in [[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]]
    alpha=[np.block([[Z,s],[s,Z]]) for s in sig]; beta=np.block([[I,Z],[Z,-I]])
    v=np.column_stack((np.kron([1,1],[0,1]),np.kron([1,-1],[1,0])))/np.sqrt(2)
    P=np.repeat(np.array([[p,0],[-p,0],[0,q],[0,-q]]),2,axis=0)
    E=np.sqrt(m*m+np.sum(P*P,axis=1))
    U=np.column_stack([(v[:,j%2]+(m*beta+x*alpha[0]+y*alpha[1])@v[:,j%2]/E[j])/np.sqrt(2) for j,(x,y) in enumerate(P)])
    L=(U[:2]-U[2:])/np.sqrt(2)
    C=-2*L.T@np.array([[0,1],[-1,0]])@L
    C*=np.all(np.abs(P[:,None,:]+P[None,:,:])<1e-12,axis=-1)
    R=[(np.eye(4)-s*alpha[2])@U/np.sqrt(2) for s in [1,-1]]
    return E,C,R

def exact(e,C,M,rows,k,cap,D,Tvalues,other=None,q=2):
    B,E0,H,S,L,G=lowdata(e,C,M,q,cap,k)
    evals,U=eigh(H)
    dim=len(L); assert max(evals[:dim])<min(evals[dim:])
    sel=U[:,:dim]
    assert np.max(abs(evals[:dim]-np.sort(E0[L]))) < np.min(E0[G]-max(E0[L]))/3
    ev,VV=eigh(sel[L,:]@sel[L,:].conj().T)
    J=sel.conj().T[:,L]@(VV/np.sqrt(ev))@VV.conj().T@D
    _,im,_,Hm,_=sector(e,C,M,k,cap,q-1)
    _,iv,_,Hv,Sv=sector(e,C,M,k,cap,0)
    Bv=sorted(iv,key=iv.get)
    _,iN,_,HN,_=sector(e,C,M,k,cap,-1)
    w0,u0=eigh(Hv,subset_by_index=[0,0]); u0=u0[:,0]
    Svac=np.vdot(u0,Sv@u0).real
    en=evals[:dim]; Ebar=(en[:,None]+en[None,:])/2
    def opt(R):
        O=sel.conj().T@S@sel
        fv=0.
        for row in R:
            a=destroy(row,B,im)@sel
            O+=Ebar*(a.conj().T@a)-a.conj().T@Hm@a
            av=destroy(row,Bv,iN)@u0
            fv+=w0[0]*np.vdot(av,av).real-np.vdot(av,HN@av).real
        return O-(Svac+fv)*np.eye(dim)
    A=opt(rows)
    ans=dict(averages=[float(loweig(J.conj().T@kernel(A,en,t)@J)) for t in Tvalues], norm_error=float(np.max(abs(J.conj().T@J-np.eye(D.shape[1])))))
    if other is not None:
        O=opt(other)
        lo,V=eigh(J.conj().T@A@J)
        p=J@V[:,0]
        ans['other_on_minimizer']=float(np.vdot(p,O@p).real)
    return ans

def main():
    r=np.random.default_rng(8301);ran=[];best=None;phys=[];dim=6
    e=np.array([.2]*3+[.9]*3)
    for i in range(160):
        q=r.normal(size=(dim,dim))+1j*r.normal(size=(dim,dim))
        C=(q-q.T)/(2*np.sqrt(dim)); M=float(1.83+3*r.random())
        row=(r.normal(size=(1,dim))+1j*r.normal(size=(1,dim)))/(2*np.sqrt(dim))
        f,s,Ed,D=model(e,C,M,row);o=summary(f,s,Ed)
        if best is None or o['zero']<best[0]:best=(o['zero'],i,M,C,row,o,D)
        ran.append([i,M,o['zero'],o['ferm'],o['scalar'],o['dephase']])
    _,i,M,C,R,o,D=best
    a=exact(e,C,M,R,.0005,2,D,[0,.1,.3,1,3,10])
    for (m,p,q) in [(0.25,.6,.3),(.1,.6,.15),(.01,.85,.1),(.3,1.,.05),(.1,.8,.4),(.25,.6,.55)]:
        E,C0,Rs=chiral(m,p,q)
        for bar in [1.015,1.07,1.25,1.7,2.5,6.]:
            M0=2*max(E)*bar
            f,s,Ed0,Dk=model(E,C0,M0,Rs[0]);o0=summary(f,s,Ed0)
            phys.append([m,p,q,M0,o0['zero'],o0['ferm'],o0['scalar'],o0['dephase'],o0['gaussian']])
    row=min(phys,key=lambda v:v[4])
    E,C0,Rs=chiral(*row[:3]);M0=row[3]
    f,s,Ed0,Dk=model(E,C0,M0,Rs[0])
    exacts=[]
    for k in [.0002,.0001]:
      for cap in [1,2,3]:
        exacts.append(dict(k=k,cap=cap,result=exact(E,C0,M0,Rs[0],k,cap,Dk,[0,.1,.3,1,3,10],Rs[1])))
    complex_data=lambda C:np.stack([C.real,C.imag],-1).tolist()
    return dict(random=ran,best_random=dict(i=i,M=M,e=e.tolist(),C=complex_data(C),row=complex_data(R),summary=o,exact=a),
                physical=phys,best_physical=row,physical_exact=exacts)
if __name__=='__main__':print(json.dumps(main(),indent=2))
