import json,numpy as np
from scipy.special import roots_legendre,spherical_jn,expit
from scipy.optimize import minimize
from scipy.integrate import simpson
Z=np.array([[0.,1.],[-1.,0.]])
Ar=1j*Z
def frame(R,m,n,ss,extra):
    x,w=roots_legendre(n);p=(x+1)/2;E=np.hypot(m,p)
    norm=np.sqrt(w/np.pi)*p
    ap=np.sqrt((1+m/E)/2);am=np.sqrt((1-m/E)/2)
    Kmax=int(R+ss[-1]+extra)
    ks=np.arange(1,Kmax+1);kap=np.r_[ks,-ks];g=2*abs(kap)
    l=np.where(kap>0,abs(kap),abs(kap)-1);ll=np.where(kap>0,abs(kap)-1,abs(kap))
    def rows(r):
        z=p*r
        f=np.stack([spherical_jn(l[:,None],z)*ap,spherical_jn(ll[:,None],z)*am*(-np.sign(kap[:,None]))],axis=1)*norm
        d=np.stack([spherical_jn(l[:,None],z,True)*ap,spherical_jn(ll[:,None],z,True)*am*(-np.sign(kap[:,None]))],axis=1)*(norm*p)
        e=f*E
        return f,d,e
    def matrices(F,D,E):
        sy=lambda A:(A+A.swapaxes(1,2).conj())/2
        return sy(F.swapaxes(1,2)@E),sy(F.swapaxes(1,2)@Z@D),.5*sy(F.swapaxes(1,2)@(-1j*D+Ar@E))
    xr,wr=roots_legendre(4)
    # Quadrature panels for integer shell widths so both resolutions share exact prefix endpoints.
    rr=[R];wq=[0.]
    for i in range(ss[-1]):
        rr.extend(R+i+(xr+1)/2);wq.extend(wr/2)
    fs,ds,es=zip(*[rows(r) for r in rr])
    # real span suffices before complex operator matrices; retain complete numerical low-rank span
    B=np.concatenate([(r/R)*a for r,trip in zip(rr,zip(fs,ds,es)) for a in trip],axis=1)
    u,s,V=np.linalg.svd(B,full_matrices=False)
    d=int(np.max(np.sum(s>1e-10,axis=1)));Q=V[:,:d,:].transpose(0,2,1)
    projerr=np.linalg.norm(B-(B@Q)@Q.transpose(0,2,1),axis=(1,2))
    F,D,E0=fs[0]@Q,ds[0]@Q,es[0]@Q
    rho,pressure,j=matrices(F,D,E0)
    zeta=.01;q=1/(8*np.pi*zeta*R*R)
    mul=(g/(4*np.pi))[:,None,None]/q
    X=(rho+j)*mul;Y=(-pressure-j)*mul
    EE=np.linalg.inv((Q.transpose(0,2,1)/E)@Q)*(2*zeta*g/R)[:,None,None]
    Eact=((Q.transpose(0,2,1)*E)@Q)*(2*zeta*g/R)[:,None,None]
    levels=[]
    sums=np.zeros((3,len(kap),d,d),complex)
    for i,r in enumerate(rr[1:],1):
        f,d,e=fs[i],ds[i],es[i]
        # Construct actual full local operator modulus on its six-dimensional support, then compress.
        U,S,VV=np.linalg.svd(np.concatenate([f,d,e],axis=1),full_matrices=False)
        fv,dv,ev=np.split(U*S[:,None,:],3,axis=1)
        ro,_,jj=matrices(fv,dv,ev)
        vals,vec=np.linalg.eigh(jj)
        ab=(vec*abs(vals)[:,None,:])@vec.swapaxes(1,2).conj()
        H=VV@Q
        factor=(2*zeta*g*r*r*wq[i])[:,None,None]
        P=lambda a:(H.swapaxes(1,2)@a@H)*factor
        sums+=np.stack([P(ro+jj),P(ro-ab),P(ro+ab)])
        if i%4==0 and i//4 in ss:
            levels.append(sums.copy()/(i/4))
    return dict(R=R,m=m,n=n,k=Kmax,rank=Q.shape[-1],X=X,Y=Y,short=EE,actual=Eact,S=np.array(levels),Q=Q,g=g,rows=rows,mat=matrices,q=q,ss=ss,max_row_proj=float(max(projerr)),zeta=zeta)
def solve(d,mode):
    # universal necessary (modulus subtraction), conditional (inward), or sufficient prefix envelope.
    ii={'inward':0,'necessary':1,'envelope':2}[mode]
    S=d['S'][:,ii]
    M=np.concatenate([d['X'][None],S,d['short'][None]],axis=0)
    Ma=M.copy();Ma[-1]=d['actual']
    Y=d['Y'];rhs=np.r_[1,np.ones(len(S)),2.]
    def fn(u,T,pl=False):
        g=Y-np.einsum('i,ibjk->bjk',u,M,optimize=True)
        e,V=np.linalg.eigh(g)
        pp=expit(e/T)
        C=(V*pp[:,None,:])@V.swapaxes(1,2).conj()
        f=u@rhs+np.logaddexp(0,e/T).sum()*T
        h=rhs-np.einsum('ibjk,bkj->i',M,C,optimize=True).real
        if pl:
            upp=float(u@rhs+np.maximum(e,0).sum())
            val=np.einsum('bjk,bkj->',Y,C,optimize=True).real
            cs=np.einsum('ibjk,bkj->i',Ma,C,optimize=True).real
            scale=1./max(1.,max(cs/rhs))
            return upp,scale*val,C*scale,cs*scale
        return float(f),h
    u=np.zeros(len(rhs))
    for T in (.0005,.00005,.000005):
        r=minimize(lambda k:fn(k,T),u,jac=True,bounds=[(0,None)]*len(u),method='L-BFGS-B',
                   options=dict(maxiter=130,ftol=2e-12,gtol=1e-8))
        u=r.x
    upper,lower,C,cs=fn(u,T,True)
    return dict(upper=upper,lower=lower,constraints=cs.tolist(),multipliers=u.tolist()),C
def read_witness(d,C):
    R=d['R'];ev=d['rows'];Q=d['Q'];g=d['g'];mm=d['mat'];z=d['zeta']
    rr=np.linspace(R,R+max(d['ss']),max(d['ss'])*8+1);tab=[]
    for r in rr:
        F,D,E=[a@Q for a in ev(r)];ro,_,J=mm(F,D,E)
        a,b=[np.einsum('b,bjk,bkj->',g,T,C).real/(4*np.pi) for T in (ro,J)]
        tab.append([a,b])
    t=np.array(tab); h=(t[:,0]+abs(t[:,1]))*rr**2
    def pref(i):
        return 8*np.pi*z*simpson(h[:i+1],x=rr[:i+1])/(rr[i]-R)
    lower=(t[:,0]-abs(t[:,1]))*rr**2
    def pp(i):return 8*np.pi*z*simpson(lower[:i+1],x=rr[:i+1])/(rr[i]-R)
    return dict(max_sampled_upper=max(pref(i) for i in range(1,len(rr))),
                max_sampled_lower=max(pp(i) for i in range(1,len(rr))),
               upper_at_widths=[pref(int(k*8)) for k in d['ss']],
               lower_at_widths=[pp(int(k*8)) for k in d['ss']],profile=t.tolist())
out=[]
for R,m in [(50,0),(80,0),(50,.25)]:
  for n,extra in [(36,25),(52,34)]:
    d=frame(R,m,n,[1,2,4,8,12],extra)
    entry={k:d[k] for k in ['R','m','n','rank','q','max_row_proj']}
    for mode in ['necessary','inward','envelope']:
        y,C=solve(d,mode)
        if n==52:y['profile_check']=read_witness(d,C)
        entry[mode]=y
    out.append(entry)
    print(json.dumps({k:({j:x for j,x in v.items() if j!='profile_check'} if isinstance(v,dict) else v) for k,v in entry.items()}),flush=True)
open('result.json','w').write(json.dumps(out,indent=2)+'\n')
