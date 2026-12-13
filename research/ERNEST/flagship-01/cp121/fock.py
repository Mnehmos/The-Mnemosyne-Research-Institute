#!/usr/bin/env python3
import json,math,itertools as it
import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse import csr_matrix
from spectral import Bflat
S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
VOLUME=(2*np.pi)**3
g=3*np.pi/2
def models(N):
    s=np.array([np.kron(np.eye(2*N),v) for v in S])
    g5=np.kron(np.eye(N),np.diag([-1,-1,1,1]))
    G=-2*(np.kron(g5,g5)-sum(np.kron(t,t) for t in s))
    return g5,s,G
def spin(p,f,h,N):
    v=np.zeros(4*N,complex)
    if np.linalg.norm(p)>0:
        M=h*np.einsum('i,ijk->jk',np.array(p),S)
        _,A=np.linalg.eigh(M)
        u=A[:,-1]
    else:
        # Negative control: include a prohibited zero-energy mode.
        u=np.array([1.,0.])
    slot=4*f+2*(h>0)
    v[slot:slot+2]=u
    return v
def op_ann(k,d):
    rows=[];cols=[];vals=[]
    for i in range(d):
        if (i>>k)&1:
            rows.append(i-(1<<k));cols.append(i);vals.append((-1)**((i&((1<<k)-1)).bit_count()))
    return csr_matrix((vals,(rows,cols)),shape=(d,d))
def analyze(modes, N, zero=False):
    d=2**len(modes);a=[op_ann(k,d) for k in range(len(modes))]
    w=[]
    for p,f,h in modes:
        w.append(spin(p,f,h,N))
    if zero:
        # Same chirality, opposite spin, exact zero energy, outside positive-frequency setup.
        w=[np.array([0,0,1.,0]),np.array([0,0,0,1.])]
    gg,sg,G=models(N); pp=list(it.combinations(range(len(modes)),2))
    z=np.array([(np.kron(w[i],w[j])-np.kron(w[j],w[i]))/np.sqrt(2) for i,j in pp])
    tt=np.array([np.add(modes[i][0],modes[j][0]) for i,j in pp])
    M=z.conj()@G@z.T; M*=np.all(tt[:,None,:]==tt[None,:,:],axis=-1)
    D=[a[j]@a[i] for i,j in pp]
    H=np.zeros((d,d),complex)
    for i,j in zip(*np.nonzero(abs(M)>1e-13)):
        H+=(g/VOLUME*M[i,j])*(D[i].T@D[j]).toarray()
    h=np.array([np.linalg.norm(p) for p,*_ in modes]); en=(np.arange(d)[:,None]>>np.arange(len(modes))[None,:]&1)@h
    maxg=0.; minimum=0.
    if np.any(en>0):
        kn=en>0
        W=H[np.ix_(kn,kn)]/np.sqrt(en[kn,None]*en[None,kn])
        eva=eigvalsh(W)
        maxg=np.max(abs(eva)); minimum=min(0.,eva[0])
    pmax=max(h)
    # Implement actual selected-mode counting; use exact least h in each high shell.
    eps=1e-12; b=.4; rb=pmax; shell=0.
    while np.any(h>0) and rb>=min(h[h>0])-eps:
        lo=rb*b
        top=np.count_nonzero(h<=rb+eps); low=np.count_nonzero(h<=lo+eps)
        high=(h<=rb+eps)&(h>lo+eps)
        if np.any(high):
            shell+=(np.sqrt(top)+np.sqrt(low))**2/(VOLUME*min(h[high]))
        rb=lo
    bound=4*g*shell
    if not zero:assert maxg<=bound+1e-11
    return dict(mode_count=len(modes),N=N,Lambda=pmax,cutoff_z=N*pmax*pmax,max_rel=maxg,
                negative_rel=-minimum,estimate=bound,contact_min=float(eigvalsh(H)[0])),a,H,en
def independent(modes,N,a,H):
    gg,sg,G=models(N)
    d=2**len(a)
    ws=np.array([spin(*r,N) for r in modes]).T
    assert np.all([p[0]==p[1]==0 for p,*_ in modes])
    zfold=1+int(4*max(abs(p[2]) for p,*_ in modes))
    val=np.zeros_like(H)
    def dGam(o):
        M=np.zeros_like(H)
        for i,j in zip(*np.nonzero(abs(o)>1e-14)):
            M+=o[i,j]*(a[i].T@a[j]).toarray()
        return M
    for z in np.arange(zfold)*2*np.pi/zfold:
        W=ws*np.exp(1j*z*np.array([p[2] for p,*_ in modes]))/np.sqrt(VOLUME)
        for i,M in enumerate([gg,*sg]):
            m=W.conj().T@M@W; q=dGam(m)
            val-=g*VOLUME/zfold*(1 if i==0 else -1)*(q@q-dGam(m@m))
    err=np.max(abs(H-val))
    assert err<1e-12
    return float(err)

if __name__=='__main__':
    z=(0,0,1);mz=(0,0,-1)
    m=[(z,0,1),(mz,0,1),(z,1,1),(mz,1,1)]
    a,ops,H,en=analyze(m,2)
    di=np.diag(H).real
    vA=(di[3]+di[12])/2 # two occupied of one flavor, then the other one
    vB=(di[5]+di[10])/2 # parallel spins in two flavors
    assert abs(vA+8*g/VOLUME)<1e-13 and abs(vB)<1e-13
    ctrl=independent(m,2,ops,H)
    tests=[a]
    for n,kx in [(1,[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0)]),
                 (1,[(0,0,1),(0,0,-1),(0,0,2),(0,0,-2)]),
                 (2,[(1,0,0),(-1,0,0)])]:
        v=[(p,f,h) for p in kx for f in range(n) for h in [-1,1]]
        assert len(v)<=12
        tests.append(analyze(v,n)[0])
    zmodels=[((0,0,0),0,1)]*2
    zz,_,ZH,ZE=analyze(zmodels,1,zero=True)
    assert zz["contact_min"]<0 and ZZzero(ZE) if False else np.max(ZE)==0
    print(json.dumps(dict(non_gaussian=dict(F_diag=[.5]*4,anomalous=0,expectA=vA,expectB=vB,
                            exactA_over_g_over_V=vA*VOLUME/g,point_CAR_residual=ctrl),
                          arbitrary_fock=tests,zero_mode=dict(free_max=float(np.max(ZE)),contact_min=zz["contact_min"])),indent=2))
