import numpy as np
import itertools as it
import json

def annih(k,d=16):
    z=np.zeros((d,d),complex)
    for j in range(d):
        if j>>k&1:
            z[j-(1<<k),j]=(-1)**((j&((1<<k)-1)).bit_count())
    return z
ann=np.array([annih(k) for k in range(4)])
cre=np.transpose(ann.conj(),(0,2,1))
def noproduct(ops):
    sign=(-1)**sum((not opa[0]) and opb[0] for i,opa in enumerate(ops) for opb in ops[i+1:])
    v=1
    for create,k,c in ops: v*=c
    if abs(v)<1e-16:return np.zeros((16,16),complex)
    mat=np.eye(16,dtype=complex)
    for create,k,_ in sorted(ops,key=lambda x:not x[0]):
        mat=mat@(cre[k] if create else ann[k])
    return sign*v*mat
def su2(x):
    a,b,c,d=x
    return np.array([[a+1j*d,c+1j*b],[-c+1j*b,a-1j*d]])
def local(x):
    U=np.eye(2);V=su2(x).conj().T
    psi=[[(False,0+i,U[r,i]) for i in range(2)]+[(True,2+i,V[r,i]) for i in range(2)] for r in range(2)]
    dagger=[[(not z,k,c.conjugate()) for z,k,c in qq] for qq in psi]
    C=sum(noproduct(ops) for ops in it.product(dagger[0],dagger[1],psi[1],psi[0]))
    return C
def design():
    axes=np.r_[np.eye(4),-np.eye(4)]
    body=np.array(list(it.product([-.5,.5],repeat=4)))
    return np.r_[axes,body]
def test():
    q=design(); rng=np.random.default_rng(122); O,_=np.linalg.qr(rng.normal(size=(4,4)))
    x=np.mean([local(v) for v in q],axis=0)
    y=np.mean([local(v) for v in q@O],axis=0)
    frame_error=np.max(abs(x-y))
    assert frame_error<1e-15 and np.max(abs(x-x.conj().T))<1e-15
    pq=[0,15]; rem=[k for k in range(16) if k not in pq]
    Q=x[np.ix_(pq,pq)]
    assert abs(Q[0,0])+abs(Q[1,1])<1e-15
    assert abs(abs(Q[0,1])-1)<1e-15
    close=np.max(abs(x[np.ix_(rem,pq)]))
    assert close<1e-15
    # V=-8g/Vc C. Choose quartic basis vector phase so V04 is negative.
    return dict(sphere_C_block=[[complex(m).real for m in r] for r in Q],
                exact_zero_charge_block_invariance_error=close,rotated_haar_rule_error=frame_error,
                W_nonzero_entries=int(np.count_nonzero(abs(x)>1e-14)))
print(json.dumps(test(),indent=2))
