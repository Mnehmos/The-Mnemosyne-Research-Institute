"""Exact common free Hamiltonian check, plus fixed flavor-unitary paired replay."""
from init import *
from numpy.random import default_rng
def mat(a):
    c=a.reshape(2,2,-1);return np.stack([c[0],Z@c[1]],axis=1)
def raw(a):
    return np.stack([a[:,0,:],Z@a[:,1,:]]).reshape(4,-1)
def flavor(H,U):
    b=H.copy(); b[4:]=raw(np.einsum('suk,uv->svk',mat(H[4:]),U));return b
def Urot(a):
    return np.cos(a/2)*np.eye(2)-1j*np.sin(a/2)*X
def pairing(t,a):
    x=np.array([1,np.exp(1j*t)])
    def B(a):return np.column_stack([Urot(a)@x,Z@Urot(a)@x.conj()])
    P=B(a);M=B(-a)
    U=np.linalg.solve(P,M)
    return U,float(np.max(abs(P@P.conj().T-M@M.conj().T)))
def test():
    x=np.linspace(.1,3.7,361); dx=.01;dt=.0025
    rr=[];rng=default_rng(246)
    # Generic non-conjugate spatial configurations test covariance, not just the two special shells.
    errors=[];breaks=[]
    for i in range(100):
        H=np.zeros((8,23),complex)
        H[0]=rng.uniform(.7,3,23);H[1:4]=rng.normal(size=(3,23))*.1
        H[4:]=rng.normal(size=(4,23))*.2+1j*rng.normal(size=(4,23))*.2
        U,_=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))
        er=rhs(flavor(H,U),dx,0.)-flavor(rhs(H,dx,0.),U)
        errors.append(float(np.max(abs(er))))
        br=rhs(flavor(H,U),dx,g0)-flavor(rhs(H,dx,g0),U)
        breaks.append(float(np.max(abs(br[4:]))))
    for t in [.35,.65]:
      for a in [.2,.4,.6]:
        U,r0=pairing(t,a)
        for co in [False,True]:
            g=g0 if co else 0.; P,_=initial(x,t,a,co);R,_=initial(x,t,-a,co)
            maxf=0.;maxmt=0.;sf0=float(np.max(abs(R-flavor(P,U))))
            e0=rhs(R,dx,g)-flavor(rhs(P,dx,g),U)
            init_source_break=float(np.max(abs(e0[4:])))
            for k in range(321):
                maxf=max(maxf,float(np.max(abs(R-flavor(P,U)))))
                maxmt=max(maxmt,float(np.max(abs(R[:4]-P[:4]))))
                P=step(P,dt,dx,g);R=step(R,dt,dx,g)
            rr.append(dict(theta=t,alpha=a,on=co,max_initial_density_matrix_error=r0,unitary_error=float(np.max(abs(U.conj().T@U-np.eye(2)))),mixing_offdiag=float(abs(U[0,1])),
                           initial_state_match=sf0,initial_source_break=init_source_break,forward_state_mismatch=maxf,forward_metric_mismatch=maxmt))
    assert max(errors)<2e-11
    assert max(v['forward_metric_mismatch'] for v in rr if not v['on'])<1e-9
    assert max(v['initial_state_match'] for v in rr)<2e-12
    assert min(v['initial_source_break'] for v in rr if v['on'])>.01
    out=dict(random_fixtures=100,full_free_rhs_covariance_error=max(errors),generic_contact_break_max=max(breaks),pairs=rr)
    Path('flavor_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':test()
