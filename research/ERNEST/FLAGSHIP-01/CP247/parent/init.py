"""CP246 exact paired initialization using CP233's frozen source and PDE."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent/'parent'
sys.path.insert(0,str(P))
from check import bloch, X, Y, Z, P as pauli, SIG, source, rhs, diff
from run import G,eta,g0,bump,make,step
from prior232 import direct
def reverse(H):
    o=H.copy()
    o[2:4]*=-1
    o[4:]=H[4:].reshape(2,2,-1)[::-1].conj().reshape(4,-1)
    return o
def initial(grid,theta,alpha,on):
    g=g0 if on else 0.
    assert abs(alpha)<np.pi/2 and np.cos(alpha)>(eta if on else 0)
    def ode(x,z):
        R,m=z
        q=eta*bump(R)**2
        D=np.tan(theta)**2/abs(g0)*q
        rr=np.sqrt(1-2*G*m/R)
        return rr,4*np.pi*D*(np.cos(alpha)-(q if on else 0.))*rr
    b=solve_ivp(ode,(grid[0],grid[-1]),[grid[0],0.],rtol=3e-13,atol=3e-14,t_eval=grid,max_step=.009)
    assert b.success and len(b.t)==len(grid)
    R,m=b.y
    assert (1-2*G*m/R).min()>0.
    y=eta*bump(R)**2
    a=np.sqrt(R*np.sin(theta)*y/(8*abs(g0)*np.cos(theta)**2))
    u=np.array([[1,np.exp(1j*theta)],[1,np.exp(-1j*theta)]],complex)
    U=np.cos(alpha/2)*np.eye(2)-1j*np.sin(alpha/2)*X
    c=np.einsum('ab,sb,k->sak',U,u,a)
    H=np.zeros((8,len(grid)),complex); H[0]=R;H[4:]=c.reshape(4,-1)
    return H,m
def unpack_sources(C,d,g):
    H,rho,pr,pt,f,*_=source(C,d,g)
    return np.stack([rho,pr,pt,f])
def initialize_audit():
    x=np.linspace(.1,3.7,721);dx=.005
    gmax=0.;pairs=[]
    for t in [.35,.65]:
      for on in [True,False]:
        g=g0 if on else 0.
        base,m0=initial(x,t,0.,on);b,n0=make(x,t,g)
        assert np.max(abs(base-b))<1e-12 and np.max(abs(m0-n0))<1e-12
        for a in [.2,.4,.6]:
            B,m=initial(x,t,a,on);C,mc=initial(x,t,-a,on)
            D=diff(B,dx)[0];E=diff(C,dx)[0]
            full=rhs(B,dx,g);Cfull=rhs(C,dx,g)
            s=unpack_sources(B,D,g);s0=unpack_sources(C,E,g)
            R=B[0].real;y=eta*bump(R)**2
            exact=np.tan(t)**2/abs(g0)/R**2*y*(np.cos(a)-(y if on else 0.))
            ex=[]
            c=B[4:].reshape(2,2,-1);cx=D[4:].reshape(2,2,-1)
            n,delta,M,J,Q,Zd,Ysum,Zsum=bloch(c)
            assert max(abs(J))<1e-13 and max(abs(delta))<1e-13
            for i in np.where(n>1e-3)[0][::7]:
                T,_=direct(c[:,:,i],cx[:,:,i],R[i],0.,g)
                ex.append(float(max(abs(s[:,i]-[T[0,0],T[3,3],T[2,2],T[0,3]]))))
            errs=[np.max(abs(B[:4]-C[:4])),max(abs(m-mc)),np.max(abs(s-s0)),
                  np.max(abs(s[0]-exact)),np.max(abs(s[3])),np.max(abs(reverse(B)-C)),np.max(abs(reverse(full)+Cfull)),max(ex)]
            gmax=max(max(errs),gmax)
            rate=lambda z:2*np.einsum('saq,ab,sbq,s->q',c.conj(),Y,z[4:].reshape(2,2,-1),SIG).real
            exactRate=-8*g*M*Zd/R**2; Rg=rate(full)
            assert np.max(abs(Rg-exactRate))<3e-11
            k=int(np.argmax(Q)); h0=1e-5
            dtT=(unpack_sources(B+h0*full,diff(B+h0*full,dx)[0],g)-unpack_sources(B-h0*full,diff(B-h0*full,dx)[0],g))/(2*h0)
            dTc=(unpack_sources(C+h0*Cfull,diff(C+h0*Cfull,dx)[0],g)-unpack_sources(C-h0*Cfull,diff(C-h0*Cfull,dx)[0],g))/(2*h0)
            ps=dtT-dTc
            expected=-4*exactRate/R**3
            # Both energy and flux differences have zero first time derivative;
            # check numerical conservation formulation at the exact same frozen slice.
            err2=max(np.max(abs(ps[0])),np.max(abs(ps[1]-expected)),np.max(abs(ps[3])))
            pairs.append(dict(theta=t,alpha=a,on=on,errors=list(map(float,errs)),rho_min=float(min(s[0])),rho_peak=float(max(s[0])),mADM=float(m[-1]),min_F=float(min(1-2*G*m/R)),min_cos_minus_contact=float(np.cos(a)-(eta if on else 0)),
                Q_t_peak_formula=float(exactRate[k]),Q_t_peak_rhs=float(Rg[k]),alpha_origin_x=float(x[k]),
                initial_pair_stress_derivative_error=float(err2),predicted_second_derivative_pair=float(16*np.pi*G*exactRate[k]/R[k]**2)))
    assert gmax<5e-11
    return dict(max_pair_error=float(gmax),initial_pairs=pairs)
if __name__=='__main__':
    q=initialize_audit()
    Path('initial_checks.json').write_text(json.dumps(q,indent=2)+'\n')
    for z in q['initial_pairs']:print(z)
