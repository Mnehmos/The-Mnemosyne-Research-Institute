"""Reconstruct relaxed complex witnesses, their actual masses, and rank-one comparators."""
import csv,json,numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar,brentq
from scipy.integrate import solve_ivp,cumulative_simpson
from scipy.interpolate import CubicSpline
from flow import Flow,solve
from numpy import pi
def con(M,X):
    r=M.r; D=lambda A: np.einsum('xij,ji->x',A,X).real
    d=D(M.D(M.x)); j=D(M.J(M.x)); p=D(M.Pt(M.x))
    return r,d,j,p
def source(r,d,j,p,f,W,scalar):
    u=r/W;m=(abs(u)<1)
    a=np.zeros_like(r);a[m]=scalar/W*np.exp(1-1/(1-u[m]*u[m]))
    b=.8*u*a
    v=4*pi*r*r*(a*a+b*b);w=-8*pi*r*r*a*b
    return f*d+v,f*j+w,f*p+v
def calculate(r,d,j,p,f,W,A):
    d,j,p=source(r,d,j,p,f,W,A)
    ds,js,ps=[CubicSpline(r,v) for v in (d,j,p)]
    r0=max(r[1]*.35,1e-5)
    a=max(ds(r0)/3,0.)
    ode=lambda x,y:[(ds(x)-np.sqrt(max(y[0],0.))*js(x)-y[0])/x]
    sol=solve_ivp(ode,(r0,r[-1]),[a],method='DOP853',rtol=7e-10,atol=2e-11,max_step=.13,dense_output=True)
    assert sol.success
    qa=sol.sol(r[1:])[0]; k=int(np.argmax(qa))+1
    x=min(max(1,k),len(r)-2)
    m=minimize_scalar(lambda t:-sol.sol(t)[0],bounds=(max(r0,r[x-1]),r[x+1]),method='bounded')
    rr=float(m.x); q=float(-m.fun);z=(ds(rr)-ps(rr))/2
    zb=np.maximum(0.,cumulative_simpson(d,x=r,initial=0)[1:]/r[1:])
    pic=cumulative_simpson(d[1:]-np.sqrt(zb)*j[1:],x=r[1:],initial=0)/r[1:]
    # Picard lower is meaningful only if d and inward j hold as exact constraints; here diagnostic.
    return [q,rr,z,float(min(d)),float(max(j)),float(ds(rr)-js(rr)),float(max(pic)),float(min(qa))]
def reconstruct(P,N,x,mode):
    B=Flow(P,N,750,.026)
    rr,X=solve(B,x,mode,105,full=True)
    M=Flow(P,N,1040,.0145)
    T=np.linalg.solve(M.W,B.W)
    X=T@X@T.T
    l,V=eigh(X)
    Y=np.outer(V[:,-1],V[:,-1].conj())*l[-1]
    W=x/P/.73597681384
    out=[]
    for label,data in [('mixture',X),('leading_vector',Y)]:
        z=con(M,data)
        base=calculate(*z,1,W,0.)
        xf=brentq(lambda f:calculate(*z,f,W,0.)[0]-1,0.,max(2.,3/max(base[0],.05)),xtol=2e-9)
        ext=calculate(*z,xf,W,0.)
        # Transparent extra amplitude sweep for the mixed diagnostic. Not a search over scalar shapes.
        for weight in ([.65, .85,1.] if mode=='mixed' else [1.]):
            w=weight*xf; base2=calculate(*z,w,W,0.)
            if mode=='mixed' and base2[0]<.999999:
                u=brentq(lambda a:calculate(*z,w,W,a)[0]-1,0.,1.8,xtol=2e-9)
            else:u=0.
            f=calculate(*z,w,W,u)
            out.append([P,N,x,mode,label,sum(l),l[-1]/sum(l),rr[6],base[0],base[1],base[4],xf,
                        ext[1],ext[2],ext[3],ext[4],weight,u,*f])
    return out,{'P':P,'N':N,'x':x,'mode':mode,'whiten_B':B.W.tolist(),'X_audit_real':X.real.tolist(),'X_audit_imag':X.imag.tolist()}
if __name__=='__main__':
    with open('reconstructed.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('Pmax N x_source case state trace_audit purity_audit relaxed_z raw_exact_q_peak raw_exact_r_peak raw_max_quantized_j pure_norm_fixed_amplitude pure_exact_r_peak pure_exact_z_at_peak pure_min_d pure_max_j target_fraction scalar_amplitude normalized_q_peak normalized_r_peak normalized_z minimum_d maximum_j critical_d_minus_j picard_qmax minimum_q'.split())
        out=[]
        for cfg in [(4.,18,40.,'pure'),(4.,18,48.,'pure'),(4.,18,40.,'mixed'),(4.,18,48.,'mixed')]:
            z,X=reconstruct(*cfg);w.writerows(z);f.flush();out.append(X)
    with open('flow_witnesses.json','w') as h:json.dump(out,h)
