"""CP171 analytic and independent numerical finite-time gate integrals."""
import math,json
import numpy as np
from scipy.integrate import quad,quad_vec
from scipy.special import erf

SQ=math.sqrt
pi=math.pi
sS=.85
sD=.70
sB=1.05
smix=(sD**-2+sB**-2)**(-.5)
sp=(sD**-2+2*sB**-2)**(-.5)
J=SQ(pi/2)

def metrics(T,tau_c=None):
    center=T*J/SQ(1+(sS*T)**-2)
    iv=1/(2*T*T)+(0 if tau_c is None else tau_c**-2)
    a=sD*sD+iv;b=sD*sD
    norm=2*pi/SQ(iv*(iv+2*b))
    quadrant=.25+math.asin(b/a)/(2*pi)
    seq2=center*sD/SQ(2*pi)*norm*quadrant
    pm=center*sp/SQ(2*pi)
    inter=center*.5/SQ(1+iv/(smix*smix))
    return seq2,pm,inter

def independently(T,tau_c=None):
    iv=1/(2*T*T)+(0 if tau_c is None else tau_c**-2)
    def kdelta(u):return sD/SQ(2*pi)*np.exp(-(sD*u)**2/2)
    def kmix(u):return smix/SQ(2*pi)*np.exp(-(smix*u)**2/2)
    norm=quad(lambda z: np.exp(-z*z*(1+(sS*T)**-2)/2),-np.inf,np.inf,epsabs=1e-11)[0]*T/2
    # Change variables r=(τ+τ')/2, u=|τ−τ'|, domain r≥u/2.
    # Integrate inner r using erfc relation to test quadrant formula.
    from scipy.special import erfc
    integral=quad(lambda u:kdelta(u)*np.exp(-iv*u*u/4)*erfc(u*SQ(iv)/2),0,np.inf,epsabs=1e-11)[0]*SQ(pi/iv)
    pc=quad(lambda u:kmix(u)*np.exp(-iv*u*u/2),0,np.inf,epsabs=1e-11)[0]
    return norm*integral,norm*sp/SQ(2*pi),norm*pc

def c170_jacobian():
    m=1.;M=.75;k=SQ(7)/4;Ecap=SQ(M*M+.75**2)
    Etot=2*Ecap+1.; Pel=Etot-M
    ss=Pel**2-k*k
    p0=SQ(ss/4-1)
    u0=(Pel/2-Ecap)*SQ(ss)/(k*p0)
    def detunings(p,u):
        rs=2*SQ(m*m+p*p); e=SQ(rs*rs+k*k)
        kz=k/2+e*p*u/rs; kx=p*SQ(1-u*u)
        vp=e/2+k*p*u/rs; vq=e-vp
        intE=SQ(m*m+kx*kx+(kz-k)**2)
        return np.array([e+M-Etot,.5*((vp+M-intE-1.)-(intE+vq-2*Ecap))])
    z=np.array([p0,u0]);jac=np.stack([(detunings(*(z+d))-detunings(*(z-d)))/(2e-5) for d in 1e-5*np.eye(2)],axis=-1)
    assert np.max(np.abs(detunings(*z)))<1e-12 and abs(np.linalg.det(jac))>.1
    return dict(pstar=p0,cosine=u0,jacobian=jac.tolist(),determinant=float(np.linalg.det(jac)))

def gate_check():
    def gate(x):
        return (1-x*x)**5 if abs(x)<1 else 0.
    rows=[]
    # Same envelopes translated in scaled time, then reverse them.
    full=quad(lambda x:gate(x)**2,-1,1,epsabs=1e-12)[0]
    for space in [-2.4,-.9,0,.9,2.4]:
        def upstream(s):
            return quad(lambda u:gate(u)**2,-1,min(1,s),epsabs=1e-11)[0] if s>-1 else 0.
        A=quad(lambda s:gate(s-space)**2*upstream(s),space-1,space+1,
               points=[x for x in [-1.,1.] if space-1<x<space+1],epsabs=1e-10)[0]
        B=quad(lambda s:gate(s)**2*gate(s-space)**2,-1,1,
               points=[x for x in [space-1,space+1] if -1<x<1],epsabs=1e-10)[0]
        C=quad(lambda s:gate(s)**2*gate(s-space),-1,1,
               points=[x for x in [space-1,space+1] if -1<x<1],epsabs=1e-10)[0]
        rows.append(dict(delay=space,ordered_A=A,norm_product=full**2,overlap_B=B,overlap_C=C))
    assert rows[0]['ordered_A']==0 and abs(rows[-1]['ordered_A']-full**2)<1e-12
    assert rows[0]['overlap_B']==rows[-1]['overlap_C']==0
    assert abs(rows[2]['ordered_A']-.5*full*full)<1e-11
    return rows

if __name__=='__main__':
    A=pi/2; B=1/(2*sD); D=J*sp/SQ(2*pi); C=J/2
    test=[]
    for T in [2.,5.,10.,20.,40.,100.,200.,500.]:
      for tau in [None,3.,T/2]:
        a,b,k=metrics(T,tau)
        aa,bb,kk=independently(T,tau)
        err=max(abs(a-aa)/max(1,a),abs(b-bb)/max(1,b),abs(k-kk)/max(1,k))
        assert err<2e-11
        test.append(dict(T=T,overlap_time=tau,seq=a,prompt=b,cross=k,relative_check=err,
             seq_after_T2_over_T=(a-A*T*T)/T if tau is None else None,plus_residual_over_T=(a+b+2*k-A*T*T)/T if tau is None else None,
             minus_residual_over_T=(a+b-2*k-A*T*T)/T if tau is None else None))
    k=metrics(500)
    assert abs((k[0]-A*500*500)/500+B)<.005
    print(json.dumps(dict(sigma_total=sS,sigma_relative=sD,prompt_band=sB,asymptotic=dict(seq_A=A,seq_loss_B=B,prompt_D=D,cross_C=C,
      residual_plus=-B+D+2*C,residual_minus=-B+D-2*C),results=test,compact_gate_control=gate_check(),CP170_local_detuning_coordinates=c170_jacobian()),indent=2))
