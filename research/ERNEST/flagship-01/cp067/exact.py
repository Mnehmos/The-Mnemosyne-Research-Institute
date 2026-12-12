"""Finite-measure massless anisotropic countercheck; symbolic isotropic identities."""
from fractions import Fraction as F
import json
import sympy as S
from mpmath import iv
iv.dps=40

def integral(a,b,k):return (b**(k+1)-a**(k+1))/(k+1)
def anis():
    # Units: g n=1, B=2. N=1 and plus h only.
    # Lower band E=1-p, group velocity -1. Upper E=p-3, velocity +1.
    neg1,neg2=F(4,5),F(9,10)
    pos1,pos2=F(151,50),F(61,20)
    c=F(19,20)
    nminus=(1-c)*integral(neg1,neg2,2)
    a=5*nminus/integral(pos1,pos2,2)
    nplus=a*integral(pos1,pos2,2)
    assert 0<a<1 and nplus==5*nminus
    n=nplus+nminus;D=nplus-nminus
    assert 3*D==2*n
    tminus=(1+c+c*c)/3;tplus=a*a/3
    pvminus=-(1-c)*integral(neg1,neg2,3)
    pvplus=a*integral(pos1,pos2,3)
    em=nminus+pvminus
    ep=pvplus-3*nplus
    assert ep>0 and em>0 and min(1-neg2,pos1-3)>0
    Kt=em+ep+tminus*pvminus+tplus*pvplus
    Kperp=em+ep+((1-tminus)*pvminus+(1-tplus)*pvplus)/2
    assert Kt<0 and Kperp>0
    rho=em+ep + (D*D+(n*n+D*D)/2)/n
    # Moments omit 1/(2*pi^2); g n_phys=1 and g=3*pi*G/2.
    zeta=iv.pi*(iv.mpf(4)/3)*pos2.numerator**2*n.denominator/(pos2.denominator**2*n.numerator)
    return dict(n_scaled=str(n),D_scaled=str(D),V="1",B="2",equatorial_halfwidth=str(a),
                radial_upper=list(map(str,[pos1,pos2])),radial_lower=list(map(str,[neg1,neg2])),
                min_physical_freq=str(min(1-neg2,pos1-3)),rho_scaled=str(rho),
                K_direction_scaled=str(Kt),K_transverse_scaled=str(Kperp),zeta_interval=str(zeta))

def identities():
    e,k,d,n,sig,g,b,m,M,C,ell=S.symbols('e k d n sig g b m M C ell',real=True)
    V=g*n;Cdef=d**2+sig**2+(n**2+d**2)/2
    maps={b:3*g*d,M:m-2*g*sig}
    # e = int eps f; k = int [p-hB]^2/eps f; only for N=1 here,
    # while the paper derives sums of separately dressed species.
    rho=e+b*d+2*g*sig**2-g*Cdef
    P=(k+b*d)/3-g*Cdef
    nec=S.expand((rho+P-(e-V*n+k/3+b*d/3)).subs(maps))
    sec=S.expand((rho+3*P-(2*(e-V*n)-m*sig)).subs(k,e-M*sig).subs(maps))
    assert nec==sec==0
    for N in [1,2,5,10,100]:
        nea=3*S.pi/(2*(2+S.Rational(7,4*N)))
        sea=3*S.pi/(2*(2+S.Rational(3,N)))
        ane=3*S.pi/(2*(4+S.Rational(3,N)))
        yield dict(N=N,NEC_weak_sufficient=str(nea),SEC_weak_sufficient=str(sea),anisotropic_even_NEC_weak_sufficient=str(ane))
if __name__=='__main__':
    print(json.dumps(dict(calculation_units="multiply scaled massless moments by 1/(2*pi^2)",
                          positive_full_energy_anisotropic=anis(),weak_bounds=list(identities())),indent=2))
