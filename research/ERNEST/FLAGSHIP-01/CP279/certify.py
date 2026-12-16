from pathlib import Path
import json
import sympy as s
z=s.symbols('z',positive=True)
def exact(q):
    def fields(n):
        k=q-n
        E=s.sqrt(n*(2*q-n))
        P=sum(s.binomial(q,j)*s.binomial(q,n-j)*(-z)**(n-j) for j in range(n+1))/s.binomial(q,n)
        f=P/(1+z)**q
        u=z**(k//2)*f
        v=z**(k//2)*((n-2*q*z/(1+z))*f-2*z*s.diff(f,z))/E
        f0=[sum((-1)**(j-i)*s.binomial(q+j-i-1,j-i)*s.expand(P).coeff(z,i) for i in range(j+1)) for j in range(6)]
        g0=[((n-2*j)*f0[j]-2*q*sum((-1)**(l-1)*f0[j-l] for l in range(1,j+1)))/E for j in range(6)]
        return E,u,v,f0,g0
    n=[6,4,2]
    E,U,V,F,G=zip(*map(fields,n))
    S={}
    for i in range(3):
        for j in range(i,3):
            base=q-(n[i]+n[j])//2
            S[i,j]=s.expand(sum(z**(base+r)*(E[i]+E[j])*sum(F[i][s0]*F[j][r-s0]+G[i][s0]*G[j][r-s0] for s0 in range(r+1)) for r in range(6)))
    cdiag=S[1,1]/2
    ccross=S[0,2]
    # Put the n=4 wave in phase quadrature, and choose real n=2 to cancel its diagonal at exponent 2(q-4).
    a=s.Rational(1,10)
    order=q-4
    b=s.simplify(-a*a*cdiag.coeff(z,order)/ccross.coeff(z,order))
    final=s.expand(a*a*cdiag+b*ccross+b*b*S[2,2]/2)
    verify=[s.simplify(final.coeff(z,k)) for k in range(order-1,order+3)]
    assert verify[0]==0 and verify[1]==0
    assert verify[2]!=0
    # Direct spinor construction for numeric evaluation: no small difference between two large fitted profiles.
    fun=s.lambdify(z,(U[1],V[1],U[0],V[0],U[2],V[2]),'math')
    vals=[]
    for x in [2,3,4,5]:
        import mpmath as mp
        with mp.workdps(70):
            zz=mp.exp(-2*x)
            f=s.lambdify(z,(U[1],V[1],U[0],V[0],U[2],V[2]),'mpmath')
            u,v,r,t,g,h=f(zz)
            b0=mp.mpf(str(b.evalf(68))); ee=list(map(lambda t:mp.mpf(str(t.evalf(68))),E))
            observed=mp.mpf('.01')*ee[1]*(u*u+v*v)+b0*(ee[0]+ee[2])*(r*g+t*h)+b0*b0*ee[2]*(g*g+h*h)
            ratio=observed/zz**(order+1)/mp.mpf(str(verify[2].evalf(68)))
            vals.append([x,str(ratio)])
    return dict(q=q,energies=[str(e) for e in E],phase_quadrature='n=4 purely imaginary',
                n2_amplitude=str(b),cancelled_x_exponents=[2*(order-1),2*order],
                surviving_x_exponent=2*(order+1),coefficients=[str(v) for v in verify],scaled_direct=vals)
out=[exact(q) for q in (12,14)]
Path('collision.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
