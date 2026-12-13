import json
import mpmath as m
m.mp.dps=110

def compare(L,a):
    L=m.mpf(L); a=m.mpf(a)
    C=(L*L-2)/4+(L-2)/2+m.log(4*(L-1))/2
    eps=m.exp(C-1/a)
    def I(z):
        b=1+z/2
        return (L*L-2)/4+b*(L-2)/2+b*b/2*(m.log(L-b)+m.log(-b)-2*m.log(-z/2))
    w=m.findroot(lambda w:I(1j*eps*w)-1/a,(m.mpc(1),m.mpc(1,m.mpf('.01'))),tol=m.mpf("1e-62"))
    z=1j*eps*w
    assert m.im(z)>0 and abs(I(z)-1/a)<m.mpf("1e-60")
    return dict(lambda_=float(L),attraction=float(a),re=m.nstr(m.re(z),20),
                im=m.nstr(m.im(z),20),asymptotic=m.nstr(eps,20),relative=abs(float(m.im(w)))+abs(float(m.re(w)-1)))

print(json.dumps([compare(l,a) for l in [1.5,2,4] for a in ['.025','.05','.08']],indent=2))
