import sympy as sp
X,phi,K,n,a,b,mu,V=sp.symbols('X phi K n a b mu V',positive=True)
# P(X) scalar, signature -+++: T_ab=-2P_X d_a psi d_b psi + g_ab P ; trace t = -2 X P_X + 4P  (X = g^ab dpsi dpsi)
P=sp.Function('P')
t=lambda PP: sp.simplify(-2*X*sp.diff(PP,X)+4*PP)
# weight condition t(e^{-2phi}X) = e^{-4(K+1)phi} t(X)  <=> t = c X^{2K+2}
sol=sp.dsolve(sp.Eq(-2*X*P(X).diff(X)+4*P(X), sp.Symbol('c')*X**(2*K+2)),P(X)); print('P(X) =',sol)
for k in [0,1,2]:
    PP=X**(2*k+2); print('K=%d t='%k, t(PP), ' c_s^2=', sp.simplify(sp.diff(PP,X)/(sp.diff(PP,X)+2*X*sp.diff(PP,X,2))))
# canonical scalar P=-X/2-V: m = delta_{2g} t - 4(K+1) t, delta_{2g}X=-2X
PP=-X/2-V; tt=t(PP); m=sp.expand(sp.diff(tt,X)*(-2*X) - 4*(K+1)*tt); print('canonical t=',tt,' m=',sp.factor(m))
# fluid, comoving rep: n has weight -3; t=3 n rho' - 4 rho ; weight condition t ∝ n^{4(K+1)/3}
r=sp.Function('r'); s=sp.dsolve(sp.Eq(3*n*r(n).diff(n)-4*r(n), sp.Symbol('c')*n**sp.Rational(4,3)*n**(sp.Rational(4,3)*K)),r(n)); print('rho(n)=',s)
for k in [1,2]:
    rho=n**sp.Rational(4*(k+1),3); p=sp.simplify(n*sp.diff(rho,n)-rho); print('K=%d p/rho='%k, sp.simplify(p/rho), ' c_s^2=dp/drho=', sp.simplify(sp.diff(p,n)/sp.diff(rho,n)))
