import sympy as s
p,x=s.symbols('p x',positive=True)
H=-p/x;pdot=-s.sqrt(p)/x;U=p*(3*p-1)/(2*x*x)
assert s.simplify(3*H**2-pdot**2-2*U)==0
assert s.simplify(-s.diff(H,x)+pdot**2)==0
assert s.simplify(-s.diff(pdot,x)+3*H*pdot-2*U/s.sqrt(p))==0
C=s.symbols('C',positive=True)
S=s.sqrt(1+C*C); q=(S-1)/2; v=(1+S)/C; t=s.symbols('t',real=True)
assert s.simplify(s.expand(q*(1+t*t)+1-C*t-q*(t-v)**2))==0
Z=s.symbols('Z',positive=True)
e=s.symbols('e',real=True)
# Compare Jordan and Einstein metric radial derivatives on the same ray.
R=s.Function('R')(x); ell=s.Function('ell')(x)
rJ=s.exp(-ell)*R; F=s.exp(2*ell)
yJ=s.simplify(F*s.diff(rJ,x)/rJ)
assert s.simplify(yJ-F*(s.diff(R,x)/R-s.diff(ell,x)))==0
print('Friedmann, Raychaudhuri, scalar equation, conformal expansion and sharp squared inequality verified.')
