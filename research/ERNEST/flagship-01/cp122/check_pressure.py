import json
import mpmath as m
m.mp.dps=85
d=m.mpf(6);G=m.mpf('0.01')*4/9
def H(a,p):
    lam=6*G/(m.pi*a*a)
    gap=m.sqrt(d*d+4*lam*lam)
    E0=(d-gap)/2
    return ((d*p[1].conjugate()*p[1]-2*lam*m.re(p[0].conjugate()*p[1])).real-E0)/a
def pscale(a,p):
    lam=6*G/(m.pi*a*a);om=m.sqrt(d*d+4*lam*lam)
    e=H(a,p)*a
    W=-2*m.re(p[0].conjugate()*p[1])+2*lam/om
    P=e/3+2*lam*W/3
    return P/(2*m.pi**2*a**4)
def nearpsi(a,t,s):
    lam=6*G/(m.pi*a*a); theta=m.atan2(2*lam,d)/2
    gg=[m.cos(theta),m.sin(theta)]; hh=[-m.sin(theta),m.cos(theta)]
    return [m.sqrt(1-t)*gg[i]+m.exp(1j*s)*m.sqrt(t)*hh[i] for i in [0,1]]
rows=[]
for a in [m.mpf('0.5'),m.mpf('0.9'),m.mpf(1),m.mpf(2)]:
 for t in [m.mpf('1e-8'),m.mpf('0.01'),m.mpf('0.4'),m.mpf(1)]:
  for s in [m.mpf(0),m.mpf('.31'),m.pi/2]:
    p=nearpsi(a,t,s)
    z=-m.diff(lambda a0:H(a0,p),a)/(6*m.pi**2*a*a)
    p2=pscale(a,p)
    rows.append(dict(a=float(a),p=float(t),phi=float(s),difference=float(abs(z-p2))))
assert max(q['difference'] for q in rows)<1e-75
print(json.dumps(rows,indent=2))
