"""A positive-frequency circle control with exact pointwise first-order density cancellation."""
import numpy as np, sympy as s, json
from pathlib import Path
I=s.I;E0=s.sqrt(2);e=[s.Integer(1),E0,s.sqrt(5)]
U=[s.Matrix([1,(1-I*p)/E])/s.sqrt(2) for p,E in zip((0,1,2),e)]
S=s.Matrix([[0,1],[1,0]])
sl=[s.simplify((U[1].conjugate().T*U[j])[0]) for j in (0,2)]
b=[s.simplify((U[1].conjugate().T*S*U[j])[0]) for j in (0,2)]
B=[-1/((E0+e[0])*sl[0]),1/((E0+e[2])*sl[1])]
for j in range(3):
 p=j;h=s.Matrix([[0,1+I*p],[1-I*p,0]])
 assert all(s.simplify(x)==0 for x in h*U[j]-e[j]*U[j])
assert [s.simplify(B[a]*(E0+e[j])*sl[a]) for a,j in enumerate((0,2))]==[-1,1]
response=s.simplify(2*s.re(B[0]*b[0]+B[1]*b[1]))
assert float(response)<-.45
# Angular bilinear check at x=0 and second-order scaling.
x=np.arange(4096)*2*np.pi/4096
f=np.array([np.asarray(u,dtype=complex).ravel()[:,None]*np.exp(1j*j*x) for j,u in enumerate(U)])
d=f[0]*complex(B[0])+f[2]*complex(B[1]);hd=f[0]*complex(e[0]*B[0])+f[2]*complex(e[2]*B[1])
dotE=np.real(np.sum(f[1].conj()*hd+d.conj()*f[1]*float(E0),axis=0))
dotN=2*np.real(np.sum(f[1].conj()*d,axis=0))
assert max(abs(dotE))<1e-14 and abs(np.mean(dotN))<1e-14
rho=lambda a,h:np.real(np.sum(a.conj()*h,axis=0))
eps=(.1,.05,.025)
err=[float(np.max(abs(rho(f[1]+r*d,float(E0)*f[1]+r*hd)-float(E0)))) for r in eps]
assert np.allclose(np.array(err[:-1])/np.array(err[1:]),4.,atol=1e-11)
out=dict(exact_response_at_zero=str(response),float_response_at_zero=float(response),coeff=[str(s.simplify(r)) for r in B],
 norm_change_integrated=float(np.mean(dotN)),energy_density_first_variation_max=float(max(abs(dotE))),eps=eps,energy_density_second_order_max=err)
Path('flat272.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
print(out)
