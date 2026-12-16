"""Independent quadrature controls in original (r,t), not used as proofs."""
import json,sys,numpy as np
from scipy.integrate import quad
sys.path.insert(0,'cp259')
from mass import W
from prior import model
w=np.array(W,float)
a=json.load(open('lower.json'))
O=[]
for z in json.load(open('witness_inputs.json')):
 L=float(z['ell']);Y={'3':.3,'5':.38}[z['ell']]
 X=np.array(z['coeffs'],float);X=X.T@X
 def dens(r,t):return float(np.sum(X*model.tensor(r,t,w)[0]))
 def q(y):return float(np.sum(X*model.beam(L,y,w)))
 I=quad(lambda u:L*L*(1-u)*q(u),0,Y,epsabs=1e-11,epsrel=1e-10,limit=250)[0]
 r=np.array([0.24,.9,1.4,4.,8.2,13.6,30.])
 ms=[quad(lambda a:a*a*dens(a,0),0,R,epsabs=1e-10,epsrel=1e-10)[0]*2/R for R in r]
 C=next(o for o in a if o['ell']==z['ell'])
 err=abs(I-C['I_interval'][0]);assert err<1e-10 and max(ms)<C['compactness_proxy']['mesh_max']
 M=quad(lambda a:a*a*dens(a,0),0,np.inf,epsabs=1e-9,epsrel=1e-9)[0]*2
 E=16*np.pi**2*np.sum(model.energy(w)*X)
 assert abs(2*np.pi*M-E)<1e-7
 O.append(dict(ell=z['ell'],I=I,error=err,real_mass_sample=ms,radii=r.tolist(),tail_energy_abs_residual=abs(2*np.pi*M-E)))
json.dump(O,open('numerical.json','w'),sort_keys=True,indent=2)
print(O)
