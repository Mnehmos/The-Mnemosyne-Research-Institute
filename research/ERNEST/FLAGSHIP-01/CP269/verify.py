"""Independent phase conventions, characteristic pin and saved-receipt checks."""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import cumulative_simpson

# With a_t=-g c, c_t=g a for spatially homogeneous modes, g=3/2,
# a0=1, c0=+i or -i, j=Im(conj(c) c') is exactly minus/+g.
t=np.linspace(0,.4,401);g=1.5
for s in (-1,1):
 a0=1;c0=s*1j
 a=a0*np.cos(g*t)-c0*np.sin(g*t)
 c=c0*np.cos(g*t)+a0*np.sin(g*t)
 e=c-c0
 direct=np.imag(c.conj()*g*a)
 assert np.allclose(direct,-s*g,rtol=0,atol=1e-14)
 assert np.max(abs(cumulative_simpson(g*a.real,x=t,initial=0)+1j*cumulative_simpson(g*a.imag,x=t,initial=0)-e))<2e-12
 assert np.max(abs(abs(c)**2+abs(a)**2-2))<2e-15
 assert np.max(abs(np.imag(c0.conjugate()*e)+cumulative_simpson(np.imag(e.conj()*g*a),x=t,initial=0)+s*g*t))<2e-12
 # Initial wedge length=2t, initial density=2, half the total=2t.
 assert np.max(abs(cumulative_simpson(abs(c)**2+abs(a)**2,x=t,initial=0)-2*t))<2e-15

root=Path(__file__).resolve().parent
for f,n in [('compact',5),('weak',6)]:
 rows=json.loads((root/(f+'.json')).read_text())
 assert len(rows)==n
 for i,row in enumerate(rows):
  h=row['health'];m=row['transport']
  cn=row['center_first_loss'] or row['center_t09'] or row['center_end']
  z=m.get('center_first_loss') or m.get('center_t09') or m['center_end']
  assert row['sampled_two_way']==0
  assert abs(z['actual']-cn['phase_gain'])<1e-13
  assert abs(z['mixing_only']+z['cross']-z['correction'])<1e-13
  assert abs(z['ibp']-z['correction'])<3e-8
  assert h['causal_flux_excess']<2e-7
  assert h['wedge_bound_excess']<2e-7
  assert h['wedge_correction_excess']<2e-7
  assert h['reconstruction_abs']<3e-6
  a=np.loadtxt(root/(f+'_'+str(i+1)+'.csv'),delimiter=',')
  assert np.isfinite(a).all() and a.shape[1]==28
  if f=='compact':
   assert z['actual']<z['free']<0
   assert z['free']+z['wedge_correction_bound']<0
 print(f,n,'runs verified')
print('Both exact sign controls and initial causal-wedge equality checked.')
