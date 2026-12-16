"""Independent Fourier control: reality of the scalar phase is essential."""
from pathlib import Path
import numpy as np,json
n=2**14;x=np.arange(n)*(2*np.pi/n)-np.pi
g=np.maximum(0,1-(x/.9)**2)**4
k=np.fft.fftfreq(n)*n
rows=[]
for q in (0,4,16,64,256):
 r=g*np.cos(q*x);c=g*np.exp(1j*q*x)
 fr,fc=[abs(np.fft.fft(w))**2 for w in (r,c)]
 rho=lambda a:float(np.sum(a[k<0])/a.sum())
 R,C=rho(fr),rho(fc);dc=float(fr[0]/fr.sum())
 assert abs(R-(1-dc)/2)<1e-13
 rows.append(dict(carrier=q,real_negative_fraction=R,complex_negative_fraction=C,real_zero_fraction=dc))
assert rows[-1]['complex_negative_fraction']<1e-15 and rows[-1]['real_negative_fraction']>.499999
Path('flat271.json').write_text(json.dumps(rows,sort_keys=True,indent=2)+'\n')
print(rows)
