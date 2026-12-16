"""Exact late-prefix sign checks independent of DEC, compactness and solver."""
from certify import I,pos
from fractions import Fraction as F
import json
O=[]
for l in ['1','2','3','4','5','6','8','11','16','24','40']:
 for y in ['.45','.50','.56','.65','.75','.85','1']:
    try:
       p,d=pos(I(F(l),F(y)))
       O.append(dict(ell=l,y=y,min_pivot=float(p),matrix_interval_radius=float(d)))
    except AssertionError:
       O.append(dict(ell=l,y=y,not_certified=True))
json.dump(O,open('late.json','w'),sort_keys=True,indent=2)
for l in sorted(set(r['ell']for r in O),key=int):
 print(l,[r['y']for r in O if r['ell']==l and 'min_pivot'in r])
