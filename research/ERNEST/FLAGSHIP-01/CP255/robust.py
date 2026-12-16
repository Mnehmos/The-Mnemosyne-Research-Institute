import explore as e
import numpy as np,json
from scipy.optimize import minimize
D=json.load(open('search.json'))
grid=np.r_[0,np.geomspace(1e-4,1e5,1900)]
xx=grid[:,None]**2; W=e.W
j0=1/(xx+W**2)**2; h0=W*j0
jp=-2/(xx+W**2)**3; hp=W*jp
def checks(c):
 h=h0@c; j=j0@c
 q=h*j+xx[:,0]*(h*(jp@c)-j*(hp@c))
 den=(h0@abs(c))*(j0@abs(c))
 return min(h*j/den),min(q/den),grid[np.argmin(q/den)]
best=[]
for z in D['constrained'][:45]:
 _,l,y,_,c,*_=z;c=np.array(c)
 for width in range(len(W)):
  for mu in [0,.001,-.001,.01,-.01,.03,-.03,.1,-.1,.3,-.3,1,-1,3,-3,10,-10]:
   d=c.copy();d[width]+=mu
   for scale in [100,1000,10000]:
    v=np.rint(d*scale)/scale
    H,Q,r=checks(v)
    if min(H,Q)<=0:continue
    eta=min(.985,y)
    a=v@e.integ(l,eta,70)@v/(v@e.E@v)
    if a<0:best.append((float(a),l,eta,H,Q,r,v.tolist(),scale))
best.sort()
print('strict:',len(best)); print(*best[:15],sep='\n')
json.dump(best,open('robust.json','w'),indent=2)
