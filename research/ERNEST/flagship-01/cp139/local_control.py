"""Independent local smooth classical Dirac data for the two Ward equations."""
import json
import numpy as np
from ward import ward,R,Z,SX,AR
from model import SmoothModel
def diff(fun,h):return (fun(-2*h)-8*fun(-h)+8*fun(h)-fun(2*h))/(12*h)
def initial(r):
    x=r-R
    return np.array([np.exp(-((x-.3)/.55)**2+.7j*x)*(1+.3j+.12j*x),
                     np.exp(-((x+.2)/.8)**2-.6j*x)*(.4+.52j+.11*x)])
def run():
    sm=SmoothModel()
    rows=[]
    for k in [1,16,-16,40]:
        for h in [.008,.004,.002]:
            def udot(r):
                u=initial(r);ur=diff(lambda x:initial(r+x),h/2)
                U,W,Ur,lr=sm.fields(0,r,1);Wr=-W*lr
                return -(U*ur+W*(AR@ur))-.5*(Ur*u+Wr*(AR@u))+1j*k/r*(SX@u)
            def spin(t,r):
                return initial(r)+t*udot(r)
            def stress(t,r):
                W=sm.fields(t,r,1)[1]
                F=np.sqrt(W)/r*spin(t,r)
                D=W*np.sqrt(W)/r*diff(lambda x:spin(t,r+x),h/2)
                Ag=-k/r*(SX@F);E=Z@D+Ag
                return R**2*np.array([np.vdot(F,E).real,np.vdot(F,Z@D).real,
                       .5*np.vdot(F,Ag).real,.5*np.vdot(F,-1j*D+AR@E).real])
            v=stress(0,R);dt=diff(lambda t:stress(t,R),h);dr=diff(lambda x:stress(0,R+x),h)
            res=ward(sm,v,dt,dr,h)
            rows.append(dict(k=k,h=h,value=v.tolist(),trace=float(-v[0]+v[1]+2*v[2]),
                             ward=res.tolist(),norm=float(np.linalg.norm(res))))
        a,b,c=rows[-3:]
        assert c['norm']<2e-6 and c['norm']<b['norm']<a['norm'],rows[-3:]
    open('local_control.json','w').write(json.dumps(rows,indent=2)+'\n')
    print([(r['k'],r['h'],r['norm']) for r in rows])
if __name__=='__main__':run()
