import json
from fractions import Fraction as X
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq,minimize_scalar
from mix import projection_data,exact

def main():
    M=X(2);a=X(2,5);b=X(1);gap=b-a
    def P(a,b):
        return M*(1/((M+a)*(2*M+a-b))+1/((M+b)*(2*M+b-a))-1/((M+a)*(M+b)))
    aa,ab,bb=P(a,a),P(a,b),P(b,b)
    det=aa*bb-ab*ab
    assert det<0
    bound=np.sqrt(float(aa*bb))/float(ab)
    sigma=np.sqrt(-2*np.log(bound))/float(gap)
    T=brentq(lambda x: np.sinc(float(gap)*x/np.pi)-bound,0,np.pi/float(gap))
    assert bound>1/np.pi
    em=np.array([.2,.2,.8,.4])
    C=np.zeros((4,4));C[0,1]=C[0,2]=1;C-=C.T.copy()
    rows=np.array([[0.,0,0,1]])
    # N=1 enumeration in lexicographic increasing mode order.
    D=np.eye(4)[:,[1,2]]
    f,s,_,_=projection_data(em,C,float(M),rows,1)
    fv,sv,_,_=projection_data(em,C,float(M),rows,0)
    q=D.T@(f+s-(fv+sv)[0,0]*np.eye(4))@D
    assert np.max(abs(q-np.array([[aa,ab],[ab,bb]],float)))<1e-14
    vals=[]
    for k in [.012,.006,.003]:
      for cap in [2,4,6]:
        out=exact(em,C,float(M),rows,k,cap,D,[0,.2,.5,sigma,1.,3.],[[0.,1.,0,0],[0.,0,1.,0]],q=1)
        vals.append(dict(k=k,cap=cap,result=out,scaled_smallest=out['averages'][0]/k**2))
    g=eigh(q,eigvals_only=True)
    x=vals[-1]['scaled_smallest']
    assert abs(x-g[0])<1e-5
    lower=lambda t: 0.5*(float(aa+bb)-np.hypot(float(aa-bb),2*float(ab)*np.sinc(float(gap)*t/np.pi)))
    best=minimize_scalar(lambda t:2*t*lower(t),bounds=(0,T),method="bounded",options={"xatol":1e-13})
    ans=dict(opt_box_halfwidth=float(best.x),opt_box_integrated_scaled=float(best.fun),matrix=[str(aa),str(ab),str(bb)],determinant=str(det),min_leading=float(g[0]),max_leading=float(g[1]),
             gaussian_std_cross=float(sigma),uniform_halfwidth_cross=float(T),characteristic_gap=float(gap),
             box_no_reentry_bound=float(bound),exact=vals)
    return ans
if __name__=='__main__':print(json.dumps(main(),indent=2))
