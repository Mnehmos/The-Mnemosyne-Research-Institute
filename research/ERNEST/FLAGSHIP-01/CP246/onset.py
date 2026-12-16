"""Check exact Taylor coefficient on both null directions at early time near shell peak."""
from init import *
from scipy.interpolate import CubicSpline
def check():
    out=[]
    for dx in [.02,.01,.005]:
      x=np.linspace(.1,3.7,round(3.6/dx)+1); x0=1.52
      i=int(round((x0-x[0])/dx))
      assert abs(x[i]-x0)<1e-14
      for co in [True,False]:
        g=g0 if co else 0.
        P,_=initial(x,.65,.6,co); R,_=initial(x,.65,-.6,co)
        c=P[4:].reshape(2,2,-1);n,delta,M,J,Q,Zd,_,_=bloch(c)
        q0=(-8*g*M*Zd/P[0].real**2)[i]
        pred=float(16*np.pi*G*q0/P[0,i].real**2)
        for T in [.005,.0025,.00125,.000625]:
            B=P.copy();C=R.copy()
            for _ in range(8):B=step(B,T/8,dx,g);C=step(C,T/8,dx,g)
            row=dict(dx=dx,T=T,on=co,taylor_predicted=pred)
            for sg,l in [(1,'out'),(-1,'in')]:
                def U(b):return np.exp(-2*b[1].real)*(b[2].real+sg*diff(b,dx)[0][0].real)
                du=U(B)-U(C)
                val=float(CubicSpline(x,du)(x0+sg*T))
                row[l+'_difference']=val
                row[l+'_second_derivative']=2*val/(T*T)
            out.append(row)
    z=out[-5];assert z['on'] and min(z['in_second_derivative'],z['out_second_derivative'])>.95*z['taylor_predicted']
    assert max(abs(v['in_difference']) for v in out if not v['on'])<1e-11
    Path('onset_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(z)
if __name__=='__main__':check()
