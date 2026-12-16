from method import *
from cp236 import derv,bq,comp
from scipy.special import spherical_jn
from math import sqrt
def main():
 z,k,L,aux,meta=make()
 _,p,g,C,info=min((q for q in z if q[3]),key=lambda q:q[3][0]['F']);c=C[0]['s']
 s,wt,A,B=aux
 R=g.sol(s)[0]
 U,e,Vh=svd(block(s,wt,k,A,B,R),full_matrices=False,check_finite=False)
 V=Vh.T; a,b=np.split(p,2);a=A@a;b=B@b
 t=(U.T@p[:len(k)]+Vh@p[len(k):])/2
 exp=lambda y:float(np.dot(y,abs(t)**2)/np.vdot(t,t).real)
 m=exp(e);v=exp((e-m)**2);E=2*M*float(np.dot(e,abs(t)**2))
 # Recompute derivative without numerical differences or borrowing from bandwidth.py.
 _,_,Ap,Bp=basis(s,k,L,True)
 defect=(np.linalg.norm(np.sqrt(wt)*(Bp@p[len(k):]+b/R-A@(U@(e*t))))**2+
         np.linalg.norm(np.sqrt(wt)*(-Ap@p[:len(k)]+a/R-B@(V@(e*t))))**2)**.5
 L2=np.sqrt(np.dot(wt,abs(a)**2+abs(b)**2));eps=defect/L2
 assert abs(L2**2-2*np.vdot(t,t).real)<1.e-10
 rows=[]
 for width in (.12,.24,.48):
  x,w=quad(c,width,150);r,up=g.sol(x)
  mass_integral=width*float(w@(r*(1-up*up)/(2*G)))
  Rmin=float(g.sol(c-width/2)[0]);h=1/(2*Rmin)
  max_mass=E/(2*m)*(sqrt(v)+eps)**2/((sqrt(v)+eps)**2+(m-h)**2)
  eta=2*m*mass_integral/E;need=eta*(m-h)**2/(1-eta) if eta<1 else None
  rows.append(dict(width=width,h=h,mass_integral=mass_integral,limit=max_mass,eta=eta,needed_variance_exact_basis=need,excluded_by_resource=bool(max_mass<mass_integral)))
 print('RESOURCE',m,v,eps,rows,flush=True)
 Path('resource.json').write_text(json.dumps(dict(omega=m,variance=v,defect_eps=eps,E=E,rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
