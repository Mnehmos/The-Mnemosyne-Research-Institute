from screen import *
from scipy.linalg import svdvals
def cert(G0,k,L,pts,wt,center,d,energies,U,V,edge):
 R,P=G0.sol(pts)
 mass=R*(1-P*P)/(2*G)
 dense=center+np.linspace(-d,d,4001);RR,VV=G0.sol(dense)
 mass_min=float(np.min(RR*(1-VV*VV)/(2*G)))
 def op(sel):
  A,B=basis(pts,k,L)
  u=(A@U[:,sel]);v=(B@V[:,sel])
  W=np.sqrt((wt/2)*(8*np.pi)/mass)
  q=np.sqrt(E/(2*M*energies[sel]))
  return np.r_[W[:,None]*u*q[None,:],W[:,None]*v*q[None,:]]
 sel=energies<=edge
 T=op(sel);fe=op(np.ones(len(sel),dtype=bool))
 s1=float(svdvals(T,check_finite=False)[0]**2)
 s2=float(svdvals(fe,check_finite=False)[0]**2)
 if np.any(~sel):
  tail_eq=float(svdvals(op(~sel),check_finite=False)[0]**2)
 else:tail_eq=0.
 analytic=E/(2*edge*(2*d)*mass_min)
 assert s2<=s1+tail_eq+5e-12 and tail_eq<=analytic+1e-10
 return dict(edge=edge,low_count=int(np.count_nonzero(sel)),mass_min=mass_min,low=s1,actual_high=tail_eq,tail_bound=analytic,low_plus_tail_bound=s1+analytic,full=s2)
if __name__=='__main__':
 z,k,L,aux,_=make();p,x,g,cs,m=min((q for q in z if q[3]),key=lambda v:v[3][0]['F'])
 center=cs[0]['s'];rows=[]
 for kh in (36.,48.,60.,72.,96.):
  s,w,k,A,B,_=setup(L,kh)
  U,e,Vh=svd(block(s,w,k,A,B,g.sol(s)[0]),full_matrices=False,lapack_driver='gesdd',check_finite=False)
  q=[]
  for d in (.12,.24):
   for order in (80,160):
    t,wt=leggauss(order)
    q.append(dict(radius=d,quad=order,**cert(g,k,L,center+d*t,wt,center,d,e,U,Vh.T,36.)))
  print(kh,len(k),q,flush=True);rows.append(dict(kmax=kh,modes=len(k),rows=q))
  Path('tail_result.json').write_text(json.dumps(rows,indent=2)+'\n')
