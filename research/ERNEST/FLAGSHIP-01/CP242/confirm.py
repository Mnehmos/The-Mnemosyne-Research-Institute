from screen import *
from prior233 import rhs
def go():
 sides,k,L,aux,info=make()
 _,c,g,C,_=min((s for s in sides if s[3]),key=lambda s:s[3][0]['F'])
 s0=C[0]['s'];x,w,A,B=aux
 U,e,Vh=svd(block(x,w,k,A,B,g.sol(x)[0]),full_matrices=False,check_finite=False)
 mask=e<=36;u,v=U[:,mask],Vh.T[:,mask];W=np.sqrt(E/(2*M*e[mask]))
 A,_=args_at(s0,.12,g,k,L,u,v,W);_,q=best(A)
 seed=np.r_[u@(W*q),v@(W*q)]
 p,h,_=positive_fixed(seed,g,k,L,aux,E)
 ex=compact(p,h,k,L)[0]; row=json.load(open('local_result.json'))[0]['phase_peak']; s1=ex['s']+row['offset']
 out=[]
 for dx in (.0025,.00125,.000625):
  s=s1+np.arange(-16,17)*dx; R,V=h.sol(s);a,b,*_=derv(k,L,p,s)
  Z=np.zeros((8,len(s)),complex)
  Z[0]=R;Z[4:]=[a,b,a.conj(),b.conj()]
  d,vals=rhs(Z,dx,0.,True)
  dd=d[2,16].real;rr=vals[7][16]
  pred=np.array([dd-rr,dd+rr])
  theory=np.array([row['cross_derivative'],row['own_derivative']])
  out.append(dict(dx=dx,numerical=pred.tolist(),theory=theory.tolist(),absdiff=float(np.max(abs(pred-theory)))))
 assert out[-1]['absdiff']<3e-6 and out[-1]['numerical'][0]>0>out[-1]['numerical'][1]
 Path('confirm_result.json').write_text(json.dumps(out,indent=2)+'\n')
 print(out)
if __name__=='__main__':go()
