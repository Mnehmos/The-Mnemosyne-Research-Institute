from tail import *
from scipy.optimize import brentq
if __name__=='__main__':
 a,k,L,aux,_=make();_,p,g,C,info=min((q for q in a if q[3]),key=lambda z:z[3][0]['F']);center=C[0]['s'];s,w,k,A,B,_=setup(L,72.)
 U,e,Vh=svd(block(s,w,k,A,B,g.sol(s)[0]),full_matrices=False,lapack_driver='gesdd',check_finite=False)
 V=Vh.T;xx,wt=leggauss(100)
 def val(d,s0):return cert(g,k,L,s0+d*xx,wt,s0,d,e,U,V,36.)
 out={}
 for delta in (-.12,0,.12):
  c=center+delta
  fn=lambda d:val(d,c)['full']-1
  bn=lambda d:val(d,c)['low_plus_tail_bound']-1
  rr=brentq(fn,.10,.30,xtol=1e-8) if fn(.10)*fn(.30)<0 else None
  rq=brentq(bn,.10,.30,xtol=1e-8) if bn(.10)*bn(.30)<0 else None
  tab=[dict(half=half,**val(half,c)) for half in (.12,.18,.24,.30)]
  out[str(delta)]=dict(full_width_cross=2*rr if rr is not None else None,conservative_width_cross=2*rq if rq is not None else None,profile=tab)
 Path('width_result.json').write_text(json.dumps(out,indent=2)+'\n')
 print({k:(v['full_width_cross'],v['conservative_width_cross']) for k,v in out.items()},flush=True)
