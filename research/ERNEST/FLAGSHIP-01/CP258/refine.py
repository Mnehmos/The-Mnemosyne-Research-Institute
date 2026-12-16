"""Perturbative coefficient and prep-resolution controls on the independent diamond solver."""
from diamond import *
from scipy.integrate import quad
from scipy.optimize import brentq
def flatI(l,tt):
 return quad(lambda t:(l-t)*sum(flat_stress(x,l-t)[-2] for x in exact(l-t,t)),0.,tt,epsabs=1e-12,epsrel=1e-11)[0]
def root(hfile,he):
 a=np.load(hfile)
 def y(t):return float(CubicSpline(a[:,0],a[:,2])(t))
 t=brentq(y,2.0,2.1,xtol=1e-13)
 return t
if __name__=='__main__':
 # The central ray's t=1.9/2.1 linear coefficients are CP257's exact-sign values.
 out=[]
 seeds=[(.003125,.026,.025,'spectral',30,.01,'implicit'),
        (.003125,.026,.025,'spectral',30,.01,'explicit2'),
        (.003125,.026,.025,'spectral',42,.02,'implicit'),
        (.003125,.039,0.,'unprojected',30,.02,'implicit'),
        (.003125,.052,0.,'unprojected',30,.02,'implicit'),
        (.0015625,.013,0.,'unprojected',30,.02,'implicit')]
 for h,a,b,mode,L,dx,method in seeds:
  cfg=cp_state(a,b,mode,L,dx)
  v,z=calc(h,a,b,cfg,mode,use=method)
  v['root_t_bracket_2_to_2p1']=float(brentq(CubicSpline(z[:,0],z[:,2]),2.,2.1))
  v['normalized_metric_19']=v['incoming_du19'][2]/(G*a*a)
  v['normalized_metric_21']=v['incoming_du21'][2]/(G*a*a)
  print(v,flush=True);np.save('refine_'+str(len(out))+'.npy',z);out.append(v)
  Path('refine.json').write_text(json.dumps(out,indent=2)+'\n')
