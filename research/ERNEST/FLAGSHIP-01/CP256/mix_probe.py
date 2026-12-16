from mixtures import *
import warnings
warnings.filterwarnings('ignore')
rr=[]
for l,y in [(5.,.38),(3.,.4),(8.,.4),(9.,.4)]:
 for m in [.004,.01,.02,.04]:
  a=build(l,y,1.5,m,8)
  print({k:v for k,v in a.items() if k!='c_by_column'},flush=True);rr.append(a)
  json.dump(rr,open('mix_probe.json','w'),indent=2)
