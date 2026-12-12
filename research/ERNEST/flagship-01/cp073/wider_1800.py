import json,numpy as np
from interior import problem
from inherited import optimize,dual
R=1800. 
o=(1,2,4,8,12,16,24,32,48,64,96,136,160);i=(32,64,128)
b=problem(R,4.,2.,0.,o,i,4096,12,True)
g=optimize(b)
d=problem(R,4.,2.,0.,o,i,4872,16,True)
print(json.dumps(dict(R=R,pure=True,out=o,inside=i,sampled_bound=g["upper"],cross_evaluated_bound=R*dual(d,np.array(g["y"]),False),y=g["y"])),flush=True)
