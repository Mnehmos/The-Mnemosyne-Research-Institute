# Validate an lp4 solution off-sample: dense/extended (s,x,z) grid, recession + vertex conditions, terminal.
import numpy as np, sys
args=sys.argv[1:10]; lams=[float(t) for t in args[0].split(",")]; P=list(range(int(args[1]),int(args[2])+1))
Xc,Zc,Sc=float(sys.argv[10]),float(sys.argv[11]),float(sys.argv[12])
v=np.load("sol4_"+"_".join(args).replace(",","c")+".npy"); per=len(P)+1; kap=v[-1]
x=1-np.linspace(1,np.sqrt(1-Xc),300)**2; z=np.concatenate([-np.geomspace(1e-4,Zc,200),[0],np.geomspace(1e-4,Zc,200)])
X,Zg=np.meshgrid(x,z,indexing='ij'); w=1-X; q=np.sqrt(w); az=abs(Zg)
def parts(s):
    a=-Zg*kap/(2*w); b=-kap/(2*w)+np.exp(s)/(2*q); c=0*X
    for k,l in enumerate(lams):
        co=v[k*per:(k+1)*per]; el=np.exp(l*s)
        f=sum(ci*q**p for ci,p in zip(co[:-1],P))+co[-1]*Zg/q
        fx=sum(ci*(-p/2)*q**(p-2) for ci,p in zip(co[:-1],P))+co[-1]*Zg/(2*q**3)
        fz=co[-1]/q
        a+=el*(-l*f+fx*X+fz*Zg*(X+Zg)/(2*w)); b+=el*(-fx+fz*(X+Zg)/(2*w)); c+=el*(-2*fz)
    return a,b,c
worst=(1e9,)
for s in np.linspace(0,Sc,400):
    a,b,c=parts(s)
    for sg in (1,-1):
        for arr,lab in ((b+sg*c,"rec"),(a+(b+sg*c)*az,"vert")):
            i=np.unravel_index(np.argmin(arr),arr.shape)
            if arr[i]<worst[0]: worst=(arr[i],lab,sg,s,X[i],Zg[i])
print("kappa",kap,"worst",worst)
tm=1e9
for s in np.linspace(0,Sc,2000):
    xt=np.linspace(0,Xc,2000); qt=np.sqrt(1-xt)
    t=sum(np.exp(l*s)*sum(ci*qt**p for ci,p in zip(v[k*per:(k+1)*per-1],P)) for k,l in enumerate(lams)); tm=min(tm,t.min())
print("terminal min",tm)
