# Evaluate the calibration conditions of an lp2 solution on an extended domain.
import numpy as np, sys
args=sys.argv[1:8]; pmin,pmax,qmax=int(args[0]),int(args[1]),int(args[2])
Xc,Zc,N=float(sys.argv[8]),float(sys.argv[9]),int(sys.argv[10])
v=np.load("sol2_"+"_".join(args)+".npy")
B=[(p,q) for p in range(pmin,pmax+1) for q in range(qmax+1)]; nb=len(B); kap=v[-1]
al=v[:nb]; be=v[nb:2*nb]
def ev(c,x,z):
    s=np.sqrt(1-x); f=sum(ci*s**p*z**q for ci,(p,q) in zip(c,B))
    fx=sum(ci*(-p/2)*s**(p-2)*z**q for ci,(p,q) in zip(c,B))
    fz=sum(ci*s**p*q*z**(q-1) for ci,(p,q) in zip(c,B) if q>0)
    return f,fx,fz
x=1-np.linspace(1,np.sqrt(1-Xc),N)**2; z=np.linspace(-Zc,Zc,2*N+1); x,z=np.meshgrid(x,z,indexing='ij')
w=1-x; q=np.sqrt(w); az=abs(z)
fa,fax,faz=ev(al,x,z); fb,fbx,fbz=ev(be,x,z)
a1=-fa+fax*x+faz*z*(x+z)/(2*w); b1=1/(2*q)-fax+faz*(x+z)/(2*w); c1=-2*faz
a0=fbx*x+fbz*z*(x+z)/(2*w)-kap*z/(2*w); b0=-fbx+fbz*(x+z)/(2*w)-kap/(2*w); c0=-2*fbz
worst=[]
for (a,b,c,name) in ((a1,b1,c1,"g1"),(a1+a0,b1+b0,c1+c0,"g0+g1")):
    for sg in (1,-1):
        for arr,lab in ((b+sg*c,"rec"),(a+(b+sg*c)*az,"vert")):
            i=np.unravel_index(np.argmin(arr),arr.shape); worst.append((arr[i],name,lab,sg,x[i],z[i]))
worst.sort(); print("kappa",kap); [print(f"{m:+.3e} {n} {l} sg={s:+d} x={xx:.4f} z={zz:.3f}") for m,n,l,s,xx,zz in worst[:4]]
xt=np.linspace(0,Xc,2000); ft,_,_=ev(al,xt,0*xt); gt,_,_=ev(be,xt,0*xt); print("terminal min alpha",ft.min()," min alpha+beta",(ft+gt).min())
