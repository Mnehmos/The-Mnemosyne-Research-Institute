"""Conservative Euler/constraints in flat PG; c=4 pi G=1."""
import argparse,ctypes as c,json,subprocess
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from evolve import primitive
from sphere import EOS,state,minmod
ROOT=Path(__file__).resolve().parent
def build():
    so=ROOT/'metric.so'
    if not so.exists() or so.stat().st_mtime<(ROOT/'metric.c').stat().st_mtime:
        subprocess.run(['cc','-O3','-fPIC','-shared',str(ROOT/'metric.c'),'-o',str(so)],check=True)
    f=c.CDLL(str(so)).pg
    ar=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
    f.argtypes=[c.c_int]+[ar]*11; f.restype=c.c_int
    return f

def profile(A,L):
    def m(b):return A*b**3/(1+(b/L)**4)**.75
    def mp(b):return 3*A*b*b/(1+(b/L)**4)**1.75
    def ts(b):return 2/(3*np.sqrt(2*A))*(1+(b/L)**4)**.375
    def exact(t,r):
        lo=r.copy().astype(float);hi=r*(1-t/ts(0))**(-2/3)+1e-15
        for j in range(47):
            a=(lo+hi)*.5; h=1-t/ts(a); R=a*h**(2/3)
            lo=np.where(R<r,a,lo); hi=np.where(R>=r,a,hi)
        a=(lo+hi)/2; h=1-t/ts(a)
        S=(a/L)**4
        tha=1.5*S/(1+S)*t/ts(a)
        R_a=h**(2/3)+(2/3)*h**(-1/3)*tha
        density=3*A/(1+S)**1.75/(h**(4/3)*R_a)
        z=np.sqrt(2*m(a)/np.maximum(r,1e-300))
        return a,m(a),density,z
    tr=lambda a:ts(a)-(4/3)*m(a)
    sol=minimize_scalar(tr,bounds=(.000001,4*L),method='bounded')
    return m,mp,ts,exact,(float(sol.fun),float(sol.x),float(2*m(sol.x)))

def run(N,R,T,kind,tag,A,L,cfl=.22,order=2,outer='copy',late=None,late_r=.62):
    M,Mp,Ts,X0,ah=profile(A,L)
    rf=np.linspace(0,R,N+1); r=.5*(rf[:-1]+rf[1:]); dx=R/N
    wt=np.diff(rf**3)/3.; wcen=(r**3-rf[:-1]**3)/3
    ep=np.diff(M(rf))/wt; eos=EOS(tag,.05) if kind!='dust' else None
    if kind=='dust':
        n=ep;p=0*r; y=p
    elif kind=='flrw':
        nc=eos.n(.018); Y=.00018/nc**(4/3)
        ep=np.full(N,eos.rho(nc)+3*Y*nc**(4/3))
        n=np.full(N,nc); y=np.full(N,Y*nc**(4/3))
        bg=solve_ivp(lambda t,l:3*np.sqrt(2*(eos.rho(np.exp(l))+3*Y*np.exp(4*l/3))/3),
                     (0,T),[np.log(nc)],rtol=5e-13,atol=5e-15,dense_output=True)
        def hom(t):
            n=np.exp(bg.sol(min(T,t))[0]);return n,Y*n**(4/3),eos.rho(n)+3*Y*n**(4/3)
    elif kind=='tov':
        nc=eos.n(.18); Y=.002/nc**(4/3); e=1e-7
        def profileR(r,x):
            n,m=x;rc=eos.rho(n);Yp=Y*n**(4/3);P=eos.p(rc)+Yp;D=rc+3*Yp
            C=(eos.c2(rc)*(rc+eos.p(rc))+4*Yp/3)/(rc+eos.p(rc)+4*Yp)
            return [-n*(m/r**2+r*P)/(C*(1-2*m/r)),r*r*D]
        sb=solve_ivp(profileR,(e,R+dx),[nc,.186*e**3/3],rtol=8e-13,atol=8e-15,dense_output=True)
        assert sb.success
        def equilibrium(x):
            n,m=sb.sol(x);return n,Y*n**(4/3),np.sqrt(2*m/x),m
        n,y,v,m=equilibrium(r)
    else:
        # Nonzero warmth without changing the PG initial total density.
        y=.002*ep;rp=ep-3*y
        lo=.97*rp.min();hi=1.03*rp.max()
        iv=solve_ivp(lambda s,y:[np.exp(s)/(np.exp(s)+eos.p(np.exp(s)))],
                     np.log([lo,hi]),[np.log(eos.n(lo))],rtol=4e-13,atol=4e-15,dense_output=True)
        n=np.exp(iv.sol(np.log(rp))[0])
    lib=build()
    U=np.array(state(eos,n,y,v)[:3]) if kind=='tov' else np.array([n,0*r,ep])
    maxC=[0.]
    def geo(U):
        D,S,E=U
        m=np.zeros(N+1); z=np.zeros(N); zf=np.zeros(N+1); af=zf.copy();ac=z.copy()
        flag=lib(N,rf,r,wt,wcen,E,S,m,z,zf,af,ac)
        if flag:raise RuntimeError("nonpositive mass branch cell "+str(flag-1))
        return m,z,zf,af,ac
    def fields(U):
        D,S,E=U
        m,z,zf,af,ac=geo(U)
        if kind=='dust':p,v,C,n,d,y=0*r,0*r,0*r,D,E,0*r
        else:p,v,C,n,d,y=primitive(eos,U)
        return m,z,zf,af,ac,p,v,C,n,d,y
    def sides(z):
        if kind=='dust':
            D=np.asarray(z[0]);v=np.zeros_like(D);p=v;S=v;E=D;C=v
        else:
            n,y,v=z;D,S,E,p,C=state(eos,n,y,v)
        return np.array([D,S,E]),np.array([D*v,S*v+p,S]),(v-C)/(1-v*C),(v+C)/(1+v*C)
    def rhs(U,t,dt):
        D,S,E=U
        m,z,zf,af,ac,p,v,C,n,d,y=fields(U)
        maxC[0]=max(maxC[0],float(np.max(af*(1+zf))*dt/dx))
        if min(n)<=0 or min(y/d)<-1.e-7:
            raise RuntimeError("EOS recovery failed: t="+str(t)+" min(y/d)="+str(min(y/d)))
        z0=np.array([n,y,v]);ext=z0[:,-1]
        if kind=='dust' and outer=='exact':
            ext=np.array([X0(t,np.array([R+.5*dx]))[2][0],0.,0.])
        if kind=="tov":ext=np.array(equilibrium(R+.5*dx)[:3])
        if kind=="flrw":ext=np.array([*hom(t)[:2],0.])
        B=np.column_stack((z0[:,0]*[1,1,-1],z0,ext))
        g=np.diff(B,axis=1); Q=minmod(2*g[:,:-1],.5*(g[:,:-1]+g[:,1:]),2*g[:,1:]) if order==2 else np.zeros_like(z0)
        Q=np.column_stack((Q[:,0]*[-1,-1,1],Q,np.zeros(3)))
        UL,FL,l1,r1=sides(B[:,:-1]+Q[:,:-1]/2);UR,FR,l2,r2=sides(B[:,1:]-Q[:,1:]/2)
        FL-=zf*UL; FR-=zf*UR; l=np.minimum(np.minimum(l1,l2)-zf,0); h=np.maximum(np.maximum(r1,r2)-zf,0)
        h[0]=max(h[0],1.e-30)
        F=(h*FL-l*FR+l*h*(UR-UL))/(h-l)
        J=rf**2*af*F
        raw=-np.diff(J,axis=1)/wt
        P=S*v+p
        raw[1]+=ac*(p*np.diff(rf**2)/wt-S*z/(2*r))
        raw[2]+=ac*(r*d*p/z+z*(4*p-P)/(2*r))
        # Independent outer mass flux from continuum identity, midpoint states.
        Sm=S[-1]; Em=E[-1]; Pm=P[-1]; zz=zf[-1]; aa=af[-1]
        mflux=aa*R*R*(zz*(Em+Pm)-(1+zz*zz)*Sm)
        s_out=np.sqrt(max(0.,y[-1]/n[-1]**(4/3)))
        if kind=='dust':
            # m_t=-D F at exact numerical shared outer face when v=0.
            mflux=-J[2,-1]
        return raw,np.array([-J[0,-1],mflux,-J[0,-1]*s_out,-J[2,-1]+zf[-1]*J[1,-1]])
    def h0(y):
        return np.polyfit(r[:7]**2,y[:7],2)[-1]
    def summ(U,t):
        m,z,zf,af,ac,p,v,C,n,d,y=fields(U)
        i=int(np.argmax(zf));g0=h0((v-z)/r)
        Q=dict(t=t,peakC=zf[i]**2,rpeak=rf[i],H=g0,centre=h0(d),
               afout=af[-1],m=m[-1],theta_out_centre=float(1-z[0]),qheat=float(np.max(y/d)),
               minheat=float(np.min(y/d)),S_b=wt@(U[0]*np.sqrt(np.maximum(y/n**(4/3),0))))
        if kind=='dust':
            aa,mm,dd,zz=X0(t,rf); slopes=rf>0
            Q.update(max_mass_err=float(max(abs(m-mm))),
                     weighted_l1=float(wt@abs(U[2]-np.diff(mm)/wt)),rho_exact=3*A/(1-t/Ts(0))**2,
                     max_C_error=float(max(abs(zf[slopes]**2-2*mm[slopes]/rf[slopes]))))
        if kind=="flrw":Q.update(rho_exact=hom(t)[2],exact_H=-np.sqrt(2*hom(t)[2]/3),max_hom_error=float(max(abs(d-hom(t)[2]))))
        if kind=='tov': Q.update(rest_velocity_err=float(max(abs(v-z))),max_mass_err=float(max(abs(m[1:]-sb.sol(rf[1:])[1]))))
        ix=np.flatnonzero(zf>=1.)
        if len(ix):
            low,hi=int(ix[0]),int(ix[-1])
            bind=lambda n,n2:float(rf[n]+(rf[n2]-rf[n])*(1-zf[n])/(zf[n2]-zf[n]))
            Q.update(inner=bind(low-1,low),outer=bind(hi,hi+1) if hi<N else R)
        return Q
    # Four rays, early +/- and fixed late +/-; continued until each's admissible radial stop.
    lat=.89 if T>.90 else .7*T
    if kind=='dust':lat=max(ah[0]+.01,lat) if T>ah[0]+.02 else .7*T
    if late is not None:lat=late
    raT=np.array([0.,0.,lat,lat])
    rays=np.array([1.10,1.6,late_r,1.2]); init=rays.copy()
    signs=np.array([1.,-1.,1.,-1.]); le=np.zeros(4); acc=np.zeros(4); Yi=np.full(4,np.nan)
    err=np.full(4,np.nan); endtime=np.full(4,np.nan); Ylast=np.full(4,np.nan)
    ztripped=np.zeros(4,dtype=bool); raycross=[None]*4
    mfmon=[]; hist=[summ(U,0.)]; bud=np.zeros(4); startb=wt@U[0]; t=0.; nex=0.; nextm=0.;i=0
    stop_reason=None
    for j in range(200000):
        if t>=T-1e-14:break
        m,z,zf,af,ac=geo(U)
        dt=min(T-t,cfl*dx/max(af*(1+zf)))
        if t<lat<t+dt:dt=lat-t
        try:
            k1,B1=rhs(U,t,dt); U1=U+dt*k1
            k2,B2=rhs(U1,t+dt,dt); U2=.75*U+.25*(U1+dt*k2)
            k3,B3=rhs(U2,t+.5*dt,dt); V=(U+2*(U2+dt*k3))/3
        except RuntimeError as ex:
            stop_reason=str(ex);break
        bud+=dt*(B1+B2+4*B3)/6
        if np.any((t>=raT-1e-13)&(~ztripped)):
            def ray_rhs(U,rp,e):
                m,z,zf,af,ac,p,v,C,n,d,y=fields(U)
                P=U[1]*v+p
                ip=lambda Z:np.interp(rp,r,Z)
                aa=np.interp(rp,rf,af);zz=np.interp(rp,rf,zf)
                Kr=r*U[2]/z-z/(2*r)
                al=r*U[1]/z
                rr=aa*(signs-zz);ee=aa*(ip(Kr)-signs*ip(al))
                ff=-aa*np.exp(e)*rp*ip((d+p)/(1-v*v))*(1-signs*ip(v))**2
                yy=np.exp(e)*(signs-zz)
                return rr,ee,ff,yy
            ok=(t>=raT-1e-13)&(~ztripped)
            r1,e1,f1,Y0=ray_rhs(U,rays,le)
            Yi=np.where(ok&np.isnan(Yi),Y0,Yi)
            rayold=rays.copy()
            rp1=rays+dt*r1;epp1=le+dt*e1
            r2,e2,f2,_=ray_rhs(U1,rp1,epp1)
            rp2=.75*rays+.25*(rp1+dt*r2);epp2=.75*le+.25*(epp1+dt*e2)
            r3,e3,f3,_=ray_rhs(U2,rp2,epp2)
            rays+=ok*dt*(r1+r2+4*r3)/6;le+=ok*dt*(e1+e2+4*e3)/6;acc+=ok*dt*(f1+f2+4*f3)/6
            yy=ray_rhs(V,rays,le)[3]
            for k in range(4):
                if ok[k] and Y0[k]>0>=yy[k] and raycross[k] is None:
                    frac=Y0[k]/(Y0[k]-yy[k]);raycross[k]=[float(t+frac*dt),float(rayold[k]+frac*(rays[k]-rayold[k]))]
            err=np.where(ok,yy-Yi-acc,err); endtime=np.where(ok,t+dt,endtime); Ylast=np.where(ok,yy,Ylast)
            ztripped|=ok&((rays<.09)|(rays>R-2*dx))
        if t>=nextm and t+.5*dt<T:
            nextm=t+T/20
            mf=geo(V)[0];D,S,E=U;P=fields(U)[5]+S*fields(U)[6]
            mf_mid=(mf[:-1]+mf[1:])/2
            m0_mid=(m[:-1]+m[1:])/2
            fd=(mf_mid-m0_mid)/dt;ff=ac*r*r*(z*(E+P)-(1+z*z)*S)
            mfmon.append(float(max(abs(fd[4:-12]-ff[4:-12]))))
        U=V;t+=dt;i+=1
        if t>=nex or t>=T-1e-14:
            hist.append(summ(U,t));nex=t+T/200
    if t>hist[-1]['t']+1e-13:hist.append(summ(U,t))
    end=hist[-1];turn=None;trapped=None
    for a,b in zip(hist[:-1],hist[1:]):
        if a['peakC']<1<=b['peakC'] and trapped is None:
            trapped=a['t']+(b['t']-a['t'])*(1-a['peakC'])/(b['peakC']-a['peakC'])
        if a['H']<0<=b['H'] and turn is None:
            turn=a['t']+(b['t']-a['t'])*(-a['H'])/(b['H']-a['H'])
    outExact=[]
    if kind=='dust':
        for k in range(4):
            if not np.isfinite(endtime[k]):
                outExact.append(None)
                continue
            def ref(t,Z):
                rp,le=Z
                a,mm,dd,zz=X0(t,np.array([rp]))
                zz=float(zz[0]);dd=float(dd[0])
                return [signs[k]-zz,rp*dd/zz-zz/(2*rp)]
            sol=solve_ivp(ref,(raT[k],endtime[k]),[init[k],0.],rtol=2e-10,atol=5e-12)
            re,ee=sol.y[:,-1]
            outExact.append([float(re),float(ee)])
    clean=lambda ar:[float(x) if np.isfinite(x) else None for x in ar]
    return dict(N=N,R=R,T=T,A=A,L=L,kind=kind,tag=tag,order=order,outer=outer,
        nstep=i,cflmax=maxC[0],stop=stop_reason,end=end,turn=turn,first_trapped=trapped,exact_AH=ah if kind=='dust' else None,
        baryon_error=float(wt@U[0]-startb-bud[0]),outer_mass_error=float(end["m"]-hist[0]["m"]-bud[1]),numerical_mass_consistency=float(end["m"]-hist[0]["m"]-bud[3]),
        entropy_gain=float(end['S_b']-hist[0]['S_b']-bud[2]),local_ms_error=max(mfmon,default=None),
        ray_cross=raycross,ray_launch=raT.tolist(),ray_initial=init.tolist(),ray_endt=clean(endtime),ray_endr=rays.tolist(),
        ray_loge=le.tolist(),ray_closure=clean(err),ray_initialY=clean(Yi),ray_finalY=clean(Ylast),
        ray_focus=clean(acc),ray_exact=outExact,hist=hist)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name');p.add_argument('kind')
    p.add_argument('--n',type=int,default=512);p.add_argument('--R',type=float,default=5.6);p.add_argument('--t',type=float,default=.97)
    p.add_argument('--A',type=float,default=.20);p.add_argument('--L',type=float,default=1.45)
    p.add_argument('--tag',default='switch');p.add_argument('--outer',default='copy')
    p.add_argument('--late',type=float,default=None);p.add_argument('--late-r',type=float,default=.62)
    p.add_argument('--order',type=int,default=2);p.add_argument('--cfl',type=float,default=.22)
    z=p.parse_args()
    d=run(z.n,z.R,z.t,z.kind,z.tag,z.A,z.L,z.cfl,z.order,z.outer,z.late,z.late_r)
    print({k:v for k,v in d.items() if k!='hist'},flush=True)
    Path('result_'+z.name+'.json').write_text(json.dumps(d,indent=1,default=float))
