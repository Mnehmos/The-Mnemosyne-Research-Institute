"""Scalar order-preserving interval Taylor integrator, no numerical fit."""
import sys,json,time
from fractions import Fraction as F
from spectra import iv,I,ii,box,load_fields,center_fields

R0=F(1,20);CUT=F(10);END=F(41,4)
AL=F(499,500);AU=F(501,500)
def ivr(a,b):return ii(I(a),I(b))
def inside(a,b):return a.a>=b.a and a.b<=b.b
def strict(a,b):return a.a>b.a and a.b<b.b
def show(a):return [float(a.a),float(a.b)]
def exact(a):return [str(a.a),str(a.b)]

def center(poly,lam):
    W=ivr(F(1,4),F(7,20));mid=I(F(3,10));r=I(R0)
    # The square includes the complex radius disk |z|<=R0.
    Z=iv.mpc(box(r),box(r))
    dc,jc=center_fields(poly,Z)
    # Integral equation holomorphic contraction in the uniform disk around mid.
    delta=abs(lam*dc/3-iv.mpc(mid)).b + lam.b*r**2*abs(jc).b*iv.sqrt(W.b)/5
    lip=lam.b*r**2*abs(jc).b/5 # sqrt derivative <=1 on |w-.3|<=.05
    assert delta.b<I(F(1,20)).a and lip.b<1,(delta,lip)
    ds,js=center_fields(poly,iv.mpc(ivr(0,R0)))
    assert ds.real.a>0
    bound=r**2*abs(js).b*iv.sqrt(W.b)/5
    w=lam*(ds.real/3+box(bound))
    assert strict(w,W)
    return r**3*w,dict(holomorphic_map_radius=show(delta),contraction=show(lip),d_center=show(ds.real),
                      j_center=show(js.real),w=show(w),center_q_upper=float((r*r*W.b).b))

def rhs(r,u,L,d,j,order):
    v=iv.sqrt(u/r)
    a=L*(d[0]-v*j[0])
    if not order:return [a]
    vp=(a-v*v)/(2*r*v)
    b=L*(d[1]-vp*j[0]-v*j[1])
    if order==1:return [a,b]
    vpp=(b-4*v*vp-2*r*vp*vp)/(2*r*v)
    c=L*(d[2]-vpp*j[0]-2*vp*j[1]-v*j[2])
    if order==2:return [a,b,c]
    vppp=(c-6*(vp*vp+v*vpp)-6*r*vp*vpp)/(2*r*v)
    dd=L*(d[3]-vppp*j[0]-3*vpp*j[1]-3*vp*j[2]-v*j[3])
    return [a,b,c,dd]

def step(a,b,X,L,point,rng):
    dt=I(b-a);span=ivr(0,b-a);rr=ivr(a,b);t=I(a)
    d,j,z=rng;p,q,_=point
    pad=I(F(1,10**18))+dt*abs(rhs(rr,X,L,d,j,0)[0]).b*I(F(6,5))
    for it in range(18):
        Y=X+box(pad)
        assert Y.a>0,(a,b,show(X),show(pad),it)
        F0=rhs(rr,Y,L,d,j,0)[0]
        if strict(X+span*F0,Y):break
        pad*=I(F(6,5))
    else:raise ArithmeticError((a,b,show(X),show(pad),'Picard'))
    Fs=rhs(rr,Y,L,d,j,3)
    rest=dt**4*Fs[3]/24
    def carry(x):
        f=rhs(t,x,L,p,q,2)
        return x+dt*f[0]+dt**2*f[1]/2+dt**3*f[2]/6+rest
    X1=ii(carry(X.a).a,carry(X.b).b)
    Q=Y/rr
    Qp=(Fs[0]-Q)/rr
    Qpp=(Fs[1]-2*Qp)/rr
    Qtight=X/t+span*Qp
    Qlim=ii(max(Q.a,Qtight.a),min(Q.b,Qtight.b))
    return X1,Qlim,Qp,Qpp

def run(h,wide=F(1,20),broad_curvature=False):
    H,coeff,field=load_fields()
    ls=list(map(I,[AL,AU]))+[ivr(AL,AU)]
    start=[center(coeff,L) for L in ls]
    u=[x[0] for x in start]
    counts=dict(steps=0,lower_below=0,outside_big_below=0,local_concavity=0,
                near_left_increasing=0,near_right_decreasing=0,density_positive=0,local_stress=0)
    extrema=dict(lower_max_hi=I(0),away_max_hi=I(0),local_z_lo=I(100),local_z_hi=-I(100),
                local_out_hi=-I(100),local_in_lo=I(100),local_qpp_hi=-I(100),peak_measure=None,
                local_j_lo=I(100),local_j_hi=-I(100))
    assert (I(H)*I(AU)).b<I(F(6)-wide).a
    audit=[]
    exact_upper_at_target=False
    a=R0
    while a<CUT:
        b=min(a+h,(int(a//F(1,4))+1)*F(1,4),CUT)
        # Fixed breakpoints for exact localization and amplitude evidence.
        for k in (F(57,10),F(6)-wide,F(6),F(6)+wide,F(63,10)):
            if a<k<b:b=k
        density,j,z=full=field(a,b,3);point=field(a,a,2)
        assert density[0].a>0,(a,b,'d',show(density[0]))
        counts['density_positive']+=1
        results=[step(a,b,x,L,point,full) for x,L in zip(u,ls)]
        u=[x[0] for x in results]; qlo=results[0][1]
        Q,Qp,Qpp=results[2][1:]
        extrema['lower_max_hi']=max(extrema['lower_max_hi'],qlo.b)
        if qlo.b<1:counts['lower_below']+=1
        far=(b<=F(57,10) or a>=F(63,10))
        if far:
            extrema['away_max_hi']=max(extrema['away_max_hi'],Q.b)
            if Q.b<1:counts['outside_big_below']+=1
        if a>=F(57,10) and b<=F(63,10):
            if broad_curvature or (a>=F(6)-wide and b<=F(6)+wide):
                counts['local_concavity']+=int(Qpp.b<0)
                extrema['local_qpp_hi']=max(extrema['local_qpp_hi'],Qpp.b)
            if b<=F(6)-wide:counts['near_left_increasing']+=int(Qp.a>0)
            if a>=F(6)+wide:counts['near_right_decreasing']+=int(Qp.b<0)
        if a>=F(6)-wide and b<=F(6)+wide:
            LL=ls[2];d=LL*density[0];jt=LL*j[0];z=LL*z
            Kout=2*(d-z-jt);Kin=2*(d-z+jt)
            extrema['local_z_lo']=min(extrema['local_z_lo'],z.a)
            extrema['local_z_hi']=max(extrema['local_z_hi'],z.b)
            extrema['local_out_hi']=max(extrema['local_out_hi'],Kout.b)
            extrema['local_in_lo']=min(extrema['local_in_lo'],Kin.a)
            extrema['local_j_lo']=min(extrema['local_j_lo'],jt.a);extrema['local_j_hi']=max(extrema['local_j_hi'],jt.b)
            if z.a>1 and Kout.b<0 and Kin.a>0:counts['local_stress']+=1
        if b==6:
            extrema['peak_measure']=[exact(x/I(b)) for x in u]
            exact_upper_at_target=(u[1]/I(b)).a>1
        if b*4==int(b*4):audit.append(dict(r=str(b),u=[exact(x)for x in u],q=[show(x/I(b)) for x in u]))
        counts['steps']+=1
        a=b
    # For any smooth 0<=chi<=1 common spinor taper: while 0<=q<=1,
    # 0<=density prevents crossing q=0, and u' <= lambda(d+|j|).
    # Also u' >= -lambda |j|, independently of nonnegative d.
    low_add=I(0);high_add=I(0);d_min=I(100)
    a=CUT
    while a<END:
        b=min(a+h,END)
        D,J,Z=field(a,b,0)
        assert D[0].a>0,(a,b,'taper-density',show(D[0]))
        d_min=min(d_min,D[0].a)
        low_add-=I(AU)*abs(J[0]).b*I(b-a)
        high_add+=I(AU)*(D[0].b+abs(J[0]).b)*I(b-a)
        a=b
    end=ii((u[2].a+low_add).a,(u[2].b+high_add).b)
    assert end.a>0 and end.b<I(CUT).a,(end,'vacuum margin')
    result=dict(exact_W=centers_clean(start),H=str(H),amplitude_sq=[str(AL),str(AU)],
                rad_step=str(h),target_radius_box=[str(F(6)-wide),str(F(6)+wide)],
                counts=counts,extrema={k:(exact(v) if hasattr(v,'_mpi_') else v) for k,v in extrema.items()},
                extrema_display={k:(float(v) if hasattr(v,'_mpi_') else v) for k,v in extrema.items() if k!='peak_measure'},
                taper=dict(radii=[str(CUT),str(END)],min_raw_d=float(d_min),u_bounds_exact=exact(end),u_bounds=show(end)),panels=audit)
    expected_far=sum(1 for x,y in intervals(R0,CUT,h,wide) if y<=F(57,10) or x>=F(63,10))
    expected_local=sum(1 for x,y in intervals(R0,CUT,h,wide) if x>=F(6)-wide and y<=F(6)+wide)
    center_dst=[(x,y) for x,y in intervals(R0,CUT,h,wide) if x>=F(57,10) and y<=F(63,10)]
    expected_core=len(center_dst) if broad_curvature else expected_local
    expected_l=sum(1 for x,y in center_dst if y<=F(6)-wide)
    expected_r=sum(1 for x,y in center_dst if x>=F(6)+wide)
    proof=dict(lower_global=counts['steps']==counts['lower_below'],upper_at_target=False,
                family_far=counts['outside_big_below']==expected_far,
                local_box_stress=counts['local_stress']==expected_local,
                concavity=counts['local_concavity']==expected_core,
                left_sign=counts['near_left_increasing']==expected_l,
                right_sign=counts['near_right_decreasing']==expected_r)
    proof['upper_at_target']=exact_upper_at_target
    result['proof']=proof
    return result

def centers_clean(L):return [x[1] for x in L]
def intervals(a,end,h,w):
    while a<end:
        b=min(a+h,(int(a//F(1,4))+1)*F(1,4),end)
        for k in (F(57,10),F(6)-w,F(6),F(6)+w):
            if a<k<b:b=k
        yield a,b
        a=b
if __name__=='__main__':
    h=F(sys.argv[1]) if len(sys.argv)>1 else F(1,200)
    w=F(sys.argv[2]) if len(sys.argv)>2 else F(1,20)
    mode=sys.argv[3] if len(sys.argv)>3 else 'narrow'
    if mode=='narrow':AL,AU=F(4999,5000),F(5001,5000)
    r=run(h,w,mode=='broad')
    print({k:v for k,v in r.items() if k not in ('panels','extrema','exact_W')},flush=True)
    fname=f"{mode}_receipt_{h.denominator}_{w.denominator}.json"
    json.dump(r,open(fname,'w'),indent=2)
    assert all(r['proof'].values()),r['proof']
