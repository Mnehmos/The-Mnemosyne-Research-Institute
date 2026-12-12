"""Between-target dual certificates on the interpolated matrix model."""
import csv
import numpy as np
from scipy.linalg import eigvalsh
from gate import Mat,constraints,solve
def interval(M,a,b,z):
    E,A,e,o,s=constraints(z,M);Z0=(M.D(z)-M.Pt(z))/2
    f=solve(M,z,42);rec=f['record']
    if rec is None:
        uq=ud=0.; const=f['upper']*M.Cref;base=f['upper']
    else:
        Y=rec[0]
        uq=Y[0]/np.linalg.norm(M.Q(z));ud=Y[1]/np.linalg.norm(M.D(z))
        const=np.einsum('a,aij->ij',Y[2:],A)
        base=np.r_[e,o]@Y
    x=np.unique(np.r_[a,M.x[(M.x>a)&(M.x<b)],b])
    R=const+uq*M.Q(x)+(ud-.5)*M.D(x)+.5*M.Pt(x)
    ss=np.linalg.eigvalsh(R)[:,0]
    # All interval pieces fall within one common spline cell.
    co=uq*M.Q.c+(ud-.5)*M.D.c+.5*M.Pt.c
    ids=np.searchsorted(M.x,(x[:-1]+x[1:])/2,side='right')-1
    d0=x[:-1]-M.x[ids];d1=x[1:]-M.x[ids]
    F=6*co[0,ids]*d0[:,None,None]+2*co[1,ids]
    G=6*co[0,ids]*d1[:,None,None]+2*co[1,ids]
    nrm=np.maximum(np.linalg.norm(F,axis=(1,2)),np.linalg.norm(G,axis=(1,2)))
    m=np.min(np.minimum(ss[:-1],ss[1:])-nrm*np.diff(x)**2/8)
    fix=max(0.,-m+1e-8)/np.linalg.eigvalsh(M.Cref)[0]
    return f['upper'],float(base+fix),float(fix),float(m)
if __name__=='__main__':
 M=Mat(4.,12,620,.024)
 items=[(.7,2.),(2.,3.),(3.,4.),(4.,5.5),(5.5,7.5),(7.5,10.),(10.,14.),(14.,20.),(20.,28.)]
 with open('cover.csv','w',newline='') as o:
    w=csv.writer(o);w.writerow('x_lo x_hi x_center point_dual interval_upper interval_repair min_eig_margin retained'.split())
    while items:
        a,b=items.pop(0);z=(a+b)/2;row=interval(M,a,b,z)
        retain=int((row[1]<.995) or (b-a<.03))
        if retain:w.writerow([a,b,z,*row,retain]);o.flush()
        else:items[:0]=[(a,z),(z,b)]
