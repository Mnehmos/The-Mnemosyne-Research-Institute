#!/usr/bin/env python3
from math import sqrt,log
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from scipy.special import jv,roots_legendre

def algebra():
    J=np.array([[0,-1],[1,0]],int)
    X=np.array([[0,1],[1,0]],int)
    Z=np.diag([1,-1])
    I=np.eye(2,dtype=int)
    assert np.array_equal(J@J,-I) and np.array_equal(J@X,-Z) and np.array_equal(J@Z,X)
    for A,B in [(J,X),(J,Z),(Z,X)]:
        assert np.array_equal(A@B+B@A,np.zeros((2,2),int))
    # Schematize V>=7V*/8 on a slab: margin allows a=(13V*/16)^2.
    vmin2=F(7,8)**2
    a=F(13,16)**2
    nu=F(3,4)
    L=F(8)
    q2=(nu**2+1/L**2)/a
    assert a<vmin2 and q2<1 and q2==F(148,169)
    return {"finite_k_headroom_over_Vstar2":str(vmin2-a),"q_squared":str(q2)}

def integrate(r,k,m,beta,N):
    lim=beta*k/r
    if lim<=m:return 0.,0.
    qm=sqrt(lim**2-m*m)
    y,w=roots_legendre(N); q=(y+1)*(qm/2)
    E=np.sqrt(m*m+q*q);z=q*r
    g=np.sqrt((E+m)/(2*E)*z)*jv(k+.5,z)
    h=np.sqrt((E-m)/(2*E)*z)*jv(k-.5,z)
    # independent derivative identities from the radial first-order equation
    gp=(m+E)*h-k/r*g; hp=(m-E)*g+k/r*h
    np.testing.assert_allclose(gp,np.sqrt((E+m)/(2*E)*z)*q*(jv(k-.5,z)-k/z*jv(k+.5,z)),atol=2e-13,rtol=1e-9)
    np.testing.assert_allclose(hp,np.sqrt((E-m)/(2*E)*z)*q*(k/z*jv(k-.5,z)-jv(k+.5,z)),atol=2e-13,rtol=1e-9)
    return tuple(float(np.dot(w,v)*qm/2) for v in [g*g+h*h,gp*gp+hp*hp])

def report():
    rows=[];errs=[]
    for r in (4,12):
        for m in (0.,1.):
            for beta in (.60,.75,.90,1.10):
                for k in (16,32,64,96,128,192):
                    a=integrate(r,k,m,beta,128)
                    b=integrate(r,k,m,beta,256)
                    err=max((abs(x-y)/y if y else 0) for x,y in zip(a,b))
                    assert err<1e-7,(r,beta,k,err)
                    errs.append(err)
                    rows.append(dict(r=r,m=m,beta=beta,k=k,local_projector_trace=a[0],derivative_projector_trace=a[1],refinement_rel=err))
    for r in (4,12):
        for m in (0.,1.):
            for beta in (.60,.75,.90,1.10):
                z=[a for a in rows if (a['r'],a['m'],a['beta'])==(r,m,beta)]
                if beta<1:
                    assert z[-1]['local_projector_trace']<z[-2]['local_projector_trace']
                print(r,m,beta,[(a['k'],format(a['local_projector_trace'],'.3g')) for a in z])
    r=dict(algebra=algebra(),rows=rows,max_refinement=max(errs))
    Path('result.json').write_text(json.dumps(r,indent=2)+'\n')

if __name__=='__main__':report()
