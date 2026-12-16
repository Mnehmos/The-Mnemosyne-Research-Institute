from exact260 import *
# Radius 15 provides stronger coercivity than radius 60, and is among
# the required cap radii. Certify the fixed rational comparator directly.
M15=M(F(15))
BC=[[F(a+b,2*P)for a,b in r]for r in M15]
eps=n*max(F(b-a,2*P)for r in M15 for a,b in r)
BC=[[x-(eps if i==j else 0)for j,x in enumerate(row)]for i,row in enumerate(BC)]
C=[[cgn(BC,i,j)for j in range(n)]for i in range(n)]
bd=F(6,5);p=min(ldl([[x-(bd if i==j else 0)for j,x in enumerate(r)]for i,r in enumerate(C)]))
O=[]
for ell in map(F,['3','5']):
    Q=[verify(f'endpoint_{ell}_{k}.json',False)for k in ('low','high')]
    a,z=[F(r['y'])for r in Q];y=(a+z)/2;d=(z-a)/2
    assert all(F(r['through_bulk_t'])<=ell*a for r in Q)
    U,V,W0=[taylor_norm(ell,y,d,k)for k in (2,3,4)]
    # U_y=-4i ell V and V_y=-6i ell W0.
    dd=64*ell*ell*(U*V+(1-a)*ell*(4*V*V+6*U*W0))/bd
    # Scalar second derivative interpolation error ≤ (z-a)^2 max |f''|/8.
    # Normalize launch compactness to one; same admissibility set at endpoints and within.
    up=max(F(r['point_cap_exact'])for r in Q)+dd*d*d/2
    O.append(dict(ell=str(ell),Y_interval=[str(a),str(z)],coordinate_time=[float(ell*a),float(ell*z)],
      B15_lower=str(bd),B15_LDL_min_pivot=float(p),dd_bound=float(dd),interp_allowance=float(dd*d*d/2),
      endpoints=Q,exact_cap=str(up),cap=float(up)))
json.dump(O,open('continuous.json','w'),sort_keys=True,indent=2)
for a in O:print({k:v for k,v in a.items()if k!='endpoints'},flush=True)
