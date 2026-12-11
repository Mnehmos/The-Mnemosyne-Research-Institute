"""Reproduce CP003 matrix and rational checks. Python 3, NumPy."""
import csv
from fractions import Fraction as F
from pathlib import Path
import numpy as np

s = [np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
a = [np.kron(s[0], x) for x in s]
beta = np.kron(s[2], np.eye(2))
sz = np.kron(np.eye(2), s[2])
rng=np.random.default_rng(14003)
err=np.zeros(3)
min_res=1e9
ext_negative=0
vel_max=0
for j in range(6000):
    m=10**rng.uniform(-1.5,1.5)
    b=m*[.25,1,4][j%3]
    p=m*rng.uniform(-3,3,3)
    H=sum(p[i]*a[i] for i in range(3))+m*beta-b*sz
    E,U=np.linalg.eigh(H)
    w=np.hypot(m,p[2])
    q=p[2]**2/w
    for i,eta in [(2,-1),(3,1)]:
        ref=np.sqrt(p[0]**2+p[1]**2+(w+eta*b)**2)
        spin=-eta*(w+eta*b)/ref
        vref=np.array([p[0],p[1],(w+eta*b)*p[2]/w])/ref
        u=U[:,i]
        sexp=np.vdot(u,sz@u).real
        v=np.array([np.vdot(u,x@u).real for x in a])
        err=np.maximum(err,[abs(E[i]/ref-1),abs(spin-sexp),np.max(abs(v-vref))])
        z=E[i]+p[2]*v[2]
        L=b-m*m/b if b>m else 0
        res=(z-(E[i]+L*sexp))/m
        min_res=min(min_res,res)
        ext_negative+=int(z<0)
        vel_max=max(vel_max,np.linalg.norm(v))
assert max(err)<1e-9 and min_res>=-1e-10 and ext_negative>0 and vel_max<=1+1e-12

# exact two-mass control: reflected modes in each species, normalized weights.
b=F(2)
m,w=F(1),F(19,10)
neg_e=b-w
neg_k=neg_e-(w-m*m/w)
pos_e=F(1,10)  # m_h=21/10, p_h=0
net_spin=F(3,5)-F(2,5)
net_null=F(2,5)*neg_k+F(3,5)*pos_e
C=b/(2*net_spin)
assert neg_k<0 and net_null<0 and 2*C*net_spin==b
# Pauli continuum bound prefactor for C*D*b^2 and resulting cutoff bound.
assert F(3,4)*F(8,3)==2
pauli_pref=3*F(6,1)/(3*2*F(8,3)**3) # 3/(8/3)^3 = 81/512
assert pauli_pref==F(81,512)
assert 9*pauli_pref==F(9,8)**3
r=[('tested_positive_eigenvectors',12000),('max_relative_energy_error',err[0]),
   ('max_axial_spin_error',err[1]),('max_group_velocity_component_error',err[2]),
   ('minimum_normalized_analytic_bound_slack',min_res),('fixed_field_negative_axial_modes',ext_negative),
   ('maximum_group_speed',vel_max),('mixed_control_axial_density',net_spin),
   ('mixed_control_C',C),('mixed_control_null_stress',net_null),
   ('continuum_CDb2_threshold_over_pi2',pauli_pref),
   ('continuum_CDcutoff2_threshold_over_pi2', F(9,8))]
with Path(__file__).with_name('cp003_results.csv').open('w',newline='') as f:
    out=csv.writer(f);out.writerow(['check','value']);out.writerows(r)
for k,v in r: print(f'{k}: {v}')
