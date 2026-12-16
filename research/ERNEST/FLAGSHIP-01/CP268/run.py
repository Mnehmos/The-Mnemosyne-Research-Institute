"""Apply a small audited observer-only patch to archived CP267 solver driver."""
from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'cp267/run.py').read_text()
def swap(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a))
 s=s.replace(a,b)
swap('from audit import audit','from dual import audit')
swap("p=HERE/'parent/original261'","p=HERE/'cp267/parent/original261'")
swap("p=HERE/'parent/original241'","p=HERE/'cp267/parent/original241'")
swap("print(label,{k:out[k] for k in ('phase_identity_err','co_ode_err','Q_identity_err','K_identity_err','wedge_overrun_max','actual_loss','wedge_deadline','n_wedge_deadlines')},flush=True)","print(label,{k:out[k] for k in ('phase_v_tensor_max','phase_v_geometry_max','q_interior_max_error','max_gain_frac_before_loss','max_CS_frac_before_loss')},flush=True)")
swap("header='t,K,lambda,D,mu,L,P,P_cap,actual,phase,sharp_measured,sharp_wedge,triangle'","header='t,D,K,qn_tensor,qn_phase,gain,phase_gain,tensor_gain,weighted_charge,weighted_deriv,CS,CS_wedge'")
swap('    Q=d.az(zs);pt=np.exp(-ss(q))*Q/rr(q)**3\n    return sample(zs,np.column_stack([rr(q),ss(q),rr(q,1),rr(q,1),pt,Q]))',
'    Q=d.az(zs);pt=np.exp(-ss(q))*Q/rr(q)**3\n    zsx=CubicSpline(x,ch,axis=-1)(q,1)\n    qm=d.stress(d.transform(zs),d.transform(zsx),rr(q),ss(q))[4]\n    return sample(zs,np.column_stack([rr(q),ss(q),rr(q,1),rr(q,1),pt,Q,qm]))')
swap('np.column_stack([r,s,D,V,pt,Q])','np.column_stack([r,s,D,V,pt,Q,rho+pr-2*fl])')
exec(compile(s,str(p/'cp267_control_with_observer.py'),'exec'))
