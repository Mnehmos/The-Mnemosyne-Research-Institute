import math,json
import numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.special import erf
beta=.09
omega=3.3
A=.0081
C=A/(omega**2+4*beta**2)
N=12
K0=omega-N*beta
def profile(t,phase=1.):
    x=beta*np.asarray(t)
    s=np.sinc(x/np.pi)
    with np.errstate(divide='ignore',invalid='ignore'):
        sp=np.where(abs(x)>1.e-3,(np.cos(x)-s)/x,-x/3+x**3/30-x**5/840)
        spp=np.where(abs(x)>1.e-3,-s-2*sp/x,-1/3+x*x/10-x**4/168)
    v=s**N
    dv=N*s**(N-1)*sp*beta
    ddv=N*((N-1)*s**(N-2)*sp**2+s**(N-1)*spp)*beta**2
    cs=np.cos(omega*t);ss=np.sin(omega*t)
    return phase*C*v*cs,phase*C*(dv*cs-v*omega*ss),phase*C*((ddv-v*omega**2)*cs-2*dv*omega*ss)
def pop(t,amp,sigma):return amp*np.exp(-.5*(t/sigma)**2)
def P(t,amp,sigma):
    return amp*sigma*np.sqrt(np.pi/2)*(1+erf(t/(np.sqrt(2)*sigma)))

def trial(k,h_init,amp,sigma,phase,ends,fin=1):
    L=ends*np.pi/beta
    assert abs(profile(L,phase)[1])+abs(profile(-L,phase)[1])<1e-100
    def ode(t,y):
        R,v,R0,v0,B,J,K,Z=y
        f=profile(t,phase)[2]; b=pop(t,amp,sigma)
        assert min(R,R0)>.1
        h=v/R;h0=v0/R0
        return [v,-k*(b+f)*R,v0,-k*b*R0,h*h,R0**2*f,(R0*(h-h0))**2,f]
    sol=solve_ivp(ode,[-L,L],[1,h_init,1,h_init,0,0,0,0],method='DOP853',rtol=3e-11/fin,atol=4e-14/fin,max_step=.28/fin,dense_output=True)
    assert sol.success
    out=sol.y[:,-1]
    R,v,R0,v0,B,J,K,Z=out
    hb=v/R;h0=v0/R0
    # Positive background integral truncated exactly at the same endpoints.
    Pop=P(L,amp,sigma)-P(-L,amp,sigma)
    residual=(hb-h_init)+B+k*Pop
    weighted_residual=R0**2*(hb-h0)+K+k*J
    assert abs(residual)<1e-11
    assert abs(weighted_residual)<1e-11
    assert hb<=h_init+1e-16
    t=np.linspace(-L,L,32001)
    y=sol.sol(t)
    ht=y[1]/y[0]
    g,F,f=profile(t,phase)
    T=pop(t,amp,sigma)
    assert max(abs(f))<=A*(1+1e-13)
    assert max(abs(F))<=C*omega*(1+1e-13)
    W=y[2]**2;Wp=2*y[2]*y[3]
    Q=simpson(g*(-2*k*T*W+2*y[3]**2),x=t)
    assert abs(J-Q)<4e-11
    s2=simpson(F**2,x=t);cross=2*simpson(g*T,x=t)
    maxh=float(np.max(ht))
    # Exact uses closed-system integral with no inserted lower bound on h^2.
    ceiling=h_init+k*C*omega
    assert maxh<=ceiling+1e-13
    return dict(k=k,h_in=h_init,pop_amp=amp,pop_sigma=sigma,phase=phase,L=L,max_h=maxh,max_lambda=float(t[np.argmax(ht)]),h_out=float(hb),baseline_h_out=float(h0),relative=float(hb-h0),relative_over_k2=float((hb-h0)/k**2),weak_constant_baseline_coefficient=float(cross-s2),positive_integral=float(Pop),h_square_integral=float(B),weighted_square=float(K),linear_weighted_stress_integral=float(J),integrated_gap_residual=float(Z),weighted_replay_residual=float(weighted_residual),ray_budget_residual=float(residual),kinematic_necessary_ceiling=float(ceiling),min_R=float(min(y[0])))
if __name__=='__main__':
    result={'gap':K0,'max_abs_stress':A,'primitive_uniform_bound':C*omega,'cutoff_moment_tail_bound_L2':2*C/(11*beta**12*(2*np.pi/beta)**11)}
    configs={
      'initially_parallel_no_population':(0.,0.,1.,1.),
      'weak_positive_population':(0.,1.3233e-6,3.,1.),
      'strong_aligned_population':(0.,.12,.22,1.),
      'strong_opposite_phase':(0.,.12,.22,-1.),
      'ordinary_contraction':(-.002,0.,1.,1.),
      'near_marginal_contraction':(-.00002,0.,1.,1.),
    }
    result['series']={i:[trial(k,*a,2) for k in [.1,.03,.01,.003,.001]] for i,a in configs.items()}
    result['cutoff_and_ode_refinement']={i:[trial(.1,*a,E,fin) for E,fin in [(1,2),(2,2),(3,2)]] for i,a in configs.items()}
    a=result['series']
    assert a['strong_aligned_population'][-1]['relative']>0 and a['strong_opposite_phase'][-1]['relative']<0
    assert a['ordinary_contraction'][0]['max_h']<0 and a['near_marginal_contraction'][0]['max_h']>0
    json.dump(result,open('result.json','w'),indent=2);print(json.dumps(result,indent=2))
