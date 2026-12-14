import json
import numpy as np
from scipy.integrate import solve_ivp,simpson,cumulative_simpson
from scipy.optimize import brentq
from scipy.special import erf
class Star:
 def __init__(self,pc,R):
    # Geometrized TOV x=r sqrt(4π rho_s), μ=M sqrt(4π rho_s).
    def rhs(x,Y):
        mu,P,nu=Y
        rho=1+P
        a=(mu+x**3*P)/(x*(x-2*mu))
        return [x*x*rho,-(rho+P)*a,a]
    def end(x,Y):return Y[1]
    end.terminal=True;end.direction=-1
    z0=1e-6; mu0=(1+pc)*z0**3/3
    S=solve_ivp(rhs,[z0,4],[mu0,pc,0],events=end,rtol=2e-11,atol=3e-13,dense_output=True,max_step=.012)
    q=S.t[-1];mu,_,nu=S.y[:,-1]
    assert abs(S.y[1,-1])<5e-14 and q<4
    self.S=S.sol;self.q=q;self.z0=z0;self.R=R;self.scale=q/R;self.M=mu/self.scale
    self.aS=np.sqrt(1-2*self.M/R);self.cnu=nu
    self.pc=pc;self.rhoS=self.scale**2/(4*np.pi)
 def metric(self,r):
    if r<=self.R:
       M,P,nu=self.S(max(r*self.scale,self.z0))
       M/=self.scale
       return self.aS*np.exp(nu-self.cnu),1/np.sqrt(1-2*M/r),P
    b=np.sqrt(1-2*self.M/r)
    return b,1/b,-1.
 def array(self,r):
    r=np.asarray(r); q=np.empty((3,len(r))); z=r<=self.R
    rI=r[z]; mu,P,nu=self.S(np.maximum(rI*self.scale,self.z0)); m=mu/self.scale
    q[:,z]=[self.aS*np.exp(nu-self.cnu),1/np.sqrt(1-2*m/rI),P]
    b=np.sqrt(1-2*self.M/r[~z]);q[:,~z]=[b,1/b,-np.ones_like(b)]
    return q

def solve_modes(star,kappa=-1,refine=1,modes=3):
    R=star.R; r0=1e-5/refine; rout=R*(11 if refine==1 else 15)
    rs=.43*R
    a0,_,_=star.metric(r0)
    assert kappa==-1
    def shoots(w, dense=False,tol=1.):
      def ode(r,Y):
        A,B,_=star.metric(r)
        g,h=Y
        return [B*((w/A+1)*h-kappa*g/r),B*((1-w/A)*g+kappa*h/r)]
      inn=[r0,(1-w/a0)*r0*r0/3]
      A,B,_=star.metric(rout)
      if w>=A: raise ValueError((w,A,rout))
      W=w/A
      ext=[1.,-np.sqrt((1-W)/(1+W))]
      d=dict(rtol=2e-9/refine/tol,atol=5e-12/refine/tol,dense_output=dense,method='DOP853')
      L=solve_ivp(ode,[r0,rs],inn,**d)
      H=solve_ivp(ode,[rout,rs],ext,**d)
      assert L.success and H.success
      l=L.y[:,-1];h=H.y[:,-1];k=np.linalg.norm(l);k2=np.linalg.norm(h)
      det=(l[0]*h[1]-l[1]*h[0])/(k*k2)
      return det,L,H
    bottom=a0+.000001
    top=min(.998,star.metric(rout)[0]-.0007)
    Ws=np.linspace(bottom,top,96)
    roots=[];old=None
    for w in Ws:
       W=shoots(w)[0]
       if old and W*old[1]<0:
          rt=brentq(lambda x:shoots(x)[0],old[0],w,xtol=3e-13)
          roots.append(rt)
          if len(roots)==modes:break
       old=(w,W)
    assert len(roots)==modes,(R,star.pc,roots,top)
    r=np.unique(np.r_[np.geomspace(r0,.18*R,400*refine),np.linspace(.18*R,R,2000*refine),np.linspace(R,rout,3900*refine),np.linspace(1.001*R,3*R,5000*refine),[.15,.999*R,1.001*R,3*R]])
    A,B,Pr=star.array(r)
    d=[]
    for w in roots:
       residual,L,H=shoots(w,dense=True)
       q=np.empty((2,len(r))); zone=r<=rs
       l=L.y[:,-1];h=H.y[:,-1]
       ratio=np.dot(l,h/np.linalg.norm(h))/np.linalg.norm(h)
       q[:,zone]=L.sol(r[zone]);q[:,~zone]=ratio*H.sol(r[~zone])
       norm=simpson(B/A*(q*q).sum(axis=0),x=r)
       d.append(q/np.sqrt(norm))
       assert abs(residual)<1e-9,(w,residual,rs)
    d=np.array(d)
    O=np.array([[simpson(B/A*(a*b).sum(axis=0),x=r) for b in d] for a in d])
    assert np.max(abs(O-np.eye(modes)))<8e-5,O
    return np.array(roots),r,A,B,Pr,d,O

def tensors(r,A,B,p,d,w):
    c=1/(2*np.pi); r2=r[None,:]; W=w[:,None]/A[None,:]
    g,h=d[:,0,:],d[:,1,:]; s=1/(np.sqrt(A)[None,:]*r2)
    U=g*s;V=h*s
    # Real common factors cancel from the antisymmetric radial current/stress.
    UX=((W+1)*h+g/r2)*s
    VX=((1-W)*g-h/r2)*s
    outer=lambda u,v:u[:,None,:]*v[None,:,:]
    sym=lambda q:.5*(q+q.swapaxes(0,1))
    rho=c*sym(outer(U,W*U)+outer(V,W*V))
    P=c*sym(outer(V,UX)-outer(U,VX))
    L=-c*sym(outer(U,V))/r[None,None,:]
    AA=(outer(U,W*V)-outer(V,W*U))
    # Re[-i C] == Im[C]; sum imaginary part with remaining radial term.
    J=.5*c*(AA+outer(U,UX)+outer(V,VX))
    assert np.max(abs(-rho+P+2*L+c*(outer(U,U)-outer(V,V))))<5e-14
    return rho,P,L,J,U,V
def run(pc,R,refine):
    st=Star(pc,R)
    w,r,A,B,prs,d,O=solve_modes(st,refine=refine)
    rho,P,L,J,U,V=tensors(r,A,B,prs,d,w)
    trace=np.diagonal(rho+P,axis1=0,axis2=1).T
    mat=(rho+P).transpose(2,0,1)
    vals,vec=np.linalg.eigh(mat)
    minima=vals[:,0]
    interior=(r<R)
    rhoBg=np.where(interior,(1+2*prs)*st.rhoS,0.) # geometrized ρ+p
    eta=.01
    total_geom=rhoBg+eta*minima
    # Positive energy optimum near center and search strict coherent two-way negative.
    win=int(np.argmin(minima))
    amps=vec[win,:,0]
    sig=float(amps@rho[:,:,win]@amps)
    center_arg=vec[0,:,0]
    center_q=np.dot(center_arg,w*U[:,0])/np.dot(center_arg,U[:,0])/A[0]
    # Two-mode density-positive witness from the CP048 center construction.
    q0=.125; a=U[:2,0]; b=q0*a-U[:2,0]*w[:2]/A[0]
    co=a-(a@b)/(b@b)*b
    co/=np.linalg.norm(co)
    amp2=np.r_[co,0.]
    NR=rho+P
    Nphase=np.einsum('i,ijr,j->r',amp2,NR,amp2)
    rhophase=np.einsum('i,ijr,j->r',amp2,rho,amp2)
    sample=(r>=.2)&(r<=.4)
    if min(Nphase[sample])>=0:
       sample=(r>=.01)&(r<=.03)
    jpick=np.flatnonzero(sample)[0]
    diag=np.dot(co**2,np.diag(NR[:2,:2,0]))
    cross=2*co[0]*co[1]*NR[0,1,0]
    negfrac=np.arccos(np.clip(diag/abs(cross),-1,1))/np.pi if diag<abs(cross) else 0.
    assert Nphase[0]<0 and rhophase[0]>0 and diag>0
    wcenter=(co@a)**2/(2*np.pi)*(4*q0-1)/3
    assert abs(Nphase[0]-wcenter)<1e-10
    witness=dict(radius=float(r[jpick]),rho=float(rhophase[jpick]),both_null=float(Nphase[jpick]),center_null=float(Nphase[0]),center_density=float(rhophase[0]),period=float(2*np.pi/(w[1]-w[0])),center_phase_averaged_null=float(diag),center_negative_duty=float(negfrac),fluid_at_witness_geom=float(rhoBg[jpick]),relative_budget=float(-eta*Nphase[jpick]/rhoBg[jpick]))
    # Strong analytical loss indicator: minimal η that could defeat fluid, pointwise sampled over interior.
    mask=interior&(minima<0)
    ratio=float(np.min(-rhoBg[mask]/minima[mask])) if any(mask) else None
    # Killing energy ledger plus local Ward check with an independently differentiated spatial profile.
    amps=np.sqrt(np.array([.47,.34,.19]))*np.exp(1j*np.array([0,.70,-.25]))
    DD=amps.conj()[:,None]*amps[None,:]; DDp=DD*1j*(w[:,None]-w[None,:])
    calc=lambda z:np.einsum('ij,ijk->k',DD,z).real
    grad=lambda z,mask:np.gradient(z[mask],r[mask],edge_order=2)
    rc,pcf,jc,lc=map(calc,[rho,P,-1j*J,L])
    rt=np.einsum('ij,ijk->k',DDp,rho).real
    jt=np.einsum('ij,ijk->k',DDp,-1j*J).real
    Ws=[]
    for accept in [(r>.4)&(r<.98*R),(r>1.02*R)&(r<3*R)]:
       F=A*A*r*r*jc; et=rt*A*B*r*r
       k=grad(F,accept)+et[accept]
       l=(jt*B/A+(rc+pcf)*0)[accept]+grad(pcf,accept)+(rc+pcf)[accept]*grad(np.log(A),accept)+2*(pcf-lc)[accept]/r[accept]
       scaleE=np.max(abs(et[accept])); scaleP=np.max(abs(jt[accept]*B[accept]/A[accept]))
       Ws.append([float(np.max(abs(k)[2:-2])/scaleE),float(np.max(abs(l)[2:-2])/scaleP)])
    E=simpson(4*np.pi*A*B*r*r*rc,x=r)
    assert abs(E-2*np.sum(abs(amps)**2*w))<5e-5
    assert max(max(x) for x in Ws)<.035,(pc,R,refine,Ws)
    cphys=np.einsum('ij,i,j->',rho[:,:,0],center_arg,center_arg)
    # Fixed-background affine integral for both radial directions on complete
    # benchmark segments (interior and exterior separate, neither through r=0).
    LH=-.5j*(J-J.swapaxes(0,1))
    dif=w[:,None]-w[None,:]
    tort=cumulative_simpson(B/A,x=r,initial=0.)
    ray={};ray_matrix={}
    for name,sel in [('interior',(r>=.15)&(r<=.999*R)),('exterior',(r>=1.001*R)&(r<=3*R))]:
       weight=(B/A)[sel]
       rec={}; matrices=[]
       for sg in [-1,1]:
          tensor=NR-2*sg*LH
          Pha=np.exp(1j*sg*dif[:,:,None]*tort[None,None,:])
          M=simpson(tensor[:,:,sel]*Pha[:,:,sel]*weight[None,None,:],x=r[sel],axis=-1)
          assert max(abs(M-M.T.conj()).ravel())<2e-13
          matrices.append(M)
          rec[str(sg)]=dict(eig=np.linalg.eigvalsh(M).tolist(),largest_offdiag=float(np.max(abs(M-np.diag(np.diag(M))))),fluid_geo=float(simpson(weight*rhoBg[sel],x=r[sel])))
       assert np.max(abs(np.array(rec['1']['eig'])-np.array(rec['-1']['eig'])))<1e-13
       rec['shared_real_phase_min']=float(np.linalg.eigvalsh((matrices[0]+matrices[1]).real/2)[0])
       ray[name]=rec
    return dict(pc=pc,R=R,M=st.M,compactness=st.M/R,alpha_center=float(A[0]),eta=eta,frequencies=w.tolist(),metric_source_rho_unit=st.rhoS,orthogonality_error=float(np.max(abs(O-np.eye(len(w))))),minimum_dirac_two_ray=float(minima[win]),minimum_where=float(r[win]),rho_at_min=sig,center_min=float(minima[0]),center_rho=float(cphys),center_q=float(center_q),coherent_positive_density_witness=witness,phase_twirl_diag_min_at_win=float(min(trace[:,win])),minimum_background_interior_geo=float(np.min(rhoBg[interior])),min_combined_interior_geom=float(np.min(total_geom[interior])),min_eta_to_beat_fluid=ratio,ward_relative=Ws,E=float(E),E_exact=float(2*np.sum(abs(amps)**2*w)),outer_dirac_min=float(np.min(minima[~interior])),null_affine_budget=ray)
if __name__=='__main__':
    cfg=[(.04,18.),(.14,18.),(.32,18.)]
    vals=[]
    for c,R in cfg:
       v=run(c,R,1)
       print(v,flush=True)
       vals.append(v)
    v=run(.14,18.,2)
    print(v,flush=True)
    vstrong=run(.32,18.,2)
    print(vstrong,flush=True)
    json.dump(dict(rows=vals,refinement=v,refinement_strong=vstrong),open('result.json','w'),indent=2)
