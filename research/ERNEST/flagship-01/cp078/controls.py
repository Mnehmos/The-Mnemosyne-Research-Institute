import json
import numpy as np
from scipy.special import erfcx
from scipy.integrate import simpson
from rays import gauss, norm_bump, wave_spec, full_support, v, pp, pm, U, V, c0, Q, axf, pairv, pair_action, skew, coeff, combined
from source_cp065 import alpha,beta
def qbound(L,m,n):
    p,w=gauss(n,0.,1.);u,a=gauss(n,-1.,1.)
    E=np.hypot(p,m);W=E[:,None]-p[:,None]*u
    x=L*W
    g=.5*np.exp(-x*x)*(1-np.sqrt(np.pi)*x*erfcx(x))
    return np.sum((w*p*p/(4*np.pi*np.pi))[:,None]*a*2*W/E[:,None]*g)
def normalization(S,m):
    emax,pmax=full_support(S,m)
    def orth(m,r, dark=False):
        x,w,f=norm_bump(31,S['dw'],S['dc']) if dark else norm_bump(31,S['bc'])
        y,wy,fy=norm_bump(30,S['dy'] if dark else S['bc'])
        # Dark can use a single lobe here because integration depends on the square.
        w0,wf,h=norm_bump(40,S['hw'],S['hc'])
        px=x[None,:,None];py=y[None,None,:];om=w0[:,None,None]
        pz=(m*m+px*px+py*py-om*om)/(2*om)
        E=pz+om
        jj=E/om
        gate=(m*beta@v+(px[...,None,None]*(alpha[0]@v))+(py[...,None,None]*(alpha[1]@v)))/om[...,None,None]
        full=v+gate
        H=m*beta+px[...,None,None]*alpha[0]+py[...,None,None]*alpha[1]+pz[...,None,None]*alpha[2]
        err=np.max(np.abs(H@full-E[...,None,None]*full))
        amp=full/(np.sqrt(2)*jj[...,None,None])
        ww=(wf*h*h)[:,None,None]*(w*f*f)[None,:,None]*(wy*fy*fy)[None,None,:]*jj
        Fn=np.einsum('abc,abcij,abcik->jk',ww,amp.conj(),amp)
        Et=np.einsum('abc,abcij,abcik->jk',ww*E,amp.conj(),amp)
        return dict(group='dark' if dark else 'bright',normalization=np.real(Fn).tolist(),
                    E_per_mode=np.real(np.diag(Et)).tolist(),positive_dirac_residual_abs=float(err))
    return dict(analytic_pmax=pmax,analytic_Emax=emax,modes=[orth(m,0.),orth(m,0.,True)])
def opposite(T,nt,n,S,m,qd,q,zeta):
    ts=np.linspace(-T,T,nt)
    w0,ww,h=norm_bump(n,S['hw'],S['hc'])
    def prepare(dark):
        x,w,f=norm_bump(n//3,S['dw'],S['dc']) if dark else norm_bump(n//3,S['bc'])
        y,wy,fy=norm_bump(n//3,S['dy'] if dark else S['bc'])
        px=x[None,:,None];py=y[None,None,:];o=w0[:,None,None]
        Nu=((m*m+px*px+py*py)/o).ravel()
        rr=(ww*h)[:,None,None]*(w*f)[None,:,None]*(wy*fy)[None,None,:]
        if dark:
            d=(np.sqrt(2)*rr*px/o).ravel()
            return Nu,np.stack((d,d*Nu),axis=1)
        h0=rr.ravel();j=(rr/o).ravel()
        return Nu,np.stack((h0,j,j*Nu),axis=1)
    nu,b=prepare(False);num,d=prepare(True)
    vals=[]
    for i in range(0,len(ts),16):
        t=ts[i:i+16]
        H,J,JE=(np.exp(-1j*np.outer(t,nu))@b).T
        D,DE=(np.exp(-1j*np.outer(t,num))@d).T
        Bd=c0*(H[:,None,None]*v+m*J[:,None,None]*U)
        Dd=c0*D[:,None,None]*V
        F=qd*(Dd@Dd.conj().transpose(0,2,1))+q*(Bd@Bd.conj().transpose(0,2,1))
        K=np.sqrt(qd*(1-qd))*skew(Dd)+np.sqrt(q*(1-q))*skew(Bd)
        free=4*c0*c0*(qd*(D.conj()*DE).real+q*m*m*(J.conj()*JE).real)
        tkk=free-3*np.pi*zeta*(axf(F)+pairv(K))
        vals.extend(np.stack((free,tkk),axis=1))
    y=simpson(np.array(vals),x=ts,axis=0)
    return dict(T=T,dt=ts[1]-ts[0],n=n,free_plus_contact=y[1],free=y[0])
if __name__=='__main__':
 a=json.load(open('rays.json'));q=a['complete'][-1]['cases'][2]['q'];m=.25
 S=wave_spec()
 qblocks=[dict(L=L,bound_lo=qbound(L,m,120),bound_fine=qbound(L,m,220)) for L in (1.,3.,6.,12.,24.,48.,96.,160.,240.)]
 t=np.linspace(-720,720,36001);k=coeff(S,m,t)
 T=combined(k,q,.5,.01);pos_credit=simpson(np.maximum(0,-T),x=t)
 rec=dict(normal=normalization(S,m),gaussian_free_leakage=qblocks,
          opposite_controls=[opposite(L,1+int(16*L),n,S,m,.5,q,.01) for L,n in [(36.,66),(64.,84)]],
          total_negative_part=float(pos_credit),idealized_radius_needed_RLambda=float(1/(4*np.pi*.01*pos_credit)),
          unpaired_margin_m025_zeta01=np.hypot(1,m)-1.-8*.01/np.pi)
 print(json.dumps(rec,indent=2))
