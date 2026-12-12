"""Re-evaluate fixed dual weights and reconstruct the top relaxed rank-one modes."""
import csv,numpy as np, json
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from scipy.special import roots_legendre
from gate import Mat,frame,symmetric,constraints,solve
def mats(M,x,g):
    return np.r_[M.Q(x)[None],M.D(x)[None],M.Q(g),-M.D(g),M.Cref[None]]
def read(f):return list(csv.DictReader(open(f+'.csv')))
def check(r):
    P,N,x,ordr,dr=[float(r[k]) for k in ['Pmax','N','x_target','order','dx']]
    N=int(N);ordr=int(ordr)
    B=Mat(P,N,ordr,dr); F=Mat(P,N,920,.0135)
    z=np.load(f'refine/{P}_{N}_{x}.npz')
    X=z['X'];Y=z['Y'];grid=z['grid']
    T=np.linalg.solve(F.W,B.W)
    D=mats(B,x,grid);E=T.T@mats(F,x,grid)@T
    l=np.maximum(np.linalg.norm(D.reshape(len(D),-1),axis=1),1e-5)
    l[:2]=np.linalg.norm(D[:2].reshape(2,-1),axis=1)
    obj=np.r_[np.ones(2+len(grid)),np.zeros(len(grid)),1.]/l
    Z=T.T@((F.D(x)-F.Pt(x))*.5)@T
    L=np.linalg.eigvalsh(np.einsum('a,aij->ij',Y,E/l[:,None,None])-Z)[0]
    delta=max(0.,-L+3e-9)/np.linalg.eigvalsh(E[-1])[0]
    upper=obj@Y+delta
    rr=np.r_[np.linspace(.02,8,21),x,21,68]/P
    q,w=roots_legendre(560)
    r2=(q+1)*x/(2*P)
    g,h,ge,he,gp,hp=frame(P,N,950,r2)
    rho=4*(symmetric(g,ge)+symmetric(h,he))
    Q= B.W.T@np.einsum('r,rij->ij',w*.5,rho)@B.W
    er=np.linalg.norm(Q-E[0],ord=2)
    g,h,ge,he,gp,hp=frame(P,N,950,rr)
    tr=4*(symmetric(g,g)-symmetric(h,h)-2*symmetric(g,h)/rr[:,None,None])
    em=np.max(abs(4*(symmetric(g,ge)+symmetric(h,he)-symmetric(h,gp)+symmetric(g,hp))-tr))
    val,vec=eigh(X); cc=T@vec[:,-1]
    y=np.einsum('i,xij,j->x',cc,F.Q(F.x),cc)
    k=int(np.argmax(y));i=min(max(1,k),len(y)-2)
    m=minimize_scalar(lambda t: -cc@F.Q(t)@cc,bounds=(F.x[i-1],F.x[i+1]),method='bounded')
    cc/=np.sqrt(-m.fun)
    dd=np.einsum('i,xij,j->x',cc,F.D(F.x),cc)
    c_q=float(cc@(F.D(m.x)-F.Pt(m.x))@cc/2)
    result=[P,N,x,float(r['dual_upper']),upper,delta,er,em,m.x,c_q,float(min(dd)),float(cc@F.D(m.x)@cc)]
    payload=dict(P=P,N=N,x=x,dual_upper_fine=float(upper),
      primal_X=X.tolist(),dual_multipliers=Y.tolist(),sample_grid=grid.tolist(),
      coarse_radial_dx=dr,coarse_momentum_order=ordr,check_grid_dx=.0135,check_momentum_order=920)
    return result,payload
if __name__=='__main__':
    r=sorted(read('refine'),key=lambda x:float(x['dual_upper']),reverse=True)[:4]
    pdf=[]
    with open('audit.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('Pmax N x_target original_dual audit_dual audit_repair independent_gauss_mass_operator_diff trace_max_defect true_rank1_x ranked_vector_z min_sampled_rank1_d d_at_rank1_peak'.split())
        for a in r:
            u,p=check(a);w.writerow(u);f.flush();pdf.append(p)
    with open('certificates.json','w') as f:json.dump(pdf,f)
