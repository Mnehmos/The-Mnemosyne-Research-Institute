"""X025 (S007): noise of the omnidirectional states. For each price mu the quasi-free state P = 1(T_nu + mu H < 0) at weighting (m1=0, m2);
covariance C_ij = Tr(X_i P X_j (1-P)) of X = (S_vv, S_uu, S_uv, H) summed over sectors, so Var T_kk(c) = w(c)^T C w(c),
w(c) = ((1+c)^2, (1-c)^2, 4(1-c^2), 0). Vacuum covariance with P = P_-. Check: Var T_nu = mu^2 Var H (K016).
Env XL (transverse width), XM2 (comma list of m2 per mu, optional). Usage: XL=... python3 x025_omni_noise.py OUT.json"""
import os, sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
from x022_full_tensor import kern, C3
G = (8.0, 20.0, 20, 40); L = float(os.environ.get('XL', '1'))
MUS = [3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]
M2 = [float(x) for x in os.environ['XM2'].split(',')] if 'XM2' in os.environ else [1/3]*len(MUS)
aa, bb, ww = X.grid(*G); pos = aa > 0; ee = aa + bb; vac = np.diag((~pos).astype(float))
mv = np.sqrt(2*np.abs(aa)*ww); mu_ = np.sign(aa)*np.sqrt(2*np.abs(bb)*ww)
Sa = np.add.outer(aa, aa)/2; Sb = np.add.outer(bb, bb)/2
Kc = {m: kern(aa, bb, m, L) for m in range(14)}
sectors = [(0, 1, 2)] + [(n, n-1, 2) for n in range(1, 13)] + [(n, n+1, 2) for n in range(1, 13)]
def mats(n, m):
    vv = C3*Sa*Kc[n]*np.outer(mv, mv); uu = C3*Sb*Kc[m]*np.outer(mu_, mu_)
    uv = 0.5*(C3*Sb*Kc[n]*np.outer(mv, mv) + C3*Sa*Kc[m]*np.outer(mu_, mu_)); return [vv, uu, uv, np.diag(ee)]
def cov(Xs, P):
    Q = np.eye(len(P)) - P; Y = [P@x@Q for x in Xs]
    return np.array([[float(np.sum(Y[i]*Xs[j].T)) for j in range(4)] for i in range(4)])   # Tr(X_i P X_j Q)
def run(mu, m2):
    A, B, Cc = 1+m2, 1+m2, 4*(1-m2); mean = np.zeros(4); Cs = np.zeros((4, 4)); C0 = np.zeros((4, 4))
    for (n, m, mult) in sectors:
        Xs = mats(n, m); T = A*Xs[0] + B*Xs[1] + Cc*Xs[2]
        lam, Vv = np.linalg.eigh(T + mu*Xs[3]); Vo = Vv[:, lam < 0]; P = Vo@Vo.T
        mean += mult*np.array([float(np.sum(x*(P - vac))) for x in Xs])
        Cs += mult*cov(Xs, P); C0 += mult*cov(Xs, vac)
    Cs = 0.5*(Cs + Cs.T); C0 = 0.5*(C0 + C0.T)
    th = np.linspace(-1, 1, 41); W = np.stack([(1+th)**2, (1-th)**2, 4*(1-th**2), 0*th], 1)
    tk = W@mean; sd = np.sqrt(np.einsum('ci,ij,cj->c', W, Cs, W)); sd0 = np.sqrt(np.einsum('ci,ij,cj->c', W, C0, W))
    wn = np.array([A, B, Cc, 0.0]); varTnu = float(wn@Cs@wn); varH = float(Cs[3, 3])
    snr = np.abs(tk)/sd; neg = tk < 0
    return dict(mu=mu, m2=m2, E=float(mean[3]), vv=mean[0], uu=mean[1], uv=mean[2], Tkk_max=float(tk.max()), Tkk_min=float(tk.min()),
                snr_worst=float(snr[neg].min()) if neg.all() else None, all_negative=bool(neg.all()),
                sigma_range=[float(sd.min()), float(sd.max())], sigma0_range=[float(sd0.min()), float(sd0.max())],
                max_sigma_over_sigma0=float((sd/sd0).max()), K016_check=[varTnu, mu*mu*varH],
                profile=dict(c=th[::5].tolist(), Tkk=tk[::5].tolist(), sigma=sd[::5].tolist(), sigma0=sd0[::5].tolist()))
if __name__ == '__main__':
    out = dict(grid=G, L=L, rows=[])
    for mu, m2 in zip(MUS, M2):
        t0 = time.time(); r = run(mu, m2); r['sec'] = round(time.time()-t0, 1); out['rows'].append(r)
        print({k: v for k, v in r.items() if k != 'profile'}, flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
