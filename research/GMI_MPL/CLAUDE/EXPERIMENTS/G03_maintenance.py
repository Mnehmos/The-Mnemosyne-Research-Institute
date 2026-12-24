"""G03 — Maintenance (RESEARCH 03): threshold theorem, two-species, robustness, ring, finite N."""
import json, sys, time
import numpy as np
from scipy.integrate import solve_ivp

rng = np.random.default_rng(20261224)
OUT = {}


def perron(A):
    w, V = np.linalg.eig(A)
    i = np.argmax(w.real)
    p = np.abs(V[:, i].real)
    return w[i].real, p / p.sum()


def rhs(t, x, A, d):
    s = 1 - x.sum()
    return (s * A - d * np.eye(len(x))) @ x


def random_irreducible(n):
    while True:
        A = rng.exponential(1.0, (n, n)) * (rng.random((n, n)) < 0.5)
        # add a Hamiltonian cycle to guarantee strong connectivity
        perm = rng.permutation(n)
        for i in range(n):
            A[perm[(i + 1) % n], perm[i]] += rng.exponential(1.0)
        M = (A > 0).astype(float) + np.eye(n)
        if (np.linalg.matrix_power(M, n - 1) > 0).all():
            return A


# ---------- G03a ----------
fails, cases, near = 0, 0, []
worst = 0.0
for trial in range(300):
    n = int(rng.integers(2, 7))
    A = random_irreducible(n)
    rho, p = perron(A)
    d = rho * rng.choice([0.3, 0.6, 0.9, 1.1, 1.5, 0.99, 1.01])
    x0 = rng.random(n); x0 = 0.5 * x0 / x0.sum()
    if trial % 3 == 0:  # one-species seed
        x0 = np.zeros(n); x0[rng.integers(n)] = 1e-3
    T = 400.0 / abs(rho - d) if abs(rho - d) > 0.05 * rho else 4000.0 / rho
    sol = solve_ivp(rhs, (0, T), x0, args=(A, d), rtol=1e-10, atol=1e-14, method='LSODA')
    xT = sol.y[:, -1]
    target = (1 - d / rho) * p if rho > d else np.zeros(n)
    err = np.abs(xT - target).max()
    nearthr = abs(rho - d) < 0.05 * rho
    tol = 1e-6 if not nearthr else 5e-2
    cases += 1
    if err > tol:
        fails += 1
    if nearthr:
        near.append(err)
    else:
        worst = max(worst, err)
OUT['G03a'] = dict(cases=cases, fails=fails, worst_err_away_from_threshold=worst,
                   near_threshold_cases=len(near), near_threshold_max_err=max(near) if near else None)
print('G03a', OUT['G03a'], flush=True)

# ---------- G03b two species ----------
res = []
for a_, b_, d in [(2, 2, 1.9), (2, 2, 2.1), (4, 1, 1.95), (4, 1, 2.05), (9, 1, 3.0)]:
    A = np.array([[0, a_], [b_, 0]], float)
    rho, p = perron(A)
    sol = solve_ivp(rhs, (0, 4000), [0.01, 0.0], args=(A, d), rtol=1e-10, atol=1e-14, method='LSODA')
    res.append(dict(a=a_, b=b_, d=d, ab_gt_d2=a_ * b_ > d * d, rho=rho, persist=sol.y[:, -1].sum() > 1e-6,
                    final=sol.y[:, -1].sum()))
A1 = np.array([[0, 2.0], [0, 0]])
OUT['G03b'] = dict(cases=res, agree=all(r['ab_gt_d2'] == r['persist'] for r in res),
                   link_removed_A2_is_zero=bool((A1 @ A1 == 0).all()))
print('G03b', OUT['G03b'], flush=True)

# ---------- G03c robustness ----------
viol, eqerr = 0, 0.0
for trial in range(2000):
    n = int(rng.integers(2, 7)); A = random_irreducible(n); rho, _ = perron(A)
    eps = rng.random() * 0.9
    Ap = A * (1 - eps + eps * rng.random(A.shape)) * (A > 0)
    # surviving rates >= (1-eps) nominal; added links allowed too
    Ap += (A == 0) * rng.exponential(0.3, A.shape) * (rng.random(A.shape) < 0.2)
    rp, _ = perron(Ap)
    if rp < (1 - eps) * rho * (1 - 1e-12):
        viol += 1
    eqerr = max(eqerr, abs(perron((1 - eps) * A)[0] - (1 - eps) * rho) / rho)
OUT['G03c'] = dict(trials=2000, violations=viol, uniform_scaling_equality_relerr=eqerr)
print('G03c', OUT['G03c'], flush=True)


# ---------- G03d ring ----------
def ring(a_, b_):
    n = len(a_); A = np.zeros((n, n))
    for i in range(n):
        A[(i + 1) % n, i] += a_[i]   # production of i+1 catalysed by i  (rate from i to i+1)
        A[i, (i + 1) % n] += b_[i]   # back: production of i catalysed by i+1
    return A


viol, eqmax, neqmin, symerr = 0, 0.0, np.inf, 0
for trial in range(3000):
    n = int(rng.integers(3, 9))
    a_ = rng.exponential(1, n); b_ = rng.exponential(1, n)
    mode = trial % 3
    if mode == 1:  # equal pair products
        P0 = rng.exponential(1); b_ = P0 / a_
    A = ring(a_, b_); rho, _ = perron(A)
    al, be = np.prod(a_) ** (1 / n), np.prod(b_) ** (1 / n)
    L = np.log(np.prod(a_ / b_))
    bound = al + be
    assert abs(bound - 2 * np.sqrt(al * be) * np.cosh(L / (2 * n))) < 1e-9 * bound
    gap = (rho - bound) / bound
    if gap < -1e-10:
        viol += 1
    if mode == 1:
        eqmax = max(eqmax, abs(gap))
    else:
        neqmin = min(neqmin, gap)
    # symmetrisability: D A symmetric with D diag >0 iff L=0 ; test L=0 case
    if mode == 2:
        b_ = a_ * np.exp(rng.normal(0, 1, n)); b_[-1] = np.prod(a_) / np.prod(b_[:-1])  # forces L=0
        A = ring(a_, b_)
        w = np.ones(n)
        for i in range(n - 1):
            # (D A)_{i+1,i} = w_{i+1} a_i must equal (D A)_{i,i+1} = w_i b_i
            w[i + 1] = w[i] * b_[i] / a_[i]
        DA = np.diag(w) @ A
        symerr = max(symerr, np.abs(DA - DA.T).max() / np.abs(DA).max())
examples = {}
for name, (ai, bi) in {'(1,1)': (1, 1), '(3,1/3)': (3, 1 / 3), '(5/3,5/3)': (5 / 3, 5 / 3)}.items():
    examples[name] = perron(ring([ai] * 3, [bi] * 3))[0]
OUT['G03d'] = dict(trials=3000, violations=viol, equal_products_max_relgap=eqmax,
                   unequal_products_min_relgap=neqmin, L0_symmetrisation_relerr=symerr,
                   d52_examples=examples, src=dict(zip(examples, [2, 10 / 3, 10 / 3])))
print('G03d', OUT['G03d'], flush=True)


# ---------- G03e finite N ----------
def gillespie(A, d, N, n0, maxjumps, rng):
    n = np.array(n0, int); jumps = 0; t = 0.0
    m = n.sum()
    while m > 0 and jumps < maxjumps:
        nS = N - m
        birth = (A @ n) * nS / N
        loss = d * n
        rates = np.concatenate([birth, loss]); R = rates.sum()
        t += rng.exponential(1 / R)
        k = rng.choice(len(rates), p=rates / R)
        if k < len(n):
            n[k] += 1
        else:
            n[k - len(n)] -= 1
        jumps += 1; m = n.sum()
    return m == 0, jumps, t


fin = []
for N, d, A in [(6, 1.0, np.array([[0, 3.0], [3.0, 0]])), (10, 1.0, np.array([[0, 2.0], [2.0, 0]])),
                (8, 2.0, np.array([[0.5, 3.0], [2.0, 0.5]]))]:
    C = A.sum(axis=0).max(); q = d / (d + C)
    nrun = 4000; ext, J, Tt = [], [], []
    for _ in range(nrun):
        e, j, t = gillespie(A, d, N, [N // 2, N - N // 2], 10 ** 7, rng)
        ext.append(e); J.append(j); Tt.append(t)
    J = np.array(J); Tt = np.array(Tt)
    checks = []
    for kk in (1, 2, 5, 10, 50):
        emp = np.mean(J > kk * N); bnd = (1 - q ** N) ** kk
        checks.append(dict(k=kk, empirical=emp, bound=bnd, ok=emp <= bnd + 3 * np.sqrt(bnd * (1 - bnd) / nrun) + 1e-12))
    fin.append(dict(N=N, d=d, rho=perron(A)[0], all_extinct=all(ext), mean_tau=Tt.mean(),
                    tau_bound=N / (d * q ** N), looseness=N / (d * q ** N) / Tt.mean(), survival_checks=checks))
    print('G03e', fin[-1], flush=True)
OUT['G03e'] = fin
json.dump(OUT, open(sys.argv[1], 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
