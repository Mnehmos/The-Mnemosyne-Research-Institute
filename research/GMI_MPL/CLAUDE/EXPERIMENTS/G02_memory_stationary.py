"""G02 — Memory (RESEARCH 04) pp.4-5: stationary law, table, optimum, crossover, horizon.

Stationary joint densities p± of (y, E=±1) for y' = f_E(y),
  f+(y) = a(c-y^2) - 2 mu b y,  f-(y) = -a(c-y^2) - 2 mu b y,  flips at rate k.
Zero total flux: f+ p+ = -f- p- = J ; J'/J = -k(1/f+ + 1/f-).
J is computed (i) by direct quadrature of that ODE and (ii) from the source's closed form;
both are compared. Monte Carlo uses the exact Riccati flow between flips.
"""
import json, sys, time
import numpy as np
from scipy import integrate, optimize

a, b, d = 0.9, 1.1, 1.3
OUT = {}


def roots(mu):
    c = 1 - 2 * mu
    S = np.sqrt((mu * b / a) ** 2 + c) + mu * b / a
    R = c / S
    return c, R, S


def logJ_closed(y, mu, k):
    c, R, S = roots(mu)
    nu = k / (a * (R + S))
    return nu * (np.log(R * R - y * y) - np.log(S * S - y * y))


def logJ_quad(y, mu, k):
    # -k * int_0^y (1/f+ + 1/f-) ds, independent of the closed form
    c = 1 - 2 * mu
    fp = lambda s: a * (c - s * s) - 2 * mu * b * s
    fm = lambda s: -a * (c - s * s) - 2 * mu * b * s
    val, _ = integrate.quad(lambda s: 1 / fp(s) + 1 / fm(s), 0, y, limit=200, epsabs=1e-13, epsrel=1e-13)
    return -k * val


def stationary(mu, k, nmom=9):
    """Return r, I, m_j (j<=nmom-1), mass of E=+1, using y = R tanh w."""
    c, R, S = roots(mu)
    fp = lambda y: a * (R - y) * (S + y)
    fm = lambda y: -a * (R + y) * (S - y)

    def integrand(w, which):
        y = R * np.tanh(w)
        jac = R / np.cosh(w) ** 2
        # log of R^2-y^2 computed stably: R^2 sech^2 w
        nu = k / (a * (R + S))
        lJ = nu * (2 * np.log(R) - 2 * np.log(np.cosh(w)) - np.log(S * S - y * y))
        J = np.exp(lJ)
        # f+ = a(R-y)(S+y), R-y = R(1-tanh w) = R e^{-w}/cosh w
        Rmy = R * np.exp(-w) / np.cosh(w)
        Rpy = R * np.exp(w) / np.cosh(w)
        pp = J / (a * Rmy * (S + y))
        pm = J / (a * Rpy * (S - y))
        return which(y, pp, pm) * jac

    W = 40.0 / max(1e-3, k / (a * (R + S)))  # integrand ~ exp(-2 nu |w|)
    W = min(W, 300.0)

    def Q(which):
        v, _ = integrate.quad(lambda w: integrand(w, which), -W, W, limit=800, epsabs=1e-14, epsrel=1e-12)
        return v

    Z = Q(lambda y, pp, pm: pp + pm)
    mplus = Q(lambda y, pp, pm: pp) / Z
    r = Q(lambda y, pp, pm: y * (pp - pm)) / Z

    def Dz(z):
        z = np.clip(z, -1 + 1e-16, 1 - 1e-16)
        return 0.5 * ((1 + z) * np.log1p(z) + (1 - z) * np.log1p(-z))

    I = Q(lambda y, pp, pm: (pp + pm) * Dz((pp - pm) / (pp + pm))) / Z
    # moments of Zv = E y : m_j = E[(E y)^j] = int y^j (pp + (-1)^j pm)
    mom = [Q(lambda y, pp, pm, j=j: y ** j * (pp + (-1) ** j * pm)) / Z for j in range(nmom)]
    return dict(c=c, R=R, S=S, r=r, I=I, mplus=mplus, mom=mom)


def Dfun(z):
    return 0.5 * ((1 + z) * np.log(1 + z) + (1 - z) * np.log(1 - z))


# ---------- G02a closed form vs quadrature of the flux ODE ----------
chk = []
for mu, k in [(0.01, 0.05), (0.05, 0.2), (0.05, 1.0), (0.2, 1.0)]:
    c, R, S = roots(mu)
    for frac in (0.3, 0.7, 0.95):
        y = frac * R
        chk.append(abs(logJ_closed(y, mu, k) - logJ_closed(0, mu, k) - logJ_quad(y, mu, k)))
OUT['G02a_closed_vs_quad_max_abs_logJ_diff'] = max(chk)

# ---------- G02a table ----------
table_src = [(0.01, 0.05, 1.805220, 0.529015, 0.412263), (0.05, 0.20, 1.579399, 0.352444, 0.260785),
             (0.05, 1.0, 1.293810, 0.089289, 0.059885), (0.20, 1.0, 1.256051, 0.139794, 0.120637)]
rows = []
for mu, k, L0, I0, D0 in table_src:
    s = stationary(mu, k)
    r = s['r']
    M = s['c'] - 2 * (k + mu * b) * r / a
    Lam = b + a * r
    Dv = Dfun(r / np.sqrt(M))
    mom = s['mom']
    # recursion residuals m_{j+1} - [c m_{j-1} - (2 mu b/a + 2k/(ja) 1_odd) m_j]
    resid = [mom[j + 1] - (s['c'] * mom[j - 1] - (2 * mu * b / a + (2 * k / (j * a) if j % 2 else 0)) * mom[j])
             for j in range(1, 8)]
    rows.append(dict(mu=mu, k=k, Lambda=Lam, I=s['I'], D=Dv, src=(L0, I0, D0),
                     dLambda=Lam - L0, dI=s['I'] - I0, dD=Dv - D0,
                     m2_minus_M=mom[2] - M, mass_plus=s['mplus'], odd_moments=[mom[j] for j in (1, 3, 5, 7)],
                     max_recursion_residual=max(abs(x) for x in resid)))
    print(rows[-1], flush=True)
OUT['G02a_table'] = rows

# ---------- G02b Monte Carlo with exact Riccati flow ----------
def mc_r(mu, k, nchain=4000, Tburn=60.0, T=400.0, dt=0.05, seed=1):
    rng = np.random.default_rng(seed)
    c, R, S = roots(mu)
    lam = a * (R + S)

    def flow_plus(y, t):  # exact flow of y' = a(R-y)(S+y)
        K = (S + y) / (R - y) * np.exp(lam * t)
        return (K * R - S) / (K + 1)

    y = np.zeros(nchain)
    E = rng.choice([-1.0, 1.0], nchain)
    acc = np.zeros(nchain)
    nsamp = 0
    t = 0.0
    tflip = rng.exponential(1 / k, nchain)
    total = Tburn + T
    while t < total - 1e-12:
        tnext = t + dt
        rem = np.full(nchain, dt)
        # process flips inside [t, tnext)
        while True:
            hit = tflip < rem
            if not hit.any():
                break
            tau = np.where(hit, tflip, 0.0)
            yp = np.where(E > 0, flow_plus(y, tau), -flow_plus(-y, tau))
            y = np.where(hit, yp, y)
            E = np.where(hit, -E, E)
            rem = np.where(hit, rem - tflip, rem)
            tflip = np.where(hit, rng.exponential(1 / k, nchain), tflip - 0)
        y = np.where(E > 0, flow_plus(y, rem), -flow_plus(-y, rem))
        tflip = tflip - rem
        t = tnext
        if t > Tburn:
            acc += E * y
            nsamp += 1
    per = acc / nsamp
    return per.mean(), per.std(ddof=1) / np.sqrt(nchain)


mcres = []
for (mu, k, *_), row in zip(table_src, rows):
    t0 = time.time()
    m, se = mc_r(mu, k)
    rq = (row['Lambda'] - b) / a
    mcres.append(dict(mu=mu, k=k, r_quad=rq, r_mc=m, se=se, z=(m - rq) / se, sec=round(time.time() - t0, 1)))
    print(mcres[-1], flush=True)
OUT['G02b_mc'] = mcres


# ---------- G02c optimum and crossover ----------
def Lam(mu, k):
    return b + a * stationary(mu, k, nmom=2)['r']


opt = optimize.minimize_scalar(lambda m: -Lam(m, 1.0), bounds=(1e-4, 0.49), method='bounded',
                               options={'xatol': 1e-8})
OUT['G02c_opt_k1'] = dict(mu=opt.x, Lambda=-opt.fun, src=(0.06761, 1.29545))
print(OUT['G02c_opt_k1'], flush=True)


def maxLam(k):
    o = optimize.minimize_scalar(lambda m: -Lam(m, k), bounds=(1e-4, 0.49), method='bounded',
                                 options={'xatol': 1e-9})
    return -o.fun, o.x


kc = optimize.brentq(lambda k: maxLam(k)[0] - d, 0.9, 1.0, xtol=1e-9)
OUT['G02c_crossover'] = dict(k_c=kc, mu_at_kc=maxLam(kc)[1], src=0.96755)
print(OUT['G02c_crossover'], flush=True)

# ---------- G02d info threshold & horizon ----------
rstar = (d - b) / a
r2 = (rows[1]['Lambda'] - b) / a
OUT['G02d'] = dict(D_rstar=Dfun(rstar), src_D_rstar=0.024899,
                   horizon_row2=np.log(r2 / rstar) / (2 * 0.2), src_horizon=2.19,
                   I_exceeds_D_rstar_rows=[row['I'] > Dfun(rstar) for row in rows],
                   necessary_I_bound_holds=[row['I'] >= row['D'] - 1e-12 for row in rows])
print(OUT['G02d'], flush=True)

# ---------- G02f small-c asymptotics ----------
sc = []
for eps in (1e-2, 3e-3, 1e-3):
    mu = 0.5 - eps / 2
    c = 1 - 2 * mu
    s = stationary(mu, 1.0, nmom=2)
    sc.append(dict(c=c, r=s['r'], approx=a * c / (b + 2), ratio=s['r'] / (a * c / (b + 2)), I=s['I']))
OUT['G02f_small_c'] = sc
print(sc, flush=True)

# ---------- G02g mu=0 low-load exponent ----------
OUT['G02g_mu0_exponent'] = dict(b_minus_d=b - d)

json.dump(OUT, open(sys.argv[1] if len(sys.argv) > 1 else 'G02_results.json', 'w'), indent=1, default=float)
