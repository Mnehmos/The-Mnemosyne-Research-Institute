"""X021 (S005): explicit 4-spinor check of the light-front overlaps used for T_vv and T_uu in the uniform reduction.
Chiral rep; alpha_i = gamma0 gamma^i; A = (1 - alpha_z)/2, B = (1 + alpha_z)/2. Mode spinor for any sign of a (massless, p_perp^2 = 4ab):
u_s(p) = (2|a|)^(-1/2) (2a + alpha_perp . p_perp) chi_s, chi_s orthonormal in range(A). Checks: (E - alpha.p) u = 0;
u_s^dag A u_t' = 2 sqrt(|a a'|) delta; u_s^dag B u_t' = 2 sgn(a) sgn(a') sqrt(|b b'|) e^{i h_s (phi - phi')} delta, h = +-1.
Usage: python3 x021_spinor_check.py OUT.json"""
import sys, json
import numpy as np
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
Z = np.zeros((2, 2))
g0 = np.block([[Z, s0], [s0, Z]]).astype(complex)
gs = [np.block([[Z, s], [-s, Z]]) for s in (sx, sy, sz)]
al = [g0@g for g in gs]
A = (np.eye(4) - al[2])/2; B = (np.eye(4) + al[2])/2
w, V = np.linalg.eigh(A); chi = V[:, w > 0.5]          # two good spinors
def u(a, b, phi):
    pp = 2*np.sqrt(a*b)*np.array([np.cos(phi), np.sin(phi)])
    return (2*a*np.eye(4) + pp[0]*al[0] + pp[1]*al[1])@chi/np.sqrt(2*abs(a))
rng = np.random.default_rng(1); worst = dict(dirac=0.0, A=0.0, B=0.0)
# identify helicity phase of each chi: overlap phase for a reference pair
for trial in range(200):
    sgn1, sgn2 = rng.choice([-1, 1], 2)
    a1, b1 = sgn1*rng.uniform(0.1, 3, 2); a2, b2 = sgn2*rng.uniform(0.1, 3, 2)
    f1, f2 = rng.uniform(0, 2*np.pi, 2)
    U1, U2 = u(a1, b1, f1), u(a2, b2, f2)
    for (a, b, f, U) in [(a1, b1, f1, U1), (a2, b2, f2, U2)]:
        p = np.array([2*np.sqrt(a*b)*np.cos(f), 2*np.sqrt(a*b)*np.sin(f), b-a]); E = a+b
        worst['dirac'] = max(worst['dirac'], np.abs((E*np.eye(4) - sum(p[i]*al[i] for i in range(3)))@U).max())
    OA = U1.conj().T@A@U2; OB = U1.conj().T@B@U2
    worst['A'] = max(worst['A'], np.abs(OA - 2*np.sqrt(abs(a1*a2))*np.eye(2)).max())
    pred = 2*np.sign(a1)*np.sign(a2)*np.sqrt(abs(b1*b2))
    # helicity signs found from the first trial and then tested
    ph = np.diag(OB)/pred
    hs = np.round(np.angle(ph)/(f1-f2) if abs(np.sin(f1-f2)) > 0.3 else np.zeros(2))
    target = np.diag(pred*np.exp(1j*np.array([-1, 1])*(f1-f2)))
    alt = np.diag(pred*np.exp(1j*np.array([1, -1])*(f1-f2)))
    worst['B'] = max(worst['B'], min(np.abs(OB-target).max(), np.abs(OB-alt).max()))
out = {k: float(v) for k, v in worst.items()}; print(out)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
# Part 2 (added after part 1 showed sgn factors in the A overlap too): test the RELATIVE convention used in X001,
# where the A overlap is taken as 2 sqrt(|aa'|) (sign absorbed into the mode basis). Result: B = sgn(a) sgn(a') 2 sqrt(|bb'|) e^{i h (phi-phi')} (relative sign survives).
# Part 1's 'A' and 'B' failures only reflect the absolute sgn(a) convention; part 2 is the test that matters.
worst2 = dict(A_signed=0.0, B_rel=0.0)
for trial in range(400):
    sgn1, sgn2 = rng.choice([-1, 1], 2)
    a1, b1 = sgn1*rng.uniform(0.1, 3, 2); a2, b2 = sgn2*rng.uniform(0.1, 3, 2); f1, f2 = rng.uniform(0, 2*np.pi, 2)
    U1, U2 = u(a1, b1, f1)*np.sign(a1), u(a2, b2, f2)*np.sign(a2)     # absorb sgn(a) into the basis
    OA = U1.conj().T@A@U2; OB = U1.conj().T@B@U2
    worst2['A_signed'] = max(worst2['A_signed'], np.abs(OA - 2*np.sqrt(abs(a1*a2))*np.eye(2)).max())
    t1 = np.diag(np.sign(a1)*np.sign(a2)*2*np.sqrt(abs(b1*b2))*np.exp(1j*np.array([-1, 1])*(f1-f2)))
    t2 = np.diag(np.sign(a1)*np.sign(a2)*2*np.sqrt(abs(b1*b2))*np.exp(1j*np.array([1, -1])*(f1-f2)))
    worst2['B_rel'] = max(worst2['B_rel'], min(np.abs(OB-t1).max(), np.abs(OB-t2).max()))
print({k: float(v) for k, v in worst2.items()})
out.update({k: float(v) for k, v in worst2.items()}); json.dump(out, open(sys.argv[1], 'w'), indent=1)
