# Independent checks of manuscript (Paper I) Sections 2-5 and the proof-guide packet.
import json, mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 30
out = {}
# Sec 2: two-point determinant
a1, a2 = mp.mpf(1)/10, mp.mpf(3)/10
ratio = (a1+a2)**2/(4*a1*a2)*mp.e**(-(a1-a2)**2)
out['sec2_K12sq_over_K11K22'] = str(ratio)
# Sec 3: box packets
Ka = lambda a, ap: (a+ap)*mp.sqrt(a*ap)*mp.e**(-(a-ap)**2/2)
I1, I2, d = (mp.mpf('0.099'), mp.mpf('0.101')), (mp.mpf('0.299'), mp.mpf('0.301')), mp.mpf('0.002')
def box(Ii, Ij): return mp.quad(lambda a: mp.quad(lambda ap: Ka(a, ap), Ij), Ii)
L = mp.quad(lambda s: mp.quad(lambda t: mp.e**(-(s-t)**2/2), [0, 1]), [0, 1])
pref = L/(4*mp.pi**2*d)
M11, M22, M12 = pref*box(I1, I1), pref*box(I2, I2), pref*box(I1, I2)
Q = (9*M11 + M22 - 6*M12)/10
D = 9*2*mp.mpf('0.101')**2 + 2*mp.mpf('0.301')**2 - 6*mp.mpf('0.398')*mp.mpf('0.172')*(1-mp.mpf('0.202')**2/2)
out.update(L=str(L), M11=str(M11), M22=str(M22), M12=str(M12), Q=str(Q), D=str(D),
           Q_bound_dLD=str(d*L*D/(40*mp.pi**2)), Q_bound_dD=str(d*D/(80*mp.pi**2)),
           min_eig=str(min(mp.eig(mp.matrix([[M11, M12], [M12, M22]]))[0], key=lambda z: mp.re(z))),
           benchmark=str(-1/(96*mp.pi**3)), N8192_bound=str(8192*d*D/(80*mp.pi**2)), N8192_quad=str(8192*Q))
# Sec 5: two-electron certificate in exact rationals
l, r, Lb = Fr(1, 100), Fr(5, 4), 20
c = {1: Fr(1), 2: Fr(-11, 4), 3: Fr(67, 40)}
J = lambda n: (r**(n+1) - l**(n+1))/(n+1)
D0 = sum(c[i]*c[j]*J(i+j-1) for i in c for j in c)
from math import comb, factorial
A12 = Fr(0)
for i in c:
    for j in c:
        for k in range(13):
            s = sum(comb(2*k, dd)*(-1)**dd*J(i+2*k-dd+1)*J(j+dd) for dd in range(2*k+1))
            A12 += c[i]*c[j]*Fr((-1)**k, 2**k*factorial(k))*s
A12 /= D0
Qs = r + Fr(11, 4)*r**2 + Fr(67, 40)*r**3
tstar = (r-l)**2/2
err = (r-l)**2*(2*r)*Qs**2*tstar**13/(factorial(13)*D0)
B0low = 2*sum(Fr((-1)**j*3**(2*j+1), 2**j*factorial(j)*(2*j+1)) for j in range(20)) - Fr(1, 10)
qf = lambda x: x - Fr(11, 4)*x**2 + Fr(67, 40)*x**3
A0 = mp.quad(lambda x: mp.quad(lambda y: float(qf(Fr(1)))*0 + (x-mp.mpf(11)/4*x**2+mp.mpf(67)/40*x**3)*(y-mp.mpf(11)/4*y**2+mp.mpf(67)/40*y**3)*(x+y)*mp.e**(-(x-y)**2/2), [0.01, 1.25]), [0.01, 1.25])/float(D0)
B0 = 2*mp.quad(lambda z: (1-z/20)*mp.e**(-z**2/2), [0, 20])
# certified ratio: -48 pi A0 B0 >= 48*3.14*(-(A12+err))*B0low
cert = 48*Fr(314, 100)*(-(A12+err))*B0low
out.update(D0=str(D0), A12=float(A12), A12_err_bound=float(err), A0_quad=str(A0), B0_quad=str(B0), B0_low=float(B0low),
           certified_ratio_lower=float(cert), ratio_quad=str(-48*mp.pi*A0*B0))
# Proof-guide alternative packet (Paper I page): amplitude 2/sqrt a on [0.05,0.15], -1/sqrt a on [0.35,0.45], unit b interval
phi = lambda a: 2 if 0.05 <= a <= 0.15 else (-1 if 0.35 <= a <= 0.45 else 0)
Ia, Ja = [0.05, 0.15], [0.35, 0.45]
G = lambda a, ap: (a+ap)*mp.e**(-(a-ap)**2/2)
num = 4*mp.quad(G, Ia, Ia) + mp.quad(G, Ja, Ja) - 4*mp.quad(G, Ia, Ja)
norm2 = 4*mp.log(3) + mp.log(mp.mpf(9)/7)
Qg = num*L/(4*mp.pi**2*norm2)
out.update(guide_norm2=str(norm2), guide_Q=str(Qg), guide_Q_bound=str(-mp.mpf('0.0024')*mp.mpf(0.5)/(4*mp.pi**2*5)),
           guide_64copies=str(64*Qg))
json.dump(out, open('v1_manuscript.json', 'w'), indent=1)
for k, v in out.items(): print(k, v)
# Correction: the printed A12 finite sum covers only the x-part of (x+y); by symmetry the true value is twice it.
A12true = 2*A12
cert2 = 48*Fr(314, 100)*(-(A12true+err))*B0low
out.update(A12_printed_formula=float(A12), A12_times2=float(A12true), certified_ratio_lower_corrected=float(cert2),
           exceeds_1_3071=bool(cert2 > Fr(13071, 10000)))
json.dump(out, open('v1_manuscript.json', 'w'), indent=1)
print('A12x2', float(A12true), 'cert', float(cert2), cert2 > Fr(13071, 10000))
