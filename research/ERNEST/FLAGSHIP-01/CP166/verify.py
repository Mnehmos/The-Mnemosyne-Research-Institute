"""CP166: independent explicit-spinor, Ward and CM reduction diagnostics."""
import json
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

I2, I4 = np.eye(2, dtype=complex), np.eye(4, dtype=complex)
S = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
Z = np.zeros((2, 2), dtype=complex)
G = [np.block([[I2, Z], [Z, -I2]])]
G += [np.block([[Z, si], [-si, Z]]) for si in S]
G5 = 1j * G[0] @ G[1] @ G[2] @ G[3]

def slash(q):
    return q[0]*G[0] - np.einsum("i,ijk->jk", q[1:], G[1:])

def norm(q):
    return q[0]**2 - q[1:] @ q[1:]

def amplitudes(M, E, z, phi=0, m=1., a=1.):
    p, k = math.sqrt((E-m)*(E+m)), math.sqrt((E-M)*(E+M))
    pvec = p*np.array([math.sqrt(max(0, 1-z*z))*math.cos(phi),
                       math.sqrt(max(0, 1-z*z))*math.sin(phi), z])
    ks = [np.array([E,0,0,k]), np.array([E,0,0,-k])]
    P = np.r_[E,pvec]
    ps = np.einsum("i,ijk->jk", pvec, S)/(E+m)
    Ubar = math.sqrt(E+m)*np.concatenate([I2, -ps],axis=1)
    V = math.sqrt(E+m)*np.concatenate([-ps, I2],axis=0)
    derivative, exchange = np.zeros((4,4),complex), np.zeros((4,4),complex)
    for i, l in enumerate(ks):
        q = P-l
        propagator = (slash(q)+m*I4)/(norm(q)-m*m)
        derivative += a*a*slash(l)@G5@propagator@slash(ks[1-i])@G5
        exchange += (2*a*m)**2*G5@propagator@G5
    contact = 4*a*a*m*I4
    A = 2*E*E-M*M
    B = -2*pvec+8*m*k*k*pvec[2]*(E*np.array([0,0,1.])-pvec[2]*pvec/(E+m))/(A*A-(2*k*pvec[2])**2)
    C = 4*a*a*m*np.einsum("i,ijk->jk", B, S)
    return Ubar@derivative@V, Ubar@(exchange+contact)@V, C, Ubar@exchange@V

def sq(A):
    return float(np.sum(np.abs(A)**2))

def rate(M,E):
    z,w = leggauss(64)
    avg = sum(wi*sq(amplitudes(M,E,zi)[2])/2 for zi,wi in zip(z,w))
    p = math.sqrt((E-1)*(E+1))
    return avg*p/(32*math.pi*E**3)

def main():
    basis=cm=missing=0.
    rng=np.random.default_rng(166)
    for i in range(500):
        M=.03+1.92*rng.random()
        E=max(1.,M)+.0001+4*rng.random()
        z, phi=rng.uniform(-1,1), rng.uniform(0,2*math.pi)
        d,x,c,b=amplitudes(M,E,z,phi,m=1.,a=.37)
        basis=max(basis,float(np.max(np.abs(d-x))))
        cm=max(cm,float(np.max(np.abs(c-x))))
        missing=max(missing,float(np.max(np.abs(b-x))))
    assert max(basis,cm)<1e-11 and missing>.1
    rows=[]
    for M in [.25,.5,.8,1.]:
        r=M**4/(2-M*M)**2
        for p in [.01,.001,.0001]:
            E=math.hypot(1,p)
            p_actual=math.sqrt((E-1)*(E+1))
            beta=p_actual/E
            obs=rate(M,E)/((4/math.pi)*beta**3)
            target=(2+r*r)/3
            direct=sq(amplitudes(M,E,1.)[2])/(128*p_actual*p_actual)
            rows.append(dict(M=M,p=p,ratio=obs,limit=target,
                             axis_to_transverse=direct,axis_limit=r*r))
            assert abs(obs-target)<3*p*p
            assert abs(direct-r*r)<9*p*p
    axis_error=0.
    for M in [0.,.1,.3,.8,1.,1.7]:
        for E in np.linspace(max(1.,M)+.01,5.,20):
            p2=(E-1)*(E+1)
            k2=(E-M)*(E+M)
            predicted=(M**4/(4*k2+M**4))**2
            observed=sq(amplitudes(M,E,1.)[2])/(128*p2)
            axis_error=max(axis_error,abs(predicted-observed))
    assert axis_error<1e-12
    at_rest=[]
    for M in [1.001,1.1,1.3,1.6,1.9]:
        beta=math.sqrt(1-M**-2)
        obs=rate(M,M)
        expected=4/math.pi*beta**3
        assert abs(obs-expected)<1e-12
        at_rest.append(dict(M=M,beta=beta,rate_coefficient=obs))
    record=dict(random_samples=500,max_spin_amplitude_basis_error=basis,
                max_spin_amplitude_reduction_error=cm,
                max_spin_amplitude_error_without_contact=missing,
                max_exact_axis_law_error=axis_error,endpoint_scan=rows,analytic_rest_replay=at_rest)
    print(json.dumps(record,indent=2))
if __name__=="__main__":
    main()
