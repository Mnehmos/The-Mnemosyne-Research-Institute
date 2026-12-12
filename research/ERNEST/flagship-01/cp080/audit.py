"""Exact integer CAR checks and finite-range/error diagnostics for CP080."""
import itertools
import json
import math
import numpy as np

I=np.eye(2,dtype=complex)
sx=np.array([[0,1],[1,0]],complex)
sy=np.array([[0,-1j],[1j,0]],complex)
sz=np.diag([1.,-1.])
eps=np.array([[0,1],[-1,0]],complex)
sig=[I,-sx,-sy,-sz]
metric=[1,-1,-1,-1]
Z=np.zeros((2,2))
gamma=[np.block([[Z,I],[I,Z]])]+[np.block([[Z,s],[-s,Z]]) for s in (sx,sy,sz)]
g5=np.diag([-1,-1,1,1])

def act(word, x):
    coef=1
    for create,i in word[::-1]:
        bit=1<<i
        if bool(x&bit)==bool(create):
            return 0,0
        coef*=(-1)**((x&(bit-1)).bit_count())
        x^=bit
    return x,coef

def matrix(terms, states):
    lookup={b:i for i,b in enumerate(states)}
    out=np.zeros((len(states),len(states)),complex)
    for w,z in terms:
        if z:
            for i,x in enumerate(states):
                y,c=act(w,x)
                if c: out[lookup[y],i]+=z*c
    return out

def currents(d):
    return [[(2*a+i,2*a+j,s[i,j]) for a in range(d) for i,j in itertools.product(range(2),repeat=2)
             if s[i,j]] for s in sig]

def normal_square(J):
    for eta, comp in zip(metric,J):
        for p,q,u in comp:
            for r,s,v in comp:
                yield ((1,p),(1,r),(0,q),(0,s)),-eta*u*v

def pairs(d):
    for a in range(d):
        for b in range(a,d):
            yield [(((0,2*a),(0,2*b+1)),1),(((0,2*a+1),(0,2*b)),-1)],(1 if a==b else 2)

def pair_square(d):
    for pair,w in pairs(d):
        for a,c in pair:
            for b,e in pair:
                yield tuple((1,i) for _,i in a[::-1])+b,2*w*c*e

def axial_current_check():
    # Dirac field Psi=(L, eps Rconj^dagger). Reorder right bracket.
    for a,gm in enumerate(gamma):
        g=gamma[0]@gm@g5
        assert np.array_equal(g[:2,:2],-sig[a])
        assert np.array_equal(-(eps.conj().T@g[2:,2:]@eps).T,-sig[a])
        assert not np.any(g[:2,2:])
    # Matching wrong Proca sign must fail even on the two-particle subspace.
    return True

def main():
    result={'dirac_axial_is_minus_sum_Weyl_currents':axial_current_check(),'car':[],'ranges':[]}
    for d in [1,2,3,4,6]:
        states=list(range(2**(2*d))) if d<=4 else [(1<<i)+(1<<j) for i,j in itertools.combinations(range(2*d),2)]
        A=matrix(normal_square(currents(d)),states)
        B=matrix(pair_square(d),states)
        assert np.array_equal(A,B)
        # Restrict to two-particle block; its rank is precisely dim Sym^2.
        idx=[i for i,x in enumerate(states) if x.bit_count()==2]
        B2=B[np.ix_(idx,idx)]
        spec=np.linalg.eigvalsh(B2)
        rank=int(np.sum(spec>1e-10))
        assert rank==d*(d+1)//2
        assert np.max(np.abs(spec-np.r_[np.zeros(len(idx)-rank),np.full(rank,8.)]))<1e-12
        # Removing mixed scalars is tested on the two-flavor/opposite-spin state.
        mixed_diagonal=None
        if d>1:
            i=states.index(9) # chi_0 up and chi_1 down
            mixed_diagonal=float(A[i,i].real)
            assert mixed_diagonal==4.0
        assert np.linalg.norm(A+B)>0
        result['car'].append(dict(weyl_flavors=d,states_checked=len(states),
                                  two_particle_rank=rank,
                                  opposite_spin_mixed_diagonal=mixed_diagonal))
    E=.65
    for M in [1.35,2.,4.,6.,12.,24.]:
        # Q= (2E,Px,Py,0), so k_+ Q = k_- Q = 2E.
        for p in [0.,1.2]:
            s=(2*E)**2-p*p
            enhancement=1/(1-s/M**2)
            coeff=2*(2*E/M)**2*enhancement**2
            result['ranges'].append(dict(M=M, pair_p=p, invariant=s,
                 tree_amplitude_over_contact=enhancement,
                 scalar_Tkk_over_local_interaction_magnitude=coeff))
    for x in result['ranges']:
        s,M=x['invariant'],x['M']
        assert abs((M*M-s)*x['tree_amplitude_over_contact']-M*M)<1e-11
    result['mass_for_1_percent_amplitude_bound_at_pair_at_rest']=2*E*math.sqrt(101)
    s=(2*E)**2
    G=.01 # N=1, with Lambda as unit
    a=3*G/(16*math.pi)
    x=(s+math.sqrt(s*s+4*s/a))/2
    result['amplitude_vs_single_yukawa_proxy']=dict(G=G,match_mass=math.sqrt(x),
        minimax=a*x,proxy_at_1_percent_amplitude=a*101*s,lower_bound=math.sqrt(a*s))
    assert abs(a*x-s/(x-s))<1e-14
    return result
if __name__=='__main__':print(json.dumps(main(),indent=2))
