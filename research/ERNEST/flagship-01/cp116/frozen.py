"""Independent one-step scalar CFL check for CP116."""
import math,json
import numpy as np
def test(C,mass_dx=0):
    # Nyquist mode on a uniform periodic mesh, centered scalar Laplacian.
    # Implement actual SSPRK3 and derive its oscillator gain separately.
    B=96
    u=(-1.)**np.arange(B)
    omega=np.sqrt(4+mass_dx**2)
    U=np.array([u,np.zeros_like(u)])
    def rhs(U):
        w,v=U
        return np.array([v,np.roll(w,1)-2*w+np.roll(w,-1)-mass_dx**2*w])
    H1=U+C*rhs(U); H2=.75*U+.25*(H1+C*rhs(H1)); H3=(U+2*(H2+C*rhs(H2)))/3
    num=float(np.linalg.norm(H3[0]+1j*H3[1]/omega)/np.linalg.norm(u))
    g=math.sqrt(1-(omega*C)**4/12+(omega*C)**6/36)
    assert abs(num-g)<1e-13
    return [C,num,g]
if __name__=='__main__':
 print(json.dumps([test(C) for C in (.24,.70,math.sqrt(3)/2,.934,1.1354287,1.1455163,1.1669919,1.27315)],indent=2))
