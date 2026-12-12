"""Free flat spectral comparator for the compact analytic sign-control spinors."""
import csv,numpy as np
from numpy import pi
from scipy.special import roots_legendre
from mixed import Matter,bump
def run(name,pmax,Np,Nr):
    S=Matter(name,220,.005);eta=S.eta
    x,w=roots_legendre(Nr);r=(x+1)*.25;wr=w*.25
    g=S.norm*r*bump(2*r);h=eta*r*g
    xp,wp=roots_legendre(Np);p=(xp+1)*pmax/2;wp*=pmax/2
    Z=p[:,None]*r; pref=np.sqrt(2/pi)
    G=pref*np.sin(Z)@(wr*g);H=pref*(np.cos(Z)-np.sinc(Z/pi))@(wr*h)
    E=np.hypot(1,p);u=np.sqrt((E+1)/(2*E));d=p*u/(E+1)
    P=(u*G+d*H)**2;N=(-d*G+u*H)**2
    direct=4*pi*(wr@(r*r*S.stress(r)[0]))
    return [name,pmax,Np,Nr,wp@P,wp@N,wp@(P+N),2*(wp@(E*(P-N))),direct]
if __name__=='__main__':
    with open('spectrum.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('profile pmax Np Nr positive_weight negative_weight total_weight spectral_energy_pair direct_energy_pair'.split())
        for n in ['analytic030','analytic032']:
            for p,N,R in [(80,380,230),(150,680,300),(320,1050,430)]:
                row=run(n,p,N,R);w.writerow(row);f.flush()
