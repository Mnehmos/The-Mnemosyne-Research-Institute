import numpy as np
from scipy.integrate import quad
mL,mR=np.sqrt(2*(1+np.array([-1,1])*.3*np.tanh(1)**3))
W=np.sqrt(6)*mR
F=lambda m: np.sqrt(W*W-m*m)-m*np.arccos(m/W)
print("masses",mL,mR,"full classical P/T",(mR-mL)/2,"truncated",(F(mL)-F(mR))/np.pi)
for T in [.1,.25,.5,1,2,5,10,100]:
 def p(m): return -T**4/(2*np.pi**2)*quad(lambda x:x*x*np.log(-np.expm1(-np.sqrt(x*x+(m/T)**2))),0,100,epsabs=1e-12)[0]
 print(T,p(mL)-p(mR),(mR*mR-mL*mL)*T*T/24)
