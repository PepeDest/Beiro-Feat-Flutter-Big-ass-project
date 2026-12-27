# Point 3 of critic D1: k>=0 and S completely monotone in w^2 => Phi>=0. Phi(w)=2 int_0^inf cos(wu) R(u+v) du for each pure delay v.
import numpy as np
from scipy.integrate import quad
Rs={'gauss':lambda t:np.exp(-t*t/2),'matern32':lambda t:(1+t)*np.exp(-t),'matern52':lambda t:(1+t+t*t/3)*np.exp(-t),
    'gauss+OU':lambda t:.5*np.exp(-t*t/2)+.5*np.exp(-.2*t),
    'box (sinc, outside the class)':lambda t:np.sinc(2*t/np.pi),'butter4 (outside)':lambda t:np.exp(-t/2**.5)*(np.cos(t/2**.5)+np.sin(t/2**.5))}
h=.004; u=np.arange(0,60,h)
wt=np.ones(len(u)); wt[0]=.5
W=np.linspace(0,12,150); C=np.cos(np.outer(W,u))*wt*h*2
for n,R in Rs.items():
    m=min((C@R(u+v)).min() for v in (0,.05,.2,.5,1,2,3,5)); print(f'{n:32s} min Phi over delays and w = {m:.2e}')
