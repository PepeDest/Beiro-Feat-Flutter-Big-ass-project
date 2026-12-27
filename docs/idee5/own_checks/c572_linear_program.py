# sup over causal |H|<=1 of V(H)=int S Re(K H) dw, by an LP over Laguerre/bilinear FIR filters. V(1) is the copy.
import numpy as np, sys
from scipy.optimize import linprog
def gain(K,S,N=24,M=600,A=24,p=1.0):
    th=(np.arange(M)+.5)*np.pi/M; w=p*np.tan(th/2)          # s=iw, z=(p-s)/(p+s)=exp(-i th)
    jac=p/2/np.cos(th/2)**2*np.pi/M
    z=np.exp(-1j*th); Z=z[:,None]**np.arange(N); F=K(1j*w)*S(w)*jac
    c=np.real(F[:,None]*Z).sum(0); rows=[]
    for a in np.arange(A)*2*np.pi/A: rows.append(np.real(np.exp(1j*a)*Z))
    R=np.vstack(rows); r=linprog(-c,A_ub=R,b_ub=np.ones(len(R))*np.cos(np.pi/A),bounds=(None,None),method='highs')
    return -r.fun,c[0]   # polygon is INSIDE the disc: feasible H, so the gain is a lower bound (factor cos(pi/A))
K3=lambda s:1/(s+1)**3; K2=lambda s:1/(s+1)**2; K1=lambda s:1/(s+1); ring=lambda s:1/(s*s+.4*s+1); K23=lambda s:1/((s+1)*(s+2)*(s+5))
Ss={'box':lambda W:(lambda w:(w<W)*1.),'butter4':lambda W:(lambda w:1/(1+(w/W)**4)),'butter8':lambda W:(lambda w:1/(1+(w/W)**8)),'gauss':lambda W:(lambda w:np.exp(-(w/W)**2)),'casc3':lambda W:(lambda w:1/(1+(w/W)**2)**3),'OU':lambda W:(lambda w:1/(1+(w/W)**2))}
which=sys.argv[1]
for n,K in {'K1':K1,'K2':K2,'ring':ring,'cubic':K3,'mixed3':K23}.items():
    for W in (1,2,3,5):
        v,v1=gain(K,Ss[which](W)); print(f'{which:8s}{n:7s}W={W}  sup/V1={v/v1:7.3f}  V1={v1:.4f}')
