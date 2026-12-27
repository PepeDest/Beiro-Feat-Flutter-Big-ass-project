# independent check of 514: full joint Lyapunov equation, no use of V(H)=sum b_j H(l_j)
import numpy as np
from scipy.linalg import solve_discrete_lyapunov as lyap, solve_discrete_are as dare
from scipy.optimize import minimize
rng=np.random.default_rng(3)
def mse(A,B,C,R,poly):        # J = +-Blaschke(poly)(unit innovation), xhat = A xhat + B J
    P=dare(A.T,C.T,B@B.T,np.array([[R]])); Sg=(C@P@C.T)[0,0]+R; L=A@P@C.T/Sg
    sgn,p=poly; m=len(p)
    # all-pass: J = sgn * prod (z^-1 - p)/(1 - p z^-1) (real denominator coefficients d)
    d=np.r_[1.,p]; num=d[::-1]; n=2
    if m: Af=np.vstack([-d[1:],np.eye(m)[:-1]]); Bf=np.eye(m)[:,:1]; Cf=(num[1:]-num[0]*d[1:])[None]; Df=num[0]
    else: Af=np.zeros((0,0));Bf=np.zeros((0,1));Cf=np.zeros((1,0));Df=1.
    # states: x_k, pred_k, f, xhat_{k-1};  e_k=(C(x-pred)+r)/sqrt(S);  J_k=sgn(Cf f+Df e_k); xhat_k=A xhat_{k-1}+B J_k
    c=1/np.sqrt(Sg); N=2*n+m+n; M=np.zeros((N,N)); G=np.zeros((N,2)); E=np.zeros((1,N)); E[0,:n]=c*C; E[0,n:2*n]=-c*C
    M[:n,:n]=A; G[:n,:1]=B; M[n:2*n,n:2*n]=A; M[n:2*n]+=L/c@E; G[n:2*n,1:]=L*np.sqrt(R)
    f=slice(2*n,2*n+m); h=slice(2*n+m,N); M[f,f]=Af; M[f]+=Bf@E; G[f,1:]=Bf*c*np.sqrt(R)
    H=np.zeros((n,N)); H[:,h]=A; H[:,f]=sgn*B@Cf; H+=sgn*Df*B@E; Hr=sgn*Df*B*c*np.sqrt(R); M[h]=H; G[h,1:]=Hr
    X=lyap(M,G@G.T); I=np.zeros((n,N)); I[:,:n]=np.eye(n); D=I-H
    return np.trace(D@X@D.T)+np.sum(Hr**2), np.trace(X[:n,:n]), np.trace(X[h,h])
out=[]
for _ in range(60):
    r,th=rng.uniform(.6,.97),rng.uniform(.2,2.9); Tm=rng.normal(size=(2,2)); A=Tm@(r*np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]]))@np.linalg.inv(Tm)
    B=rng.normal(size=(2,1)); C=rng.normal(size=(1,2)); R=10**rng.uniform(-2,1)
    m0=min(mse(A,B,C,R,(s,[]))[0] for s in (1,-1)); chk=mse(A,B,C,R,(1,[])); assert abs(chk[1]/chk[2]-1)<1e-6
    best=m0
    for s in (1,-1):
        for q in np.linspace(-.98,.98,60): best=min(best,mse(A,B,C,R,(s,[q]))[0])
    out.append(1-best/m0)
out=np.array(out); print('complex-pole systems',len(out),'share with gain>1e-6:',np.mean(out>1e-6),'share >2%:',np.mean(out>.02),'median of gains',np.median(out[out>1e-6]),'max',out.max())
