# Own check of 704: on/off signal s (flip f), reading x (error q). Is the raw reading the best causal law-keeping recoding
# for each order-preserving pathway F(y_1..T) with payoff E[s_T F]? Claim: yes if f>=q(1-q); below the line a gain can exist.
import sys, itertools, numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
f,q,T,seed=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); rng=np.random.default_rng(seed)
X=list(itertools.product((0,1),repeat=T)); N=len(X); p=np.zeros(N); m=np.zeros(N)
for i,x in enumerate(X):                                  # forward filter: p=law of the reading, m=P(x, s_T=1)
    v=np.array([.5,.5]); e=lambda o: np.array([1-q if o==0 else q, q if o==0 else 1-q]); v=v*e(x[0])
    for o in x[1:]: v=(np.array([[1-f,f],[f,1-f]])@v)*e(o)
    p[i]=v.sum(); m[i]=v[1]/v.sum()
# causal kernels: Q_t(x_1..t ; y_1..t)>=0, marginals consistent: sum over y_t of Q_t = Q_{t-1}*P(x_t|x_1..t-1); law of y_1..T = p
P={(): 1.}; 
for t in range(1,T+1):
    for h in itertools.product((0,1),repeat=t): P[h]=sum(p[i] for i,x in enumerate(X) if x[:t]==h)
idx={}; 
for t in range(1,T+1):
    for h in itertools.product((0,1),repeat=t):
        for g in itertools.product((0,1),repeat=t): idx[h,g]=len(idx)
R=[];C=[];V=[];b=[]
for t in range(1,T+1):
    for h in itertools.product((0,1),repeat=t):
        for g in itertools.product((0,1),repeat=t-1):
            r=len(b); R+=[r,r];C+=[idx[h,g+(0,)],idx[h,g+(1,)]];V+=[1,1]; c=P[h]/P[h[:-1]]
            if t==1: b.append(c)
            else: R.append(r);C.append(idx[h[:-1],g]);V.append(-c); b.append(0)
for g in X:
    r=len(b); b.append(P[g])
    for h in X: R.append(r);C.append(idx[h,g]);V.append(1)
A=coo_matrix((V,(R,C)),shape=(len(b),len(idx))).tocsr(); top=np.array([[idx[h,g] for g in X] for h in X])
E=[(i,j) for i in range(N) for j in range(N) if sum(np.subtract(X[j],X[i]))==1 and all(np.subtract(X[j],X[i])>=0)]
Au=coo_matrix((np.r_[np.ones(len(E)),-np.ones(len(E))],(np.r_[range(len(E)),range(len(E))],np.r_[[i for i,_ in E],[j for _,j in E]])),shape=(len(E),N)).tocsr()
best=0
for _ in range(int(sys.argv[5])):                         # alternate: best coupling for F, best monotone F for the coupling
    F=(np.array(X)@rng.exponential(size=T)>rng.uniform(.2,.9)*T).astype(float)+.01*np.array(X).sum(1)
    for it in range(8):
        c=np.zeros(len(idx)); c[top.ravel()]=np.outer(m,F).ravel(); r=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        J=r.x[top]; w=m@J-m*p; g=w@F
        r2=linprog(-w,A_ub=Au,b_ub=np.zeros(len(E)),bounds=(0,1),method='highs'); F2=r2.x
        if -r2.fun<=g+1e-10 and it: break
        F=F2
    best=max(best,-r2.fun)
print(f"f={f} q={q} T={T} line q(1-q)={q*(1-q):.4f} {'inside' if f>=q*(1-q) else 'OUTSIDE'}: largest gain found {best:.2e}")
