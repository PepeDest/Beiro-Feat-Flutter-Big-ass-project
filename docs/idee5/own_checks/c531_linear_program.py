# best causal law-preserving channel for Markov input and random monotone F: exact LP
import numpy as np, itertools, sys, time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
def build(P,T):
    n=len(P); w,v=np.linalg.eig(P.T); pi=np.real(v[:,np.argmax(np.real(w))]); pi/=pi.sum()
    paths=list(itertools.product(range(n),repeat=T)); idx={p:i for i,p in enumerate(paths)}; N=len(paths)
    def pr(p):
        q=pi[p[0]]
        for a,b in zip(p,p[1:]): q*=P[a,b]
        return q
    pp=np.array([pr(p) for p in paths]); keep=[i for i in range(N) if pp[i]>0]; paths=[paths[i] for i in keep]; pp=pp[keep]; N=len(paths); R=[];C=[];D=[];b=[];r=0
    for i in range(N):
        for j in range(N): R.append(r);C.append(i*N+j);D.append(1.)
        b.append(pp[i]);r+=1
    for j in range(N):
        for i in range(N): R.append(r);C.append(i*N+j);D.append(1.)
        b.append(pp[j]);r+=1
    for k in range(1,T):
        # J(path s, prefix s'k) = P(s|s prefix k) * sum over same prefix
        gs={}; 
        for i,p in enumerate(paths): gs.setdefault(p[:k],[]).append(i)
        for pre,L in gs.items():
            tot=pp[L].sum()
            for i in L[:-1]:
                for pre2,L2 in gs.items():
                    c=pp[i]/tot
                    for a in L:
                        for j in L2: R.append(r);C.append(a*N+j);D.append((1. if a==i else 0.)-c)
                    b.append(0.);r+=1
    return paths,pp,coo_matrix((D,(R,C)),shape=(r,N*N)).tocsr(),np.array(b)
def mono(paths,rng,n):
    # random monotone function: sum of random up-set indicators
    X=np.array(paths); f=np.zeros(len(X))
    for _ in range(rng.integers(1,6)):
        t=rng.integers(0,n+1,size=X.shape[1]) ; 
        if rng.random()<.5: f+=rng.exponential()*np.all(X>=np.minimum(t,n-1)*(rng.random(X.shape[1])<.6),axis=1)
        else: f+=rng.exponential()*(X@rng.exponential(size=X.shape[1])>rng.uniform(0,X.shape[1]*(n-1)))
    return f
rng=np.random.default_rng(int(sys.argv[2])); case=sys.argv[1]; T=int(sys.argv[3]); t0=time.time()
worst=-9; cnt=0; ex=None
while time.time()-t0<30:
    if case=='two': a,b_=rng.uniform(0,.5,2); P=np.array([[1-a,a],[b_,1-b_]]); lev=np.array([-1.,1.])
    elif case=='alt': a,b_=rng.uniform(.5,1,2); P=np.array([[1-a,a],[b_,1-b_]]); lev=np.array([-1.,1.])
    else:
        u,d,x,y=rng.uniform(0,.5,4); P=np.array([[1-u,u,0],[x,1-x-y,y],[0,d,1-d]]); lev=np.sort(rng.uniform(-1,1,3))
    paths,pp,A,b=build(P,T); X=np.array(paths); N=len(paths)
    for _ in range(6):
        F=mono(paths,rng,len(P)); s=lev[X[:,-1]]; s=s-pp@s
        V1=np.sum(pp*s*F)
        if abs(V1)<1e-6: continue
        res=linprog(-(np.outer(s,F)).ravel(),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        if res.status!=0: print('status',res.status); continue
        g=(-res.fun-V1)/abs(V1); cnt+=1
        if g>worst: worst=g; ex=(P.round(3).tolist(),lev.round(3).tolist(),V1)
        if time.time()-t0>33: break
print(case,'T',T,'cases',cnt,'max rel gain',worst,ex if worst>1e-6 else '')
