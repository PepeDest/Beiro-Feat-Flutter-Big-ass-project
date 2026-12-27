# (a) two levels: only the step rule F(h,1..1)>=F(h,0..0) holds, F is NOT monotone. (b) general stochastically monotone 3-level chains (not birth-death)
import sys,re
src=open(sys.argv[2]).read().split("rng=np.random")[0]; exec(src)
rng=np.random.default_rng(7); case=sys.argv[1]; t0=time.time(); worst=-9; cnt=0; nonmono=0
while time.time()-t0<28:
    if case=='step':
        T=4; a,b_=rng.uniform(0,.5,2); P=np.array([[1-a,a],[b_,1-b_]]); lev=np.array([-1.,1.])
    else:
        T=3; R=np.sort(rng.random((3,2)),axis=0)[::-1]; R=np.sort(R,axis=1)  # cdf rows, decreasing down the rows
        P=np.c_[R[:,0],R[:,1]-R[:,0],1-R[:,1]]; lev=np.sort(rng.uniform(-1,1,3))
        if not (np.all(np.diff(R,axis=0)<=1e-12)): continue
    paths,pp,A,b=build(P,T); X=np.array(paths); s=lev[X[:,-1]]; s=s-pp@s; ix={p:i for i,p in enumerate(paths)}
    for _ in range(8):
        if case=='step':
            F=rng.normal(size=len(paths))
            ok=False
            for it in range(60):
                bad=0
                for k in range(T):
                    for h in itertools.product((0,1),repeat=k):
                        i,j=ix[h+(1,)*(T-k)],ix[h+(0,)*(T-k)]
                        if F[i]<F[j]: F[i],F[j]=F[j],F[i]; bad+=1
                if not bad: ok=True;break
            if not ok: continue
            nonmono+=any(F[ix[p[:k]+(1,)+p[k+1:]]]<F[ix[p]]-1e-9 for p in paths for k in range(T) if p[k]==0)
        else: F=mono(paths,rng,3)
        r=linprog(-(np.outer(s,F)).ravel(),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        if r.status!=0: continue
        worst=max(worst,(-r.fun-np.sum(pp*s*F))/(np.abs(F).max()+1e-9)); cnt+=1
print(case,'cases',cnt,'of them F not monotone',nonmono,'largest gain / max|F|',worst)
