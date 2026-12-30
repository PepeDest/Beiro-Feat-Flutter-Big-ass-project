# Check of scout 722: copy optimal for sum_t Cov(s_t,F_t(y_1..t)) iff D(h)=sum_{t>=k} rho^(t-k)[F_t(h,1..1)-F_t(h,0..0)]>=0 for every past h.
# Use: python c722_exact_rule.py docs/idee5/own_checks/c531_linear_program.py SEED   (the first file holds build(P,T))
import sys,time,itertools,numpy as np
from scipy.optimize import linprog
src=open(sys.argv[1]).read().split("rng=np.random")[0]; exec(src)      # build(P,T): exact causal law-keeping couplings
rng=np.random.default_rng(int(sys.argv[2])); T=4; t0=time.time(); tab=np.zeros((2,2),int); near=0; gaps=[]; pointwise_fail_ok=0
while time.time()-t0<35:
    a,b_=rng.uniform(.03,.5,2); P=np.array([[1-a,a],[b_,1-b_]]); rho=1-a-b_; paths,pp,A,b=build(P,T); X=np.array(paths); ms=(a-b_)/(a+b_)
    for _ in range(6):
        sc=rng.uniform(0,2.5)
        F=[{h:rng.normal()+sc*(2*h[-1]-1) for h in itertools.product((0,1),repeat=t)} for t in range(1,T+1)]
        D=[];pw=True
        for k in range(1,T+1):
            for h in itertools.product((0,1),repeat=k-1):
                d=[F[t-1][h+(1,)*(t-k+1)]-F[t-1][h+(0,)*(t-k+1)] for t in range(k,T+1)]; pw&=min(d)>=0
                D.append(sum(rho**i*x for i,x in enumerate(d)))
        W=sum(np.outer(2*X[:,t-1]-1-ms,[F[t-1][p[:t]] for p in paths]) for t in range(1,T+1))
        r=linprog(-W.ravel(),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        if r.status: continue
        g=-r.fun-np.sum(pp*np.diag(W)); m=min(D)
        if abs(m)<1e-6: near+=1; continue
        tab[int(m>0),int(g<1e-9)]+=1; pointwise_fail_ok+=(m>0 and not pw)
print('rows: rule violated / rule holds; columns: gain / no gain\n',tab,'\nrule holds although a single step comparison is negative:',pointwise_fail_ok,'near ties skipped',near)
