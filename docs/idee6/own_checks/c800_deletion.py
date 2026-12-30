# Scout 800: causal deletion y<=x of an on/off Markov input. Exact dynamic program (state: x_t and the past of y).
# Payoff sum_t E[(x_t-p) F_t(y_1..t)]. Claim: supermodular + order preserving F, a+b<=1 -> the copy is optimal.
import sys, itertools, numpy as np
rng=np.random.default_rng(int(sys.argv[1])); T=6
def best(F,a,b,last):                       # returns copy value, best deletion value
    p=a/(a+b); P={0:(1-a,a),1:(b,1-b)}
    pay=lambda t,x,h: (x-p)*F(h) if (not last or t==T) else 0.
    from functools import lru_cache
    @lru_cache(None)
    def V(t,x,h):                           # x_t=x is seen, h=past of y; choose y_t<=x
        r=[]
        for y in range(x+1):
            g=h+(y,); r.append(pay(t,x,g)+(sum(P[x][z]*V(t+1,z,g) for z in (0,1)) if t<T else 0))
        return max(r)
    c=0.
    for xs in itertools.product((0,1),repeat=T):
        q=(p if xs[0] else 1-p)*np.prod([P[u][v] for u,v in zip(xs,xs[1:])]); c+=q*sum(pay(t,xs[t-1],xs[:t]) for t in range(1,T+1))
    return c,(1-p)*V(1,0,())+p*V(1,1,())
def path(kind):
    w=np.sort(rng.exponential(size=T))[::-1] if rng.random()<.5 else rng.exponential(size=T); n=rng.uniform(1.2,4); K=rng.uniform(.3,1)*w.sum()
    u=lambda h: float(np.dot(w[:len(h)],h[::-1]))
    if kind=='linear': return u
    if kind=='convex': return lambda h:u(h)**n
    if kind=='saturating': return lambda h:u(h)/(K+u(h))
    if kind=='Hill': return lambda h:u(h)**n/(K**n+u(h)**n)
    c={S:rng.exponential()*(rng.random()<.4) for r in range(1,4) for S in itertools.combinations(range(T),r)}
    return lambda h: sum(v for S,v in c.items() if all(i<len(h) and h[-1-i] for i in S))
q=.2; T0=T; T=2; c,v=best(lambda h:float(max(h[-2:])),q,q,True); print('OR example, one read time: copy %.4f, best deletion %.4f (scout: 0.200, 0.222)'%(c,v)); T=T0
for kind in ('linear','convex','AND-polynomial','saturating','Hill'):
    for name,last in (('time sum',False),('one read time',True)):
        g=[]
        for _ in range(60):
            a=rng.uniform(.02,.6); b=rng.uniform(.02,1-a); c,v=best(path(kind),a,b,last); g.append((v-c)/abs(c))
        g=np.array(g); print(f"{kind:15s} {name:14s} gain in {np.mean(g>1e-9)*100:3.0f} % of cases, median {np.median(g)*100:6.2f} %, max {g.max()*100:7.2f} %")
