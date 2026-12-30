# Continuous-time check of critic E1's identity: E int (s-s') y(s') dt = - E sum D(past) over switches of s' into disagreement.
# Nonlinear adapting pathway: w' = k (s'-w), y = tanh(c (s' - beta w - th)). Exact event times (no time grid for the signal).
import sys, numpy as np
rng=np.random.default_rng(int(sys.argv[1])); beta=float(sys.argv[2])
a,b,k,c,th=.5,.8,1.3,3.,.1; L=a+b; p=a/L
y=lambda s,w: np.tanh(c*(s-beta*w-th))
gx,gw=np.polynomial.legendre.leggauss(12); gx=(gx+1)/2; gw=gw/2
tau=np.linspace(0,25,20001); W=np.linspace(0,1,201); dt=tau[1]
def disc(s): 
    f=y(s,s+(W[:,None]-s)*np.exp(-k*tau))*np.exp(-L*tau); return dt*(f.sum(1)-.5*(f[:,0]+f[:,-1]))
Dg=disc(1)-disc(0); D=lambda w: np.interp(w,W,Dg)
n=40000; T=60.; s=(rng.random(n)<p).astype(int); q=s.copy(); w=rng.random(n); t=np.zeros(n); lhs=np.zeros(n); rhs=np.zeros(n); mism=0.
burn=10.
e=lambda st: np.where(st==0,.6*a,.6*b)            # rate of separate switches while the two agree
act=np.arange(n)
while len(act):
    S=s[act];Q=q[act];w0=w[act]; ag=S==Q; r=np.where(S==0,a,b); rq=np.where(Q==0,a,b); ee=e(S)
    tot=np.where(ag,r+ee,r+rq); h=rng.exponential(1/tot); end=t[act]+h>=T; h=np.minimum(h,T-t[act])
    lo=np.clip(burn-t[act],0,h); u=lo[:,None]+(h-lo)[:,None]*gx              # integrate y after the burn-in, Gauss-Legendre
    wu=Q[:,None]+(w0-Q)[:,None]*np.exp(-k*u); lhs[act]+=(S-Q)*(h-lo)*(y(Q[:,None],wu)@gw); mism+=((S!=Q)*(h-lo)).sum()
    w[act]=Q+(w0-Q)*np.exp(-k*h); t[act]+=h
    x=rng.random(len(act))*tot; go=~end
    flipS=go&np.where(ag,(x<r-ee)|((x>=r-ee)&(x<r)),x<r); flipQ=go&np.where(ag,(x<r-ee)|(x>=r),x>=r)
    s[act]=np.where(flipS,1-S,S); q[act]=np.where(flipQ,1-Q,Q)
    bad=flipQ&(s[act]!=q[act])&(t[act]>=burn); rhs[act]-=np.where(bad,D(w[act]),0); act=act[go]
d=(lhs-rhs)/(T-burn); se=d.std()/n**.5
print(f"beta {beta}: D(w) from {Dg.min():.3f} to {Dg.max():.3f}; gain of recoding {lhs.mean()/(T-burn):+.5f}, minus sum of D {rhs.mean()/(T-burn):+.5f}, difference {d.mean():+.5f} +- {se:.5f}; disagree {mism/n/(T-burn):.3f}")
