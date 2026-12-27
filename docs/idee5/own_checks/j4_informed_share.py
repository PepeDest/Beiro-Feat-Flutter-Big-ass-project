import sys,json,numpy as np,time
sys.path[:0]=['experiments','semcontrols/src','src']
import e36_j4_evolve as E
t=time.time(); sh=[];kt=[];dl=[]
for a in range(0,20000,200):
    for r in json.load(open(f'cluster_out_j/j4/j4_{a:05d}.json'))['result']:
        g=np.array(r['records'][-1]['g']); v0=r['records'][0]['lnvarT']; v1=r['records'][-1]['lnvarT']; b=g.copy(); b[3:]=0
        S_=E.fitness(b,r['par'])[1][2]; vb=np.log(S_[3,3]); sh.append((vb-v1)/(v0-v1)); dl.append(vb-v1); kt.append(g[2])
    if time.time()-t>45: break
sh=np.array(sh); print(len(sh),'share median',np.median(sh),'q90',np.quantile(sh,.9),'max',sh.max(),'| ln Var drop from information: median',np.median(dl),'max',np.max(dl),'| min log k_T',min(kt))
# 655: exact Lyapunov at g=1,kT=3,e=.1
from scipy.linalg import solve_continuous_lyapunov as ly
def f(a,g=1.,kT=3.,e=.1,sens=1):
    k=2*a*np.sqrt(g*e/kT); B=np.array([[g,0,0],[-k,k,0],[-1,sens,kT]]); D=np.diag([g,k*k/(2*a),e/kT]); S=ly(B,2*D); M=B-D@np.linalg.inv(S)
    q=(np.diag(B@S@M.T)/np.diag(D))[1:].sum(); return S[2,2],q
for a in (1e2,1e4,1e6):
    v,q=f(a); v0,_=f(a,sens=0); T=.5*(np.sqrt(1+2*a)-1); print('a',a,'gain',1-v/v0,'q',q,'S/q',T/q)
print('formula critic',1/(1+.1*(3+1)/3),'formula scout',1/(1+.1*3*4),'q formula',2*np.sqrt(3/.1))
