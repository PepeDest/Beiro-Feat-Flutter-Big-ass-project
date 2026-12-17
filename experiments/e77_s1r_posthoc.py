# Post hoc checks of S1R (not rules). Run from variational_life/ after --analyze of e77_s1_retina.py.
import json, glob, numpy as np, collections
rows=[]
for f in sorted(glob.glob('cluster_out_s1/*.json')):
    r=json.load(open(f))
    for d in r['cells']:
        n=d.get('natural')
        if not d['included'] or not n: continue
        tp=r['types'][d['type']-1] if d['type']>0 else 'unclassified'
        k=np.array(d['k'])*n['sign']
        # first lobe: sum of the lobe with the largest |value|
        i=np.argmax(np.abs(k)); s=np.sign(k[i])
        j0=i
        while j0>0 and np.sign(k[j0-1])==s: j0-=1
        j1=i
        while j1<len(k)-1 and np.sign(k[j1+1])==s: j1+=1
        lobe=k[j0:j1+1].sum()
        rows.append(dict(rec=r['recording'],animal=r['animal'],type=tp,lab=n['label'],m=n['m_phi'],th=n['theta_min'],
            gain=n.get('witness_gain'),corr=d.get('corr_frozen'),ksum=k.sum(),dc=k.sum()/abs(lobe),klab=d['kernel_label'],dt=r['dt']))
print('witness keys?', [k for k in json.load(open(sorted(glob.glob('cluster_out_s1/*.json'))[0]))['cells'][0].keys()])
res=[x for x in rows if x['lab'] in('wasted','every bit counts')]
W=[x for x in res if x['lab']=='wasted']; E=[x for x in res if x['lab']=='every bit counts']
print('resolved',len(res),'wasted',len(W))
print('per rec:'); c=collections.Counter((x['rec'],x['lab']) for x in res)
for rec in sorted(set(x['rec'] for x in res)): print(' ',rec,c[(rec,'wasted')],c[(rec,'every bit counts')])
g=[x['gain'] for x in W]; print('gain', None if None in g else np.percentile(g,[0,25,50,75,100]))
print('theta_min wasted (rad):',np.percentile([x['th'] for x in W],[0,25,50,75,100]))
print('theta_min wasted / dt -> freq Hz median', np.median([x['th']/(2*np.pi*x['dt']) for x in W]))
print('m_phi wasted',np.percentile([x['m'] for x in W],[0,50,100]),'ebc',np.percentile([x['m'] for x in E],[0,50,100]))
print('DC ratio (sum k / |main lobe|): wasted',np.percentile([x['dc'] for x in W],[0,25,50,75,100]))
print('                               ebc   ',np.percentile([x['dc'] for x in E],[0,25,50,75,100]))
print('wasted with ksum<0:',sum(x['ksum']<0 for x in W),'/',len(W),' ebc with ksum<0:',sum(x['ksum']<0 for x in E),'/',len(E))
for thr in (0.5,0.7):
    s=[x for x in res if x['corr'] is not None and x['corr']>thr]
    print('corr>',thr,'resolved',len(s),'wasted',sum(x['lab']=='wasted' for x in s))
# all cells with movie: ksum<0 fraction by label
allm=[x for x in rows]
for lab in ('wasted','every bit counts','unresolved','unusable'):
    s=[x for x in allm if x['lab']==lab]; print(lab,len(s),'ksum<0',sum(x['ksum']<0 for x in s))
# wasted by animal
for a in ('mouse','marmoset'):
    s=[x for x in res if x['animal']==a]; print(a,'resolved',len(s),'wasted',sum(x['lab']=='wasted' for x in s))
print('--- type x rec (wasted/ebc)')
c=collections.Counter((x['rec'][:8]+x['rec'][-12:],x['type'],x['lab']) for x in res)
for key in sorted(set((a,b) for a,b,_ in c)): print(' ',key,c[key+('wasted',)],c[key+('every bit counts',)])
print('--- type pooled, DC ratio median all movie cells')
for tp in sorted(set(x['type'] for x in rows)):
    s=[x for x in rows if x['type']==tp]; print(' ',tp,len(s),'median DC',round(float(np.median([x['dc'] for x in s])),3))
