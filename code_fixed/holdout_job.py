"""holdout_job - score fitted candidates on a measured height that the fit never saw. No refitting.
usage: holdout_job.py <code> <old> <work> <job.pkl> <out.pkl>
job: dict(cube=c (fit heights + held-out height), hold=[index of held-out slice in c['z']], zshift=float,
          cands=[(mol, params)], nproc)
For every candidate and every slice: misfit = sqrt((rel_abs^2 + rel_detail^2)/2), where rel_abs is the relative
residual of the frequency shift and rel_detail that of its 0.3-1.5 A detail; 0 = perfect. The same number is
given for the fitted slices, so the two can be compared."""
import sys; src=open(sys.argv[1]+'/grow_job.py').read().split("if __name__")[0]; exec(src)
def slice_misfits(el,X,p):
    g=CFG; R=RF.coords(X,p); xs,ys,S,_=RF.simulate(el,R,g['c'],p,SO,step=g['step']); S=RF.sample(xs,ys,S,g['x'],g['y'])
    m=g['m']; E=g['E']; D=np.where(m,S-E,0.); HD=hpf(D,g['d'])*m; HE=hpf(E,g['d'])*m; out=[]
    for i in range(len(E)):
        k=m[i]; a=np.sqrt((D[i][k]**2).sum()/max((E[i][k]**2).sum(),1e-12)); b=np.sqrt((HD[i][k]**2).sum()/max((HE[i][k]**2).sum(),1e-12)); out.append(float(np.sqrt((a*a+b*b)/2)))
    return out
def one(a):
    k,m,p=a
    try: el,X=m.atoms(); return k,slice_misfits(el,np.array(X,float),p),None
    except Exception: import traceback; return k,None,traceback.format_exc()[-300:]
if __name__=='__main__':
    Jb=pickle.load(open(sys.argv[4],'rb')); setcfg(Jb['cube']); T=[]
    for k,(m,p) in enumerate(Jb['cands']):
        q=dict(p); q['zo']=p['zo']-Jb.get('zshift',0.)*p['kz']      # same tip heights for the fitted slices when the lowest height changed
        T.append((k,m,q))
    with Pool(Jb.get('nproc',4)) as P: R=P.map(one,T,chunksize=1)
    h=Jb['hold']; res=[]
    for k,s,err in sorted(R,key=lambda t:t[0]):
        if s is None: res.append(dict(index=k,error=err)); continue
        fit=[v for i,v in enumerate(s) if i not in h]; res.append(dict(index=k,per_slice=s,heldout=float(np.mean([s[i] for i in h])),fitted=float(np.mean(fit))))
        print('candidate',k,'held-out %.4f  fitted slices %.4f'%(res[-1]['heldout'],res[-1]['fitted']),flush=True)
    pickle.dump(dict(z=[float(v) for v in Jb['cube']['z']],hold=h,results=res),open(sys.argv[5],'wb'))
