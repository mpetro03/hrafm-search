"""core_job - side groups on a FIXED core: fit tip and pose, then test every group at every edge site, adopt clear
winners, refit and test again. Called by fixed_core.py.
usage: core_job.py <code> <old> <work> <job.pkl> <out.pkl>
job: dict(cube, mol, p, rounds, groups, margin, max_sites, nproc, site_map)"""
import sys; src=open(sys.argv[1]+'/grow_job.py').read().split("if __name__")[0]; exec(src)
def fit_one(a):
    i,g,m,p=a
    try: j,q=lm(*m.atoms(),p,MID,4); return i,g,float(j),q
    except Exception: return i,g,9.,p
def edge_sites(m):
    d=m.deg(); return [i for i in range(len(m.V)) if d[i]==2 and m.G.get(i)!='Nq']
def site_xy(m,p,i):
    V=np.array(m.V); R=RF.coords(np.c_[V,0*V[:,0]],dict(p,zf=None)); return [round(float(R[i,0]),2),round(float(R[i,1]),2)]
def audit(P,m,p,groups,sites):
    T=[]
    for i in sites:
        for g in groups:
            q=m.copy(); q.G.pop(i,None)
            if g!='H': q.G[i]=g
            T.append((i,g,q,p))
    return P.map(fit_one,T,chunksize=1)
def table(rows,m,p,margin,site_map):
    out=[]
    for i in sorted({r[0] for r in rows}):
        R=sorted([(j,g) for k,g,j,_ in rows if k==i]); cur=m.G.get(i,'H'); jc=dict((g,j) for j,g in R).get(cur,9.)
        b,s=R[0],(R[1] if len(R)>1 else (np.nan,None))
        out.append(dict(site=int(i),core_atom=site_map.get(i),xy_A=site_xy(m,p,i),current=cur,best=b[1],best_misfit=round(b[0],4),current_misfit=round(jc,4),
                        runner_up=s[1],margin=round(float(s[0]-b[0]),4),unresolved=bool(s[0]-b[0]<margin),all={g:round(j,4) for j,g in R}))
    return out
if __name__=='__main__':
    import scoring
    Jb=pickle.load(open(sys.argv[4],'rb')); setcfg(Jb['cube']); m=Jb['mol']; m=A.Mol(**m) if isinstance(m,dict) else m; p=Jb['p']; t0=time.time()
    groups=Jb.get('groups') or ['H','=O','OH','NH2','CH3','Cl','Br','COOH','N','CH2']; margin=Jb.get('margin',.005); site_map=Jb.get('site_map',{})
    j,p=lm(*m.atoms(),p,POSE,3); j,p=lm(*m.atoms(),p,MID,6); print('core fitted: misfit %.4f'%j,'t %.0f'%(time.time()-t0),flush=True)
    rounds=[]
    with Pool(Jb.get('nproc',4)) as P:
        for r in range(Jb.get('rounds',2)):
            sites=edge_sites(m)[:Jb['max_sites']] if Jb.get('max_sites') else edge_sites(m)
            rows=audit(P,m,p,groups,sites); tab=table(rows,m,p,margin,site_map); adopt={}
            for t in tab:
                if t['best']!=t['current'] and t['best_misfit']<t['current_misfit']-margin: adopt[t['site']]=t['best']
            rounds.append(dict(round=r+1,misfit_before=round(j,4),sites=tab,adopted=adopt))
            print('round',r+1,'sites',len(tab),'adopt',adopt,'unresolved',sum(t['unresolved'] for t in tab),'t %.0f'%(time.time()-t0),flush=True)
            for t in tab: print('  site %2d %-5s best %-5s %.4f  runner-up %-5s +%.4f %s'%(t['site'],t['current'],t['best'],t['best_misfit'],t['runner_up'],t['margin'],'UNRESOLVED' if t['unresolved'] else ''),flush=True)
            if not adopt: break
            for i,g in adopt.items():
                m.G.pop(i,None)
                if g!='H': m.G[i]=g
            j,p=lm(*m.atoms(),p,MID,6); print('refit with adopted groups: misfit %.4f'%j,flush=True)
    el,X=m.atoms(); R=RF.coords(np.array(X,float),p)
    pickle.dump(dict(mol=dict(V=np.array(m.V),B=sorted(m.B),R=m.R,G=m.G,sc=m.sc),p=p,misfit=float(j),rounds=rounds,smiles=scoring.lewis_smiles(m),el=el,X=R,minutes=(time.time()-t0)/60),open(sys.argv[5],'wb'))
