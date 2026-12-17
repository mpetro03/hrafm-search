"""which side group sits at each edge position? every free edge atom is tried with every group, pose and tip refitted each time
usage: audit_job.py <code> <old> <work> <job.pkl> <out.pkl>   job: list of dict(name,cube,mol,p)"""
import sys; src=open(sys.argv[1]+'/grow_job.py').read().split("if __name__")[0]; exec(src)
OPT=['H','O','CH2','=O','OH','NH2','CH3','Cl','COOH','N']
def one(a):
    i,g,m,p=a
    try: j,q=lm(*m.atoms(),p,MID,4); r=resid(*m.atoms(),q); return i,g,j,q
    except Exception as e: return i,g,9.,p
if __name__=='__main__':
    res=[]
    for jb in pickle.load(open(sys.argv[4],'rb')):
        setcfg(jb['cube']); m=jb['mol']; m=A.Mol(**m) if isinstance(m,dict) else m; p=jb['p']; d=m.deg(); T=[]
        for i in range(len(m.V)):
            if d[i]!=2: continue
            for g in OPT:
                q=m.copy(); q.G.pop(i,None)
                if g!='H': q.G[i]=g
                T.append((i,g,q,p))
        with Pool(jb.get('nproc',4)) as P:
            R=P.map(one,T,chunksize=1)
        res.append(dict(name=jb['name'],rows=[(i,g,j) for i,g,j,_ in R],truth=dict(m.G),V=np.array(m.V))); pickle.dump(res,open(sys.argv[5],'wb'))
        for i in sorted({r[0] for r in R}): print(jb['name'],i,m.G.get(i,'H'),' '.join(f'{g}:{j:.4f}' for k,g,j,_ in R if k==i),flush=True)
