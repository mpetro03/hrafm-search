"""blind growth of a molecule against the merged multi-height df volume (Hz), FDBM forward model
usage: grow_job.py <code> <old code> <work dir> <job.pkl> <out.pkl>"""
import sys,collections; exec(open(sys.argv[1]+'/common.py').read()); import refine as RF, afmsolve as A
SO=W+'colever.so'; CFG=None
TIP=dict(V0=9.5,amp=1.76,klat=.62,vdw=1.3,vm=5.5,kz=.5,sc=.955,tx=0.,ty=0.,qx=0.,qy=0.,qz=0.,th=0.,dx=0.,dy=0.,zo=3.4)
PR=dict(V0=(9.5,5.),klat=(.62,.15),vdw=(1.5,.6),vm=(5.5,2.),sc=(.955,.02),zo=(3.5,.4),tx=(0,.25),ty=(0,.25),qx=(0,.12),qy=(0,.12),qz=(0,.12),kz=(.5,.25))
def hpf(q,d): return ndi.gaussian_filter(q,(0,.3/d,.3/d))-ndi.gaussian_filter(q,(0,1.5/d,1.5/d))
def setcfg(c,step=.3,stride=2):
    """two equally weighted residuals: absolute df, and its 0.3-1.5 A detail, so that an outline match alone scores badly"""
    global CFG
    x,y=c['x'][::stride],c['y'][::stride]; d=x[1]-x[0]; E=c['E'][:,::stride,::stride]; m=c['W'][::stride,::stride][None]&np.isfinite(E); E=np.where(m,E,0.); sd=np.array([e[q].std() for e,q in zip(E,m)]); w=(1/np.maximum(sd,.5*np.median(sd)))[:,None,None]; H=hpf(E,d)*m; sh=np.array([h[q].std() for h,q in zip(H,m)]); wh=(1/np.maximum(sh,.5*np.median(sh)))[:,None,None]; n1=np.sqrt(((E*w)**2).sum()); n2=np.sqrt(((H*wh)**2).sum()); CFG=dict(c=c,x=x,y=y,E=E,m=m,w=w/n1/np.sqrt(2),wh=wh/n2/np.sqrt(2),d=d,step=step)
def resid(el,X,p):
    g=CFG; R=RF.coords(X,p); xs,ys,S,_=RF.simulate(el,R,g['c'],p,SO,step=g['step']); S=RF.sample(xs,ys,S,g['x'],g['y']); D=np.where(g['m'],S-g['E'],0.); return np.r_[(D*g['w'])[g['m']],(hpf(D,g['d'])*g['wh'])[g['m']]]
def J(el,X,p): r=resid(el,X,p); return float(np.sqrt(r@r))
TIPP=dict(ax=(0,.6),ay=(0,.6),a1=(0,.5),a2=(0,.5))          # tip asymmetry, used only when it is fitted
def prior(p): return np.array([(p[k]-a)/b for k,(a,b) in PR.items()]+[(p.get(k,0.)-a)/b for k,(a,b) in TIPP.items()])*.03
def lm(el,X,p,free,iters=3,lam=1e-2):
    r=resid(el,X,p); e=prior(p); F=r@r+e@e
    for it in range(iters):
        Q=[];H=[]
        for k in free: h=RF.SCALE[k]*.3; h=-h if k in RF.LIM and p[k]+h>RF.LIM[k][1] else h; q=dict(p); q[k]+=h; Q.append((resid(el,X,q)-r)/h); H.append((prior(q)-e)/h)
        G=np.array(Q).T; Ge=np.array(H).T; B=G.T@G+Ge.T@Ge; g=G.T@r+Ge.T@e; sc=np.array([RF.SCALE[k] for k in free]); F0=F
        for t in range(4):
            st=np.clip(-np.linalg.solve(B+np.diag(lam*np.diag(B)+lam*1e-3/sc**2),g),-4*sc,4*sc); q=dict(p)
            for k,v in zip(free,st): q[k]=float(np.clip(q[k]+v,*RF.LIM.get(k,(-1e9,1e9))))
            r2=resid(el,X,q); e2=prior(q); F2=r2@r2+e2@e2
            if F2<F: p,r,e,F=q,r2,e2,F2; lam=max(lam*.2,1e-4); break
            lam*=8
        if F0-F<3e-4*F0: break
    return float(np.sqrt(r@r)),p
def ringinfo(m):
    C=np.array([np.mean([m.V[v] for v in r],0) for r in m.R]); return C,np.array([(i,j) for i in range(len(C)) for j in range(i+1,len(C)) if np.hypot(*(C[i]-C[j]))<3.]).reshape(-1,2).astype(int)
def zat(p,C):
    if p.get('zf') is None: return np.zeros(len(C))
    q=dict(p,tx=0,ty=0,qx=0,qy=0,qz=0); return RF.coords(np.c_[C,0*C[:,0]],q)[:,2]
ZSD=.35; RELIEF=False
def _rz(a): el,X,p=a; return resid(el,X,p)
def lmz(P,m,p,free,z=None,iters=8,lam=1e-2,log=None):
    """as lm, with an individual height for every ring (neighbours held together by a spring of width ZSD A)"""
    el,X=m.atoms(); X=np.array(X,float); C,Nb=ringinfo(m); n=len(C); z=zat(p,C) if z is None else np.array(z,float); W_=lambda p,z:dict(p,zf=(C,np.array(z))); ex=lambda p,z:np.r_[prior(p),.03*(z[Nb[:,0]]-z[Nb[:,1]])/ZSD if len(Nb) else [],.03*z.mean(keepdims=True)/.1,.03*z/1.5]
    r=resid(el,X,W_(p,z)); e=ex(p,z); F=r@r+e@e
    for it in range(iters):
        T=[];H=[];E_=[]
        for k in free: h=RF.SCALE[k]*.3; h=-h if k in RF.LIM and p[k]+h>RF.LIM[k][1] else h; q=dict(p); q[k]+=h; T.append((el,X,W_(q,z))); H.append(h); E_.append((ex(q,z)-e)/h)
        for i in range(n): y=z.copy(); y[i]+=.06; T.append((el,X,W_(p,y))); H.append(.06); E_.append((ex(p,y)-e)/.06)
        R=P.map(_rz,T,chunksize=1); G_=np.array([(q-r)/h for q,h in zip(R,H)]).T; Ge=np.array(E_).T; M_=G_.T@G_+Ge.T@Ge; g=G_.T@r+Ge.T@e; sc=np.r_[[RF.SCALE[k] for k in free],np.full(n,.12)]; F0=F; C_=[]
        for l in (lam*.1,lam,lam*8,lam*80):
            st=np.clip(-np.linalg.solve(M_+np.diag(l*np.diag(M_)+l*1e-3/sc**2),g),-3*sc,3*sc); q=dict(p)
            for k,v in zip(free,st): q[k]=float(np.clip(q[k]+v,*RF.LIM.get(k,(-1e9,1e9))))
            C_.append((l,q,z+st[len(free):]))
        R=P.map(_rz,[(el,X,W_(q,y)) for _,q,y in C_],chunksize=1); V=[a@a+(lambda x:x@x)(ex(q,y)) for a,(_,q,y) in zip(R,C_)]; b=int(np.argmin(V))
        if V[b]<F: lam,p,z=C_[b]; lam=max(lam,1e-4); r=R[b]; e=ex(p,z); F=V[b]
        else: lam*=200
        if log: log(it,round(float(np.sqrt(r@r)),4),np.round(z,2).tolist(),flush=True)
        if F0-F<4e-4*F0: break
    return float(np.sqrt(r@r)),W_(p,z),z
POSE=['dx','dy','th','zo','V0','vdw']; MID=POSE+['kz','vm','klat','tx','ty']; ALL=MID+['sc','qx','qy','qz','amp']
def outside(m,p):
    """0.03 for every ring atom that sits where the measurement shows no molecule (these pixels carry no weight in the misfit)"""
    V=np.array(m.V); P_=RF.coords(np.c_[V,0*V[:,0]],dict(p,zf=None)); c=CFG['c']; d=c['x'][1]-c['x'][0]
    if 'in' not in CFG: CFG['in']=ndi.binary_erosion(c['W'],iterations=max(1,int(1.3/d)))
    i=np.round((P_[:,1]-c['y'][0])/d).astype(int); j=np.round((P_[:,0]-c['x'][0])/d).astype(int); ok=(i>=0)&(j>=0)&(i<c['W'].shape[0])&(j<c['W'].shape[1]); ok[ok]=CFG['in'][i[ok],j[ok]]; return .03*float((~ok).sum())
def ev(a): m,p=a; o=outside(m,p); return 5.+o if o>.2 else o+J(*m.atoms(),p)
def rf(a): m,p,free,n=a; j,q=lm(*m.atoms(),p,free,n); return j+outside(m,q),m,q
def key(m,p):
    V=np.array(m.V); C=np.array([V[list(r)].mean(0) for r in m.R]); C=RF.coords(np.c_[C,0*C[:,0]],p)[:,:2]; V=RF.coords(np.c_[V,0*V[:,0]],p)[:,:2]; return str((sorted((len(r),)+tuple(np.round(q/.9).astype(int).tolist()) for r,q in zip(m.R,C)),sorted((g,)+tuple(np.round(V[i]/.9).astype(int).tolist()) for i,g in m.G.items())))
def lattice(kind):
    h=A.polygon; s=A.Mol([1.42*np.array([np.cos(np.pi/3*k),np.sin(np.pi/3*k)]) for k in range(6)],[(min(k,(k+1)%6),max(k,(k+1)%6)) for k in range(6)],[range(6)]); return s
def seeds(c):
    """one, two and three-ring pieces placed everywhere on the molecule, scored on local detail only"""
    L=[lattice(0)]; pool=L; out=[]
    for n in range(2):
        nx={}
        for m in pool:
            for k in m.children((5,6),False): nx.setdefault(str(np.sort(np.round(np.linalg.eigvalsh(np.hypot(*(np.array(k.V)[:,None]-np.array(k.V)[None]).transpose(2,0,1))),2))),k)
        pool=list(nx.values())
    g=CFG; i=len(c['z'])//2; E=hpf(g['E'],g['d'])[i]; Wi=ndi.binary_erosion(g['m'][i],iterations=int(2.2/g['d'])); gx,gy=np.meshgrid(g['x'],g['y']); P=[]
    for m in pool:
        V=np.array(m.V); m=m.copy(); m.V=list(V-V.mean(0)); P.append(m)
        for fl in (0,1):
            if fl: m=m.copy(); m.V=[v*[1,-1] for v in m.V]; P.append(m)
    return P,E,Wi,gx,gy
def seedscore(a):
    m,E,Wi,gx,gy=a; c=CFG['c']; i=len(c['z'])//2; el,X=m.atoms(); b=(-9,9,-9,9); c2=dict(c,z=c['z'][[i]]); out=[]
    for zo in (3.5,3.8):
        p=dict(TIP,zo=zo); xs,ys,S,_=RF.simulate(el,RF.coords(X,p),c2,p,SO,step=.3,box=b); S=hpf(S,.3)[0]; cx,cy=gx[Wi],gy[Wi]; V=np.array(m.V)*.955
        # template sampled on the molecule footprint only
        u,v=np.meshgrid(np.arange(-6,6.01,.45),np.arange(-6,6.01,.45)); dm=np.min(np.hypot(u[...,None]-V[:,0],v[...,None]-V[:,1]),-1)<1.5; u,v=u[dm],v[dm]; t=ndi.map_coordinates(S,[(v-ys[0])/.3,(u-xs[0])/.3],order=1); t=(t-t.mean())/np.linalg.norm(t-t.mean()); d=CFG['d']; k=np.arange(0,len(cx),2)
        for th in range(0,360,10):
            q=np.radians(th); U=np.cos(q)*u-np.sin(q)*v; Z=np.sin(q)*u+np.cos(q)*v; e=ndi.map_coordinates(E,[(cy[k][:,None]+Z-CFG['y'][0])/d,(cx[k][:,None]+U-CFG['x'][0])/d],order=1); e=e-e.mean(1,keepdims=True); s=(e@t)/np.sqrt((e*e).sum(1)+.15*len(t)*E[CFG['m'][i]].var())
            for j in np.argsort(-s)[:3]: out.append((float(s[j]),zo,th,float(cx[k][j]),float(cy[k][j])))
    out.sort(reverse=True); return out[:6]
def place(m,o,org):
    a=np.radians(o[2]); q=m.copy(); V=np.array(m.V); V=V@np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])+(np.array(o[3:5])-org)/.955; q.V=list(V); return q
def drop(m):
    """all molecules with one outer ring taken off"""
    for k in range(len(m.R)):
        R=[r for i,r in enumerate(m.R) if i!=k]
        if not R: continue
        keep=sorted(set(v for r in R for v in r)); ix={v:i for i,v in enumerate(keep)}; B=set()
        for a,b in m.B:
            if a in ix and b in ix and (any(a in r and b in r and (abs(r.index(a)-r.index(b)) in (1,len(r)-1)) for r in R) or not any(a in r and b in r for r in m.R)): B.add((min(ix[a],ix[b]),max(ix[a],ix[b])))
        seen={0}; st=[0]
        while st:
            v=st.pop()
            for a,b in B:
                for x,y in((a,b),(b,a)):
                    if x==v and y not in seen: seen.add(y); st.append(y)
        if len(seen)<len(keep): continue
        q=A.Mol([m.V[v] for v in keep],B,[tuple(ix[v] for v in r) for r in R],{ix[i]:g for i,g in m.G.items() if i in ix},m.sc); d=q.deg(); q.G={i:g for i,g in q.G.items() if not(g=='Nq' and d[i]<3)}; yield q
def relax2d(m,n=250,k0=.004):
    """regular bond lengths and ring angles, staying close to where the atoms are"""
    V=np.array(m.V); V0=V.copy(); T={(a,b):1.41 for a,b in m.B}
    for r in m.R:
        q=len(r); d=1.41*2*np.cos(np.pi/q)
        for i in range(q): a,b=r[i],r[(i+2)%q]; T.setdefault((min(a,b),max(a,b)),d)
        if q==6:
            for i in range(3): a,b=r[i],r[i+3]; T.setdefault((min(a,b),max(a,b)),2.82)
    I=np.array(list(T)); D=np.array(list(T.values()))
    for _ in range(n):
        u=V[I[:,1]]-V[I[:,0]]; l=np.hypot(*u.T)+1e-9; f=(.22*(l-D)/l)[:,None]*u; g=np.zeros_like(V); np.add.at(g,I[:,0],f); np.add.at(g,I[:,1],-f); V=V+g+k0*(V0-V)
    q=m.copy(); q.V=list(V); return q
def resize(m):
    """5-ring <-> 6-ring by adding or taking out one edge atom, with or without a group on it"""
    d=m.deg()
    for k,r in enumerate(m.R):
        if len(r)==5:
            for i in range(5):
                a,b=r[i],r[(i+1)%5]
                if sum(a in t and b in t for t in m.R)>1: continue
                for g in (None,'=O','NH','O'):
                    q=m.copy(); w=len(q.V); c=np.mean([m.V[v] for v in r],0); mid=(m.V[a]+m.V[b])/2; q.V.append(mid+(mid-c)*.5); q.B.discard((min(a,b),max(a,b))); q.B|={(a,w),(b,w)}; q.R[k]=tuple(r[:i+1])+(w,)+tuple(r[i+1:])
                    if g: q.G[w]=g
                    yield relax2d(q)
            for i in r:          # hetero atom of a five-ring -> ring carbon carrying the group, ring enlarged on either side
                if m.G.get(i) in('S','O','NH','CH2','N') and d[i]==2:
                    for s_ in (0,1):
                        t=list(r); j=t.index(i); a=t[(j+(1 if s_ else -1))%5]; q=m.copy(); w=len(q.V); del q.G[i]; q.V.append((m.V[i]+m.V[a])/2); q.B.discard((min(a,i),max(a,i))); q.B|={(min(a,w),max(a,w)),(min(i,w),max(i,w))}
                        if sum(a in u and i in u for u in m.R)>1: continue
                        t.insert(j+1 if s_ else j,w); q.R[k]=tuple(t)
                        for g in('=O','OH',None):
                            y=q.copy()
                            if g: y.G[i]=g
                            yield relax2d(y)
        if len(r)==6:
            for i in r:
                if d[i]!=2: continue
                t=list(r); j=t.index(i); a,b=t[j-1],t[(j+1)%6]
                if any(x in m.B for x in[(min(a,b),max(a,b))]): continue
                q=m.copy(); t.pop(j); q.R[k]=tuple(t); q.B={e for e in q.B if i not in e}|{(min(a,b),max(a,b))}; keep=[v for v in range(len(q.V)) if v!=i]; ix={v:n for n,v in enumerate(keep)}; h=A.Mol([q.V[v] for v in keep],{(ix[x],ix[y]) for x,y in q.B},[tuple(ix[v] for v in u) for u in q.R],{ix[v]:g for v,g in q.G.items() if v!=i},q.sc)
                if any(h.deg()[v]>3 for v in range(len(h.V))): continue
                yield relax2d(h)
def flips(m,groups):
    for i,g in m.G.items():
        if g=='Nq': continue
        for h in groups:
            if h!=g and h!='Nq': q=m.copy(); q.G[i]=h; yield q
from scoring import cost, distinct      # FIX: one cost everywhere, with a penalty for structures that have no closed-shell form
def moves(m,groups,aryl):
    for k in m.children((5,6),aryl): yield relax2d(k,25)
    yield from m.decorated(groups)
    for i in m.G: q=m.copy(); del q.G[i]; yield q
    for q in drop(m):
        yield q
        yield from q.children((5,6),aryl)
def anneal(P,B,adv,groups,aryl,t0,lim,log,hist,nmax=170,beam=8,seed=0):
    """local search: add, remove, resize or move rings and edge groups until nothing improves"""
    rng=np.random.default_rng(seed); tried=set(); stale=0; B=sorted(B,key=lambda t:cost(t[0],t[1]))[:beam]; best=cost(*B[0][:2]); it=0
    while time.time()-t0<lim and stale<3:
        it+=1; ch={}
        for r,(j,m,p) in enumerate(B[:5]):
            K=[(key(k,p),k) for k in moves(m,groups,aryl)]; K=[q for q in K if q[0] not in tried]; n=int(nmax*[.4,.2,.15,.15,.1][r])
            for k in (resize(m) if r<3 else []):
                if not k.clash():
                    q=key(k,p)+str(sorted(k.G.values()))
                    if q not in tried: ch[q]=(k,p)
            for k in (flips(m,groups) if r<1 else []):
                q=key(k,p)
                if q not in tried: ch[q]=(k,p)
            for i in rng.permutation(len(K))[:n]: ch[K[i][0]]=(K[i][1],p)
        tried|=set(ch); ch=list(ch.values())
        if not ch: break
        sc=P.map(ev,ch,chunksize=2); o=sorted(range(len(ch)),key=lambda i:cost(sc[i],ch[i][0]))[:beam]; N_=P.map(rf,[(ch[i][0],ch[i][1],MID if it%3==0 else POSE,2) for i in o],chunksize=1); N_=relief(P,N_) if RELIEF else N_; hist+=N_; al={key(m,p):(j,m,p) for j,m,p in B+N_}; B=sorted(al.values(),key=lambda t:cost(t[0],t[1]))[:beam]; b=cost(*B[0][:2]); stale=0 if b<best-.0015 else stale+1; best=min(b,best)
        log('local',it,'J %.4f'%B[0][0],[len(r) for r in B[0][1].R],dict(B[0][1].G),'t %.0f'%(time.time()-t0),flush=True); pickle.dump(hist,open(sys.argv[5],'wb'))
    return B
def relief(P,L,n=3,iters=2,free=None):
    """give the best n candidates individual ring heights"""
    L=sorted(L,key=lambda t:cost(t[0],t[1])); out=[]
    for j,m,p in L[:n]: j2,q,_=lmz(P,m,p,free or POSE,iters=iters); out.append((j2+outside(m,q),m,q))
    return sorted(out+L[n:],key=lambda t:cost(t[0],t[1]))
def search(P,c,beam=8,maxr=14,groups=('N','NH','O','S','CH2','=O','OH','CH3','Cl'),deco=6,log=print,lim=1500,seed=None,aryl=True,grow=False):
    t0=time.time(); hist=[]; org=np.array([np.average(CFG['x'],weights=CFG['m'][0].sum(0)),np.average(CFG['y'],weights=CFG['m'][0].sum(1))])
    if seed:
        sc=P.map(ev,seed,chunksize=2); o=sorted(range(len(seed)),key=lambda i:cost(sc[i],seed[i][0]))[:40]; B=P.map(rf,[seed[i]+(POSE,3) for i in o],chunksize=1); B=sorted(B,key=lambda t:cost(t[0],t[1]))[:12]; log('rerank','J %.4f'%B[0][0],[round(q[0],3) for q in B],'t %.0f'%(time.time()-t0),flush=True); B=sorted(P.map(rf,[(m,p,MID,4) for _,m,p in B],chunksize=1),key=lambda t:cost(t[0],t[1])); log('refined',[(round(q[0],4),[len(r) for r in q[1].R],dict(q[1].G)) for q in B[:5]],'t %.0f'%(time.time()-t0),flush=True); B=relief(P,B,6,3) if RELIEF else B; maxr=maxr if grow else 0
    else:
        S,E,Wi,gx,gy=seeds(c); R=P.map(seedscore,[(m,E,Wi,gx,gy) for m in S],chunksize=1); al=sorted([(o,i) for i,r in enumerate(R) for o in r],key=lambda t:-t[0][0])
        log('seeds',[(round(o[0],2),[len(r) for r in S[i].R],np.round(o[3:5],1).tolist()) for o,i in al[:6]],flush=True); z0=c['z'][len(c['z'])//2]-c['z'].min(); cand=[]; seen=set()
        for o,i in al:
            p=dict(TIP,dx=org[0],dy=org[1],zo=float(np.clip(o[1]-z0*TIP['kz'],2.7,5.5))); m=place(S[i],o,org); k=key(m,p)
            if k not in seen: seen.add(k); cand.append((m,p))
            if len(cand)>=6*beam: break
        sc=P.map(ev,cand,chunksize=1); B=[]; cn=collections.Counter()
        for j,q in sorted(zip(sc,cand),key=lambda t:cost(t[0],t[1][0])):
            k=tuple(np.round(np.mean([np.array(q[0].V)],1)[0]/2.).astype(int))
            if cn[k]<2: cn[k]+=1; B.append((j,)+q)
            if len(B)>=beam: break
        B=P.map(rf,[(m,p,POSE,2) for _,m,p in B],chunksize=1)      # FIX: was after the break, so never ran
    B=sorted(B,key=lambda t:t[0]); hist+=B
    def adv(B,kids,nb,free,n):
        ch={}
        for j,m,p in B:
            for k in kids(m): ch.setdefault(key(k,p),(k,p))
        ch=list(ch.values())
        if not ch: return []
        sc=P.map(ev,ch,chunksize=2); o=sorted(range(len(sc)),key=lambda i:cost(sc[i],ch[i][0])); pick=[]; cnt=collections.Counter()
        for i in o:
            f=id(ch[i][1]); 
            if cnt[f]>=max(3,nb//2): continue
            cnt[f]+=1; pick.append(i)
            if len(pick)>=nb: break
        r=sorted(P.map(rf,[(ch[i][0],ch[i][1],free,n) for i in pick],chunksize=1),key=lambda t:t[0]); return relief(P,r) if RELIEF else r
    top=[B[0][0]]
    for k in range(len(B[0][1].R)+1,maxr+1) if maxr else ():
        B=adv(B,lambda m:m.children((5,6),aryl),beam,MID if k%3==0 else POSE,2)
        if not B: break
        hist+=B; top.append(B[0][0]); log('rings',k,'J %.4f'%B[0][0],[len(r) for r in B[0][1].R],{a:round(B[0][2][a],2) for a in('V0','vdw','vm','kz','zo','klat')},'t %.0f'%(time.time()-t0),flush=True); pickle.dump(hist,open(sys.argv[5],'wb'))
        if len(top)>3 and min(top[-2:])>min(top[:-2])-.002: break
        if time.time()-t0>lim: break
    B=anneal(P,hist,adv,groups,aryl,t0,lim,log,hist,beam=beam)
    # FIX (next line): the final six are six different structures, not one structure in several poses
    best=distinct(sorted(hist,key=lambda t:cost(t[0],t[1])),6); F=sorted(P.map(rf,[(m,p,ALL,5) for _,m,p in best],chunksize=1),key=lambda t:t[0]); F=relief(P,F,6,6,MID+['sc']) if RELIEF else F; log('final',[(round(f[0],4),[len(r) for r in f[1].R],dict(f[1].G)) for f in F],flush=True); pickle.dump(dict(final=F,hist=hist),open(sys.argv[5],'wb')); return F
if __name__=='__main__':
    import collections
    J_=pickle.load(open(sys.argv[4],'rb')); setcfg(J_['cube']); RELIEF=J_.get('relief',False)
    kw=J_.get('kw',{}); kw['seed']=[(A.Mol(**m) if isinstance(m,dict) else m,p) for m,p in kw['seed']] if kw.get('seed') else None
    with Pool(J_.get('nproc',4)) as P: search(P,J_['cube'],**kw)
