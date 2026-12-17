"""afmsolve - find molecular structures from constant-height CO-tip nc-AFM images.
Engine: the C++ probe-particle core of PPAFM (github.com/Probe-Particle/ppafm), driven directly through ctypes.
Build it first:  g++ -fPIC -std=c++11 -O3 -march=native -fopenmp -shared ppafm/cpp/ProbeParticle.cpp -o PP.so   (see README)"""
import ctypes as C, os, sys, json, pickle, contextlib
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import minimize
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')
SO=os.environ.get('PPSO',os.path.join(os.path.dirname(os.path.abspath(__file__)),'PP.so'))
EV=16.0217656; KC=14.3996448915; PX=0.3; CC=1.41
# PPAFM default Lennard-Jones table (radius A, depth eV)
LJ={'H':(1.487,.000681),'B':(2.08,.003729),'C':(1.908,.003729),'N':(1.78,.007372),'O':(1.6612,.009106),'F':(1.75,.002645),'S':(2.0,.010841),'Cl':(1.948,.011491),'Br':(2.22,.013876)}
@contextlib.contextmanager
def quiet():
    sys.stdout.flush(); o=os.dup(1); n=os.open(os.devnull,os.O_WRONLY); os.dup2(n,1)
    try: yield
    finally: C.CDLL(None).fflush(None); os.dup2(o,1); os.close(o); os.close(n)
# ---------------------------------------------------------------- simulator
class PP:
    def __init__(s,klat=.5,krad=30.,l0=4.,k0=1800.,f0=30210.,amp=1.0,q=0.,kind=2,step=PX,dz=.2,tol=1e-6,tilt=(0.,0.)):
        s.L=C.CDLL(SO); s.__dict__.update(klat=klat,krad=krad,l0=l0,k0=k0,f0=f0,amp=amp,q=q,kind=kind,step=step,dz=dz,tilt=tuple(tilt))
        s.L.setRelax.argtypes=[C.c_int,C.c_double,C.c_double,C.c_double]; s.L.setTip.argtypes=[C.c_double,C.c_double,C.c_void_p,C.c_void_p]; s.L.setRelax(500,tol,.5,.1)
    def df(s,el,R,box,z0,z1,q=None):
        """df(z,y,x) in Hz for probe heights z0..z1 (A, above z=0 of R)"""
        st=s.step; R=np.array(R,float); pad=3.; zb=max(1.,z0-s.amp/2-1.2); o=np.array([box[0]-pad,box[2]-pad,zb])
        n=np.array([int(round((box[1]-box[0]+2*pad)/st)),int(round((box[3]-box[2]+2*pad)/st)),int(round((z1-zb+s.amp/2+1.2)/.1))],np.int32)
        cell=np.diag([n[0]*st,n[1]*st,n[2]*.1]).astype(float); F=np.zeros((n[2],n[1],n[0],3)); s.F=F; Ra=np.ascontiguousarray(R-o)
        pr=np.array([LJ[e] for e in el]); rO,eO=LJ['O']; Rm=pr[:,0]+rO; e=np.sqrt(pr[:,1]*eO); c=np.ascontiguousarray(np.c_[2*e*Rm**6,e*Rm**12]); p=lambda a:a.ctypes.data_as(C.c_void_p)
        s.L.setGridN(p(n)); s.L.setGridCell(p(cell)); s.L.setFF_Fpointer(p(F)); s.L.setFF_Epointer(None); s.L.getLennardJonesFF(len(Ra),p(Ra),p(c))
        if s.q and q is not None: kq=np.ascontiguousarray(-KC*s.q*np.array(q,float)); s.L.getCoulombFF(len(Ra),p(Ra),p(kq),s.kind)
        np.clip(F,-30,30,out=F); X=box[0]+st*np.arange(int(round((box[1]-box[0])/st))+1); Y=box[2]+st*np.arange(int(round((box[3]-box[2])/st))+1)
        m=int(round(s.amp/s.dz)); nz=int(np.ceil((z1-z0)/s.dz-1e-9))+1; Z=z0-s.amp/2+s.dz*np.arange(nz+m)
        T=np.zeros((len(X),len(Y),len(Z),3)); T[...,0]=(X-o[0])[:,None,None]; T[...,1]=(Y-o[1])[None,:,None]; T[...,2]=(Z[::-1]-zb+s.l0)[None,None]
        rs=np.zeros_like(T); fs=np.zeros_like(T); a=np.array([s.tilt[0],s.tilt[1],0.]); k=np.array([s.klat,s.klat,0.])/-EV; s.L.setTip(s.l0,s.krad/-EV,p(a),p(k))
        s.L.relaxTipStrokes_omp(len(X),len(Y),1,1,len(Z),p(T),p(rs),p(fs),None)
        g=np.gradient(fs[...,::-1,2].transpose(2,1,0),s.dz,axis=0); t=np.linspace(-1,1,m+1); w=np.sqrt(np.clip(1-t*t,0,None)); w/=w.sum()
        D=np.stack([np.tensordot(w,g[i:i+m+1],1) for i in range(nz)]); return X,Y,z0+s.dz*np.arange(nz),-s.f0/(2*s.k0)*D*EV
# ---------------------------------------------------------------- image metric
def lcn(im,px=PX):
    """band-pass + local contrast normalisation: removes slow height/brightness changes across the molecule"""
    b=ndi.gaussian_filter(im,.2/px)-ndi.gaussian_filter(im,1.6/px); return b/(np.sqrt(ndi.gaussian_filter(b*b,1.8/px))+.12*b.std())
def wncc(S,E,W):
    h,k=min(S.shape[0],W.shape[0]),min(S.shape[1],W.shape[1]); S=S[:h,:k];W=W[:h,:k];E=E[:h,:k]; s=W.sum(); a=S-(S*W).sum()/s; b=E-(E*W).sum()/s
    return float((a*b*W).sum()/np.sqrt((a*a*W).sum()*(b*b*W).sum()))
def simscore(sim,el,X,E,zo,q=None,full=False):
    with quiet(): _,_,_,d=sim.df(el,X,E['box'],zo,zo,q)
    S=lcn(np.clip(d[0],-60,60)); r=wncc(S,E['e'],E['W']); return (r,S,d[0]) if full else r
# ---------------------------------------------------------------- geometry of a growing molecule
GA=('=O','OH','CH3','NH2','COOH','Cl','Br'); GROUPS=['=O','OH','CH3','NH2','COOH','N','NH','O','S','CH2']
def polygon(p,q,n):
    a=2*np.pi/n; v=q-p; c=q; out=[]
    for _ in range(n-2): v=np.array([np.cos(a)*v[0]-np.sin(a)*v[1],np.sin(a)*v[0]+np.cos(a)*v[1]]); c=c+v; out.append(c)
    return out
class Mol:
    def __init__(s,V,B,R,G=None,sc=1.): s.V=[np.array(v,float) for v in V]; s.B=set(map(tuple,B)); s.R=[tuple(r) for r in R]; s.G=dict(G or {}); s.sc=sc
    def copy(s): return Mol(s.V,s.B,s.R,s.G,s.sc)
    def deg(s):
        d=np.zeros(len(s.V),int)
        for a,b in s.B: d[a]+=1; d[b]+=1
        return d
    def out(s,i):
        nb=[x if y==i else y for x,y in s.B if i in(x,y)]; u=2*s.V[i]-s.V[nb[0]]-s.V[nb[1]]; return u/np.hypot(*u)
    def key(s):
        return str((sorted((len(r),)+tuple(np.round(np.mean([s.V[i] for i in r],0)/.8).astype(int).tolist()) for r in s.R),sorted((g,)+tuple(np.round(s.V[i]/.8).astype(int).tolist()) for i,g in s.G.items())))
    def clash(s):
        V=np.array(s.V); D=np.hypot(*(V[:,None]-V[None]).transpose(2,0,1)); np.fill_diagonal(D,9)
        for a,b in s.B: D[a,b]=D[b,a]=9
        return D.min()<2.05
    def children(s,sizes=(5,6),aryl=True):
        V=np.array(s.V); d=s.deg()
        for a,b in sorted(s.B):
            rr=[r for r in s.R if a in r and b in r]
            if len(rr)!=1: continue
            rc=V[list(rr[0])].mean(0); e=V[b]-V[a]; l=e[0]*(rc[1]-V[a][1])-e[1]*(rc[0]-V[a][0]); p,q=(a,b) if l<0 else (b,a)
            for n in sizes:
                m=s.copy(); idx=[]; ok=True
                for w in polygon(V[p],V[q],n):
                    D=np.hypot(*(np.array(m.V)-w).T); j=int(D.argmin())
                    if D[j]<.6: idx.append(j)
                    elif D[j]<1.15: ok=False; break
                    else: m.V.append(w); idx.append(len(m.V)-1)
                ring=[q]+idx+[p]
                if not ok or len(set(ring))<n: continue
                for x,y in zip(ring,ring[1:]+ring[:1]): m.B.add((min(x,y),max(x,y)))
                d3=m.deg()
                if d3.max()>3 or any(d3[i]>2 and g!='Nq' for i,g in m.G.items()): continue
                cr=np.mean([m.V[i] for i in ring],0)
                if any(np.hypot(*(np.mean([m.V[i] for i in r],0)-cr))<1.9 for r in m.R) or m.clash(): continue
                m.R.append(tuple(ring)); yield m
        if aryl:
            for i in [k for k in np.where(d==2)[0] if k not in s.G]:
                u=s.out(i); m=s.copy(); c=V[i]+u*(1.48+CC); k=len(m.V); t0=np.arctan2(-u[1],-u[0])
                m.V+=[c+CC*np.array([np.cos(t0+j*np.pi/3),np.sin(t0+j*np.pi/3)]) for j in range(6)]
                m.B|={(min(k+j,k+(j+1)%6),max(k+j,k+(j+1)%6)) for j in range(6)}|{(int(i),k)}; m.R.append(tuple(range(k,k+6)))
                if not m.clash(): yield m
    def decorated(s,groups):
        d=s.deg()
        for i in range(len(s.V)):
            if i in s.G: continue
            for g in (groups if d[i]==2 else ['Nq'] if 'N' in groups else []):
                if g in GA and np.hypot(*(np.array([v for k,v in enumerate(s.V) if k!=i])-(s.V[i]+s.out(i)*1.36)).T).min()<2.: continue
                m=s.copy(); m.G[i]=g; yield m
    def atoms(s):
        d=s.deg(); el=['C']*len(s.V); X=[np.r_[v,0.] for v in s.V]
        for i in range(len(s.V)):
            g=s.G.get(i)
            if d[i]==3:
                if g=='Nq': el[i]='N'
                continue
            u=s.out(i); t=np.array([-u[1],u[0]]); p=s.V[i]
            def add(e,r,a,z=0.): el.append(e); X.append(np.r_[p+r*u+a*t,z])
            if g is None: add('H',1.09,0)
            elif g in('N','O','S'): el[i]=g
            elif g=='NH': el[i]='N'; add('H',1.01,0)
            elif g=='CH2': add('H',.63,0,.89); add('H',.63,0,-.89)
            elif g=='=O': add('O',1.22,0)
            elif g=='OH': add('O',1.36,0); add('H',1.68,.91)
            elif g=='Cl': add('Cl',1.74,0)
            elif g=='Br': add('Br',1.89,0)      # added: aryl C-Br bond length
            elif g=='NH2': add('N',1.38,0); add('H',1.88,.87); add('H',1.88,-.87)
            elif g=='CH3': add('C',1.51,0); add('H',1.87,0,1.03); add('H',1.87,.89,-.51); add('H',1.87,-.89,-.51)
            elif g=='COOH': add('C',1.48,0); add('O',2.09,1.05); add('O',2.15,-1.17); add('H',3.1,-1.)
        return el,np.array(X)
    def move(s,dx,dy,th,sc=1.):
        V=np.array(s.V); c=V.mean(0); a=np.radians(th); Q=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]); m=s.copy(); m.V=list((V-c)@Q.T*sc+c+[dx,dy]); m.sc=s.sc*sc; return m
# ---------------------------------------------------------------- blind two-phase search
E=None; SIM=None
def outside(X,E):
    """share of atoms placed where the measured image shows no molecule"""
    i=np.round((X[:,1]-E['y'][0])/PX).astype(int); j=np.round((X[:,0]-E['x'][0])/PX).astype(int); W=E['W']; ok=(i>=0)&(j>=0)&(i<W.shape[0])&(j<W.shape[1]); v=np.zeros(len(X)); v[ok]=W[i[ok],j[ok]]; return float((v<.5).sum())/10
def ev(a): m,zo=a; el,X=m.atoms(); return simscore(SIM,el,X,E,zo)-.1*outside(X,E)
def refine(a):
    m,zo,n=a
    def f(p): return -ev((m.move(p[0]*.2,p[1]*.2,p[2]*4,1+p[4]*.02),zo+p[3]*.1)) if 2.6<zo+p[3]*.1<4.6 and .93<=m.sc*(1+p[4]*.02)<=1.05 else 1
    o=minimize(f,np.zeros(5),method='Nelder-Mead',options=dict(maxfev=n,initial_simplex=np.vstack([np.zeros(5),np.eye(5)]))); p=o.x
    return -o.fun,m.move(p[0]*.2,p[1]*.2,p[2]*4,1+p[4]*.02),zo+p[3]*.1
def search(pool,E_,beam=40,maxr=10,sizes=(5,6),aryl=True,nref=28,groups=GROUPS,deco=8,lam=.005,per=6,log=print,seeds=None):
    H=[]
    def advance(B,kids,nb):
        ch={}
        for s,m,zo in B:
            for c in kids(m): ch.setdefault(c.key(),(c,zo))
        ch=list(ch.values())
        if not ch: return [],0
        sc=np.array(pool.map(ev,ch,chunksize=16)); o=np.argsort(sc)[::-1][:nb]; return sorted(pool.map(refine,[(ch[i][0],ch[i][1],nref) for i in o]),key=lambda t:-t[0]),len(ch)
    sd=seeds if seeds else [(Mol([np.array([cx+CC*np.cos(np.radians(th+60*j)),cy+CC*np.sin(np.radians(th+60*j))]) for j in range(6)],[(min(j,(j+1)%6),max(j,(j+1)%6)) for j in range(6)],[range(6)]),zo) for cx,cy in E_['ring'] for th in range(0,60,12) for zo in(3.2,3.7)]
    sc=pool.map(ev,sd,chunksize=16); B=pool.map(refine,[(sd[i][0],sd[i][1],nref) for i in np.argsort(sc)[::-1][:beam]]); sk=list(B) if seeds else []; tops=[]
    for k in range(1,maxr):
        B,n=advance(B,lambda m:m.children(sizes,aryl),beam)
        if not B: break
        sk+=B; tops.append(B[0][0]); log('skeleton',k+1,round(B[0][0],3),[len(r) for r in B[0][1].R],'n',n,flush=True)
        if k>4 and max(tops[-2:])<max(tops[:-2])-.02: break
    H+=sk
    if not deco: return sorted([(s-lam*len(m.R),s,m,zo) for s,m,zo in H],key=lambda t:-t[0])
    mx=max(s for s,_,_ in sk); by={}
    for t in sorted(sk,key=lambda t:-t[0]): by.setdefault(len(t[1].R),[]).append(t)
    for r,L in sorted(by.items()):
        if r<3 or L[0][0]<mx-.10: continue
        B=L[:per]; last=B[0][0]; top=B[0]
        for _ in range(deco):
            B,n=advance(B,lambda m:m.decorated(groups),8)
            if not B: break
            H+=B; 
            if B[0][0]>top[0]: top=B[0]
            if B[0][0]<last+.004: break
            last=B[0][0]
        log('decorated',r,'rings',round(top[0],3),[len(x) for x in top[1].R],list(top[1].G.values()),flush=True)
    return sorted([(s-lam*(len(m.R)+len(m.G)),s,m,zo) for s,m,zo in H],key=lambda t:-t[0])
def _init(e,kw): global E,SIM; E=e; SIM=PP(**kw)
# ---------------------------------------------------------------- pose fit of a complete candidate (flexible height profile)
def build(smi,mirror=False,seed=7):
    m=Chem.AddHs(Chem.MolFromSmiles(smi))
    if AllChem.EmbedMolecule(m,randomSeed=seed)!=0: AllChem.EmbedMolecule(m,randomSeed=seed,useRandomCoords=True)
    AllChem.MMFFOptimizeMolecule(m,maxIters=3000); R=m.GetConformer().GetPositions(); h=[a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()>1]; c=R[h].mean(0); U=np.linalg.svd(R[h]-c)[2]
    if np.linalg.det(U)<0: U[2]*=-1
    AllChem.ComputeGasteigerCharges(m); X=(R-c)@U.T; X=X*np.array([1,-1,-1.]) if mirror else X; return [a.GetSymbol() for a in m.GetAtoms()],X,np.array([a.GetDoubleProp('_GasteigerCharge') for a in m.GetAtoms()])
def place(X,th,s=1.,w=(0,)*5):
    a=np.radians(th); r=X.copy(); r[:,:2]=(X[:,:2]*s)@np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]).T; x,y=X[:,0]/5,X[:,1]/5; r[:,2]=X[:,2]+w[0]*x+w[1]*y+w[2]*x*x+w[3]*y*y+w[4]*x*y; return r
def posefit(a):
    """a: dict(img,name,smi|el+X, mirror, sim, start(optional 5 params), it). returns score and pose"""
    try:
        E=pickle.load(open(a['img'],'rb')); el,X,q=build(a['smi'],a.get('mirror',False)) if 'smi' in a else (a['el'],np.array(a['X']),None); sim=PP(**a.get('sim',{})); gx,gy=np.meshgrid(E['x'],E['y']); w=E['W'][:gx.shape[0],:gx.shape[1]]
        c=np.array([(gx*w).sum(),(gy*w).sum()])/w.sum()
        def P(p): r=place(X,p[2]*10,1+p[4]*.02,tuple(np.array(p[5:10])*.15) if len(p)>5 else (0,)*5); r[:,2]-=np.median(r[:,2]); r[:,:2]+=c+np.array(p[:2])*.5; return r
        def f(p): return 1. if not(2.5<p[3]<4.9) or abs(p[4])>3.5 or np.abs(p[5:]).max(initial=0)>7 else -simscore(sim,el,P(p),E,p[3],q)
        if a.get('start') is not None: pk=[(0,)+tuple(a['start'])]
        else:
            g=sorted((f((dx,dy,t/10,z,0)),dx,dy,t/10,z,0.) for t in a.get('angs') or range(0,360,a.get('da',15)) for z in(3.2,3.7) for dx in a.get('d',(-2,0,2)) for dy in a.get('d',(-2,0,2))); pk=[]
            for x in g:
                if all(abs((x[3]*10-y[3]*10+180)%360-180)>20 or abs(x[1]-y[1])+abs(x[2]-y[2])>2 for y in pk): pk.append(x)
                if len(pk)>=3: break
        o=min((minimize(f,x[1:6],method='Nelder-Mead',options=dict(maxfev=110,initial_simplex=np.array([x[1:6]]*6)+np.vstack([np.zeros(5),np.diag([1,1,.6,.2,1])]))) for x in pk),key=lambda o:o.fun); p,v=o.x,o.fun
        p0=np.r_[p,np.zeros(5)]; o=minimize(f,p0,method='Nelder-Mead',options=dict(maxfev=a.get('it',240),adaptive=True,initial_simplex=np.vstack([p0]+[p0+np.eye(10)[i]*(.3,.3,.2,.1,.5,1,1,1,1,1)[i] for i in range(10)])))
        if o.fun<v: p,v=o.x,o.fun
        return dict({k:a.get(k) for k in('name','smi','mirror','tag')},img=os.path.basename(a['img']),score=-float(v),par=[float(t) for t in p],el=el,X=P(p).tolist())
    except Exception as e: return dict(name=a['name'],smi=a.get('smi'),mirror=a.get('mirror'),tag=a.get('tag'),img=os.path.basename(a['img']),score=-1.,err=repr(e)[:200])
def from_fit(r,W,E,hold=.5):
    """turn a fitted complete molecule into an editable ring skeleton, keeping only rings that lie inside weight map W"""
    m=Chem.MolFromSmiles(r['smi']); n=m.GetNumAtoms(); X=np.array(r['X'])[:n,:2]; keep=[]
    for q in Chem.GetSymmSSSR(m):
        q=list(q); c=X[q].mean(0); i=int(round((c[1]-E['y'][0])/PX)); j=int(round((c[0]-E['x'][0])/PX))
        if 0<=i<W.shape[0] and 0<=j<W.shape[1] and W[i,j]>hold: keep.append(q)
    if not keep: return None
    at=sorted({i for q in keep for i in q}); ix={a:k for k,a in enumerate(at)}; B=[tuple(sorted((ix[b.GetBeginAtomIdx()],ix[b.GetEndAtomIdx()]))) for b in m.GetBonds() if b.GetBeginAtomIdx() in ix and b.GetEndAtomIdx() in ix]
    R=[]
    for q in keep:     # order ring atoms cyclically
        o=[q[0]]; nb={i:[b.GetOtherAtomIdx(i) for b in m.GetAtomWithIdx(i).GetBonds() if b.GetOtherAtomIdx(i) in q] for i in q}
        while len(o)<len(q): o.append([k for k in nb[o[-1]] if k not in o][0])
        R.append(tuple(ix[k] for k in o))
    M=Mol(X[at],B,R); d=M.deg()
    for a in at:
        t=m.GetAtomWithIdx(a); s=t.GetSymbol()
        if d[ix[a]]==2 and s!='C': M.G[ix[a]]='NH' if s=='N' and t.GetTotalNumHs() else s
        elif d[ix[a]]==2 and t.GetTotalNumHs()==2 and not t.GetIsAromatic(): M.G[ix[a]]='CH2'
    M.sc=min(max(1+r['par'][4]*.02,.94),1.04); return M
if __name__=='__main__':
    from multiprocessing import Pool
    mode,jf,of=sys.argv[1:4]; J=json.load(open(jf)); NP=int(os.environ.get('NPROC',os.cpu_count()))
    if mode=='pose':
        with Pool(NP) as p, open(of,'a') as f:
            for r in p.imap_unordered(posefit,J): f.write(json.dumps(r)+'\n'); f.flush()
    else:
        for j in J:
            e=pickle.load(open(j['img'],'rb')); sd=[(Mol(**m),z) for m,z in pickle.load(open(j['seedfile'],'rb'))] if j.get('seedfile') else None; print('==',j['name'],flush=True); kw=j.get('sim',{})
            with Pool(NP,_init,(e,kw)) as p: h=search(p,e,seeds=sd,**j.get('kw',{}))
            pickle.dump([(a,b,dict(V=np.array(m.V),B=sorted(m.B),R=m.R,G=m.G,sc=m.sc),z) for a,b,m,z in h[:400]],open(of+j['name']+'.sk','wb')); print('done',j['name'],round(h[0][1],3),[len(r) for r in h[0][2].R],list(h[0][2].G.values()),flush=True)
