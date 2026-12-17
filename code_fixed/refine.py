"""refine - least-squares fitting of tip, pose and (optionally) every atom to a merged multi-height df volume, in Hz"""
import os,sys,numpy as np,time
from multiprocessing import get_context
from scipy import ndimage as ndi
import fdbm
TIP0=dict(V0=15.,amp=1.8,klat=.4,vdw=1.2,vm=1.,kz=.8); POSE=['dx','dy','th','sc','zo']; SHAPE=['tx','ty','qx','qy','qz']
SCALE=dict(V0=3.,amp=.2,klat=.08,vdw=.15,vm=.5,kz=.06,dx=.08,dy=.08,th=1.5,sc=.01,zo=.08,tx=.08,ty=.08,qx=.08,qy=.08,qz=.08,ax=.1,ay=.1,a1=.1,a2=.1)
LIM=dict(V0=(2,200),amp=(.3,3.2),klat=(.08,1.6),vdw=(.1,3.),vm=(0,12),kz=(.25,1.3),sc=(.93,1.06),zo=(2.6,5.8),tx=(-1.2,1.2),ty=(-1.2,1.2),qx=(-1.,1.),qy=(-1.,1.),qz=(-1.,1.),ax=(-1.6,1.6),ay=(-1.6,1.6),a1=(-1.5,1.5),a2=(-1.5,1.5))
def coords(X0,p,off=None):
    r=X0.copy(); x,y=X0[:,0]/5,X0[:,1]/5; r[:,2]=X0[:,2]+p.get('tx',0)*x+p.get('ty',0)*y+p.get('qx',0)*x*x+p.get('qy',0)*y*y+p.get('qz',0)*x*y
    if p.get('zf') is not None:      # smooth height field given at control points (ring centres)
        C,z=p['zf']; D2=(X0[:,0][:,None]-C[:,0])**2+(X0[:,1][:,None]-C[:,1])**2; w=np.exp(-.5*(D2-D2.min(1,keepdims=True))/1.3**2); r[:,2]+=(w@z)/w.sum(1)
    if off is not None: r=r+off
    a=np.radians(p['th']); xy=r[:,:2]*p['sc']; r[:,0]=np.cos(a)*xy[:,0]-np.sin(a)*xy[:,1]+p['dx']; r[:,1]=np.sin(a)*xy[:,0]+np.cos(a)*xy[:,1]+p['dy']; return r
def simulate(el,R,c,p,so,step=.25,dens=None,box=None,dz=.1):
    sim=fdbm.FDBM(so,V0=p['V0'],amp=p['amp'],klat=p['klat'],vdw=p['vdw'],vm=p['vm'],step=step,dz=dz,tilt=(p.get('ax',0.),p.get('ay',0.)),aniso=(p.get('a1',0.),p.get('a2',0.))); z=(c['z']-c['z'].min())*p['kz']+p['zo']; xs,ys,zs,d=sim.df(el,R,box or c['box'],z.min(),z.max()+.01,dens=dens)
    i=np.clip((z-zs[0])/(zs[1]-zs[0]),0,len(zs)-1.001); a=i.astype(int); f=(i-a)[:,None,None]; return xs,ys,d[a]*(1-f)+d[np.minimum(a+1,len(zs)-1)]*f,sim
def sample(xs,ys,S,x,y):
    g=np.meshgrid((y-ys[0])/(ys[1]-ys[0]),(x-xs[0])/(xs[1]-xs[0]),indexing='ij'); return np.array([ndi.map_coordinates(q,g,order=1,mode='nearest') for q in S])
_C={}
PW=.04
def _res(a):
    el,R,p=a; c=_C['c']; xs,ys,S,_=simulate(el,R,c,p,_C['so'],box=_C['box']); S=sample(xs,ys,S,_C['x'],_C['y']); return ((S-_C['E'])*_C['w'])[_C['m']]
class Ser:
    def map(s,f,x,chunksize=1): return [f(i) for i in x]
    def apply(s,f,a): return f(*a)
    def terminate(s): pass
class Fitter:
    def __init__(s,c,so,hold=(),nproc=4,stride=2,tight=True):
        """hold: indices of heights kept out of the fit (the cross-validation set)"""
        k=np.array([i for i in range(len(c['z'])) if i not in hold]); s.c=dict(c,z=c['z'][k],E=c['E'][k]); s.full=c; s.hold=list(hold); s.z0=c['z'].min(); s.so=so; x,y=c['x'][::stride],c['y'][::stride]; E=s.c['E'][:,::stride,::stride]; m=c['W'][::stride,::stride][None]&np.isfinite(E); sd=np.array([e[q].std() for e,q in zip(E,m)]); w=(1/np.maximum(sd,.4*np.median(sd)))[:,None,None]/np.sqrt(m.sum())
        zc=dict(s.c); zc['z']=np.r_[s.c['z']]; box=c['box']; j,i=np.where(c['W']); bx=(np.floor(c['x'][i.min()]-.5),np.ceil(c['x'][i.max()]+.5),np.floor(c['y'][j.min()]-.5),np.ceil(c['y'][j.max()]+.5)); s.offz=s.c['z'].min()-s.z0
        _C.update(c=s.c,so=so,x=x,y=y,E=np.nan_to_num(E),m=m,w=np.broadcast_to(w,E.shape),box=bx); s.pool=get_context('fork').Pool(nproc) if nproc>1 else Ser(); s.n=int(m.sum())
    def q(s,p): d=dict(p); d['zo']=p['zo']+s.offz*p['kz']; return d
    def fit(s,el,X0,p0,free,iters=12,prior=None,log=None,off0=None,atoms=None,restr=None,lam=1e-2,tol=2e-4):
        """free: names of scalar parameters. atoms: list of (atom,axis) refined individually; restr(R_local)->residual vector of chemical restraints"""
        p=dict(p0); off=np.zeros_like(X0) if off0 is None else off0.copy(); prior=prior or {}; atoms=atoms or []
        def pr(p): return np.array([(p[k]-m)/sd for k,(m,sd) in prior.items()])*PW
        def extra(p,off): return np.r_[pr(p),restr(X0+off) if restr else []]
        def job(p,off): return el,coords(X0,p,off),s.q(p)
        r=s.pool.apply(_res,(job(p,off),)); e=extra(p,off); F=(r@r)+(e@e)
        for it in range(iters):
            P=[];H=[]
            for k in free: h=SCALE[k]*.25; h=-h if k in LIM and p[k]+h>LIM[k][1] else h; q=dict(p); q[k]+=h; P.append((q,off)); H.append(h)
            for (i,ax) in atoms: o=off.copy(); o[i,ax]+=.04; P.append((p,o)); H.append(.04)
            J=np.array([(v-r)/h for v,h in zip(s.pool.map(_res,[job(*q) for q in P],chunksize=1),H)]).T; Je=np.array([(extra(*q)-e)/h for q,h in zip(P,H)]).T if len(e) else np.zeros((0,len(P)))
            A=J.T@J+Je.T@Je; g=J.T@r+Je.T@e; sc=np.r_[[SCALE[k] for k in free],np.full(len(atoms),.08)]; ok=False; cand=[]
            for l in (lam*.1,lam,lam*10,lam*100):
                D=np.diag(A)+1e-9; st=-np.linalg.solve(A+np.diag(l*D+1e-6/sc**2*0+l*1e-3/sc**2),g); st=np.clip(st,-3*sc,3*sc); q=dict(p); o=off.copy()
                for k,v in zip(free,st): q[k]=float(np.clip(q[k]+v,*LIM.get(k,(-1e9,1e9))))
                for (i,ax),v in zip(atoms,st[len(free):]): o[i,ax]+=v
                cand.append((l,q,o))
            R=s.pool.map(_res,[job(q,o) for _,q,o in cand],chunksize=1); best=min(((v@v)+(lambda x:x@x)(extra(q,o)),i) for i,(v,(_,q,o)) in enumerate(zip(R,cand)))
            if best[0]>=F: lam*=30; 
            if best[0]>=F and lam>50: break
            if best[0]<F: dF=(F-best[0])/F; F=best[0]; lam,p,off=cand[best[1]]; lam=max(lam,1e-5); r=R[best[1]]; e=extra(p,off)
            else: continue
            if log: log(it,round(np.sqrt(F),4),{k:round(p[k],3) for k in free},flush=True)
            if dF<tol: break
        s.J=J if 'J' in dir() else None; return p,off,float(np.sqrt(r@r))
    def report(s,el,X0,p,off=None,step=.25):
        """agreement at every height, marking the held-out ones"""
        c=s.full; R=coords(X0,p,off); xs,ys,S,_=simulate(el,R,c,p,s.so,step=step); S=sample(xs,ys,S,c['x'],c['y']); out=[]
        for i,(a,e) in enumerate(zip(S,c['E'])):
            m=c['W']&np.isfinite(e); h=lambda q:ndi.gaussian_filter(np.where(m,q,0),1.5)-ndi.gaussian_filter(np.where(m,q,0),7); hp=np.corrcoef(h(a)[m],h(np.nan_to_num(e))[m])[0,1]; out.append((float(c['z'][i]),i in s.hold,float(np.corrcoef(a[m],e[m])[0,1]),float(hp),float(np.sqrt(((a-e)[m]**2).mean())/np.sqrt((e[m]**2).mean()))))
        return out,S
    def close(s): s.pool.terminate()
