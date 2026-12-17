"""lafmstack - merge many constant-height scans of one molecule into a low-noise 3D, multi-channel data set.

Adapted from Localization AFM (Heath et al., Nature 594, 385, 2021): align particles -> expand pixels -> localise
features in every frame -> accumulate.  Scans taken at different tip heights are not repeats of one image, so signals
are merged by local regression along height, which averages noise without blurring real height changes."""
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import minimize
PX=0.1                                           # A per pixel of the expanded grid (bicubic, as in LAFM)
def bandpass(im,lo=.35,hi=1.8,px=PX): return ndi.gaussian_filter(im,lo/px)-ndi.gaussian_filter(im,hi/px)
def norm(b,M):
    v=b[M]; return (b-v.mean())/(v.std()+1e-12)
def resample(im,x,y,X,Y,order=3):
    ix=np.interp(X,x,np.arange(len(x))); iy=np.interp(-Y,-y,np.arange(len(y))); return ndi.map_coordinates(im,np.meshgrid(iy,ix,indexing='ij'),order=order,mode='nearest')
def make_frames(recs,box,ztol=.05,px=PX,channels=('df','I')):
    """recs: list of dict(df,I,topo,x,y,z). Returns frames on a common grid with a mask of pixels truly taken at height z"""
    X=np.arange(box[0],box[1]+1e-9,px); Y=np.arange(box[2],box[3]+1e-9,px); F=[]
    for r in recs:
        fresh=np.abs(r['topo']-r['z'])<ztol
        fresh&=ndi.uniform_filter(fresh.astype(float),7)>.6
        l,n=ndi.label(fresh); 
        if n: fresh=l==(np.bincount(l.ravel())[1:].argmax()+1)
        f=dict(z=r['z'],name=r.get('name'),t=r.get('t'),group=r.get('group',0))
        M=resample(fresh.astype(float),r['x'],r['y'],X,Y,1)>.99; f['M']=ndi.binary_erosion(M,iterations=2,border_value=1)
        for c in channels: f[c]=resample(r[c],r['x'],r['y'],X,Y)
        F.append(f)
    return X,Y,F
def flag_lines(f,px=PX,k=6.):
    """mask scan lines with tip jumps: line-to-line difference far outside the normal spread"""
    d=f['df']; hp=d-ndi.median_filter(d,size=(int(1.2/px)|1,1)); s=1.4826*np.median(np.abs(hp[f['M']]))+1e-9; bad=(np.abs(hp)>k*max(s,.15)); rows=(bad&f['M']).sum(1)>int(1.0/px); B=np.zeros_like(bad); 
    for i in np.where(rows)[0]:
        c=np.where(bad[i])[0]; B[max(0,i-2):i+3,max(0,c.min()-5):c.max()+6]=True
    f['M']=f['M']&~B; return int(rows.sum())
def warp(im,p,X,Y,order=1,cval=np.nan):
    """p=(dx,dy,theta_deg,sx,sy,shear): output(X) = im(A X + d), about the grid centre"""
    dx,dy,th,sx,sy,sh=p; cx,cy=X.mean(),Y.mean(); gx,gy=np.meshgrid(X-cx,Y-cy); a=np.radians(th); u=(1+sx)*gx+sh*gy; v=(1+sy)*gy; xx=np.cos(a)*u-np.sin(a)*v+cx+dx; yy=np.sin(a)*u+np.cos(a)*v+cy+dy
    px=X[1]-X[0]; return ndi.map_coordinates(im,[(yy-Y[0])/px,(xx-X[0])/px],order=order,mode='constant',cval=cval)
def simil(A,MA,B,MB,W):
    m=MA&MB&W; 
    if m.sum()<400: return -1.
    a=A[m]-A[m].mean(); b=B[m]-B[m].mean(); return float((a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum()+1e-12))
def reg_pair(ref,Mr,im,Mi,X,Y,W,p0=(0,)*6,affine=False,rot=False,maxshift=2.4):
    """align im to ref: coarse FFT shift, then sub-pixel refinement (optionally rotation and scan-drift affine)"""
    st=2; P0=np.array(p0,float); sx=X[::st]; sy=Y[::st]; R=ref[::st,::st]; MR=Mr[::st,::st]; w=W[::st,::st]; I=np.where(Mi,im,0.); Mf=Mi.astype(float)
    def f(q,full=False):
        p=np.zeros(6); p[:2]=q[:2]
        if rot: p[2]=q[2]*3
        if affine: p[3:]=np.array(q[-3:])*.01
        p=p+P0
        if np.abs(p[3:]-P0[3:]).max()>.06: return 1.
        px=X[1]-X[0]; cx,cy=X.mean(),Y.mean(); gx,gy=np.meshgrid(sx-cx,sy-cy); a=np.radians(p[2]); u=(1+p[3])*gx+p[5]*gy; v=(1+p[4])*gy; c=[(np.sin(a)*u+np.cos(a)*v+cy+p[1]-Y[0])/px,(np.cos(a)*u-np.sin(a)*v+cx+p[0]-X[0])/px]
        J=ndi.map_coordinates(I,c,order=1,mode='constant'); m=ndi.map_coordinates(Mf,c,order=0,mode='constant')>.5; return -simil(R,MR,J,m,w)
    n=2+(1 if rot else 0)+(3 if affine else 0); best=min(((f(np.r_[[dx,dy],np.zeros(n-2)]),dx,dy) for dx in np.arange(-maxshift,maxshift+.01,.3) for dy in np.arange(-maxshift,maxshift+.01,.3)))
    q0=np.r_[best[1:],np.zeros(n-2)]; S=np.vstack([q0]+[q0+np.eye(n)[i]*(.2 if i<2 else .6) for i in range(n)]); o=minimize(f,q0,method='Nelder-Mead',options=dict(maxfev=80*n,initial_simplex=S,xatol=.004,fatol=1e-6)); q=o.x; p=np.zeros(6); p[:2]=q[:2]
    if rot: p[2]=q[2]*3
    if affine: p[3:]=q[-3:]*.01
    return p+P0,-o.fun
def register(F,X,Y,W,ref=0,affine=False,iters=2,log=print):
    """chain alignment through neighbouring heights, then refine every frame against the leave-one-out merged volume"""
    o=np.argsort([f['z'] for f in F],kind='stable'); F=[F[i] for i in o]; n=len(F); ref=int(np.where(o==ref)[0][0])
    for f in F: f['b']=bandpass(f['df']); f['p']=np.zeros(6); f['cc']=1.
    for seq in (range(ref+1,n),range(ref-1,-1,-1)):
        for k in seq:
            j=k-1 if k>ref else k+1; rj=warp(F[j]['b'],F[j]['p'],X,Y,cval=0.); mj=warp(F[j]['M'].astype(float),F[j]['p'],X,Y,0,0.)>.5; p0=F[j]['p'].copy(); F[k]['p'],F[k]['cc']=reg_pair(rj,mj,F[k]['b'],F[k]['M'],X,Y,W,p0,False)
    zs=np.unique([f['z'] for f in F]); hz=max(.12,1.1*np.median(np.diff(zs))) if len(zs)>1 else .14
    for it in range(iters):
        for k in range(n):
            V,w=merge(F,X,Y,[F[k]['z']],'df',skip=k,hz=hz); 
            if not np.isfinite(V[0]).any(): continue
            r=np.nan_to_num(V[0]); ok=ndi.binary_erosion(w[0]>.2,iterations=3)
            if (ok&W).sum()<.4*W.sum(): continue          # no neighbour close enough in height: keep the pairwise alignment
            p,c=reg_pair(bandpass(r),ok,F[k]['b'],F[k]['M'],X,Y,W,F[k]['p'],affine,maxshift=.31)
            if c>.5: F[k]['p'],F[k]['cc']=p,c
        mp=np.mean([f['p'] for f in F],0); 
        if affine:
            for f in F: f['p'][3:]-=mp[3:]
        log('pass',it+1,'mean agreement of each frame with the merge of the others %.4f'%np.mean([f['cc'] for f in F]))
    return F
def merge(F,X,Y,zs,ch,skip=None,hz=.14,use=None,deg=2,ret_noise=False):
    """local polynomial regression along height with a Gaussian window hz (A): returns volume [z,y,x] and effective sample count"""
    idx=[k for k in range(len(F)) if k!=skip and (use is None or k in use)]
    D=[];M=[];Z=np.array([F[k]['z'] for k in idx])
    for k in idx:
        f=F[k]; key=('al',ch,tuple(np.round(f['p'],5)))
        if f.get('cache',{}).get(ch,(None,))[0]!=key:
            f.setdefault('cache',{})[ch]=(key,warp(f[ch],f['p'],X,Y,1).astype(np.float32),warp(f['M'].astype(float),f['p'],X,Y,0,0.)>.5)
        D.append(f['cache'][ch][1]); M.append(f['cache'][ch][2]&np.isfinite(f['cache'][ch][1]))
    D=np.nan_to_num(np.array(D)); M=np.array(M); out=[];cnt=[]
    for z in zs:
        dz=(Z-z)/hz; w=np.exp(-.5*dz**2); near=np.abs(dz)<3.2
        if not near.any(): out.append(np.full(D.shape[1:],np.nan)); cnt.append(np.zeros(D.shape[1:])); continue
        w=w[near][:,None,None]*M[near]; d=D[near]; t=dz[near]; n_=min(deg,len(np.unique(Z[near]))-1); S=[(w*(t**j)[:,None,None]).sum(0) for j in range(2*n_+1)]; b=[(w*d*(t**j)[:,None,None]).sum(0) for j in range(n_+1)]
        A=np.empty(D.shape[1:]+(n_+1,n_+1))
        for i in range(n_+1):
            for j in range(n_+1): A[...,i,j]=S[i+j]
        A+=np.eye(n_+1)*1e-3*np.r_[0,np.ones(n_)] if n_ else 0; ok=S[0]>.25; r=np.full(D.shape[1:],np.nan); B=np.stack(b,-1)
        A[~ok]=np.eye(n_+1); inv=np.linalg.inv(A); sol=(inv[...,0,:]*B).sum(-1); r[ok]=sol[ok]; out.append(r)
        # effective number of averaged observations = 1 / sum(h_i^2)
        h=sum(inv[...,0,j][None]*w*(t**j)[:,None,None] for j in range(n_+1)); cnt.append(np.where(ok,1/np.maximum((h**2).sum(0),1e-9),0))
    return np.array(out),np.array(cnt)
def localise(F,X,Y,ch='df',sig=.14,smooth=.30,px=PX,sign=1,use=None,kind='ridge',tol=.10):
    """LAFM-style map. Every frame votes with its own sub-pixel features: 'peak' = 3x3 maxima (as in LAFM);
    'ridge' = crest points across the steepest-curvature direction, which suits bonds (line-like, not point-like)."""
    P=np.zeros((len(Y),len(X))); n=0; H=np.zeros_like(P)
    for k,f in enumerate(F):
        if use is not None and k not in use: continue
        a=warp(f[ch],f['p'],X,Y,3); m=warp(f['M'].astype(float),f['p'],X,Y,0,0.)>.5; b=sign*np.nan_to_num(a); b=ndi.gaussian_filter(b,smooth/px); Hxx=ndi.gaussian_filter(b,1,order=(0,2));Hyy=ndi.gaussian_filter(b,1,order=(2,0));Hxy=ndi.gaussian_filter(b,1,order=(1,1)); gx=ndi.gaussian_filter(b,1,order=(0,1)); gy=ndi.gaussian_filter(b,1,order=(1,0))
        tr=Hxx+Hyy; dt=np.sqrt((Hxx-Hyy)**2/4+Hxy**2); l1=tr/2-dt; th=.5*np.arctan2(2*Hxy,Hxx-Hyy); nx,ny=np.cos(th),np.sin(th)   # direction of largest eigenvalue
        nx,ny=-ny,nx                                             # direction of most negative curvature
        m&=ndi.binary_erosion(m,iterations=3); S=np.percentile(-l1[m],98) if m.any() else 1.
        if kind=='ridge':
            t=-(gx*nx+gy*ny)/(nx*nx*Hxx+2*nx*ny*Hxy+ny*ny*Hyy+1e-12); hit=m&(l1<-tol*S)&(np.abs(t*nx)<=.5)&(np.abs(t*ny)<=.5)
        else: hit=m&(b==ndi.maximum_filter(b,3))&(l1<-tol*S)
        w=np.clip(-l1/S,0,1)
        P+=np.where(hit,w,0); H+=m; n+=1
    G=ndi.gaussian_filter(P,sig/px)*(2*np.pi*(sig/px)**2 if kind=='peak' else np.sqrt(2*np.pi)*sig/px); return np.where(H>0,G/np.maximum(H,1),np.nan)
def frc(a,b,W,px=PX):
    """Fourier ring correlation of two independent half-maps. returns spatial frequency (1/A), FRC, half-bit threshold"""
    w=ndi.gaussian_filter(W.astype(float),.5/px); n=max(a.shape); n+=n%2; f=lambda q:np.fft.fftshift(np.fft.fft2((np.nan_to_num(q)-np.nanmean(q[W]))*w,(n,n))); A,B=f(a),f(b); y,x=np.indices((n,n))-n//2; r=np.hypot(x,y).astype(int); k=np.arange(n//2)
    s=lambda q:np.bincount(r.ravel(),q.ravel())[:n//2]; c=s((A*B.conj()).real)/np.sqrt(s(abs(A)**2)*s(abs(B)**2)+1e-30); nr=np.bincount(r.ravel())[:n//2]*(W.sum()/n**2); nr=np.maximum(nr,1); q=1/np.sqrt(nr); T=(.2071+1.9102*q)/(1.2071+.9102*q); return k/(n*px),c,T
def resolution(fr,c,T):
    c=ndi.uniform_filter1d(c,3); i=np.where((c<T)&(fr>.1))[0]; return 1/fr[i[0]] if len(i) else 1/fr[-1]
def half_sets(F):
    z=np.array([f['z'] for f in F]); o=np.argsort(z,kind='stable'); return set(o[::2].tolist()),set(o[1::2].tolist())

def drift_correct(F,H,log=print):
    """undo the shear a steadily drifting sample leaves INSIDE each image. Drift speed comes from frame-to-frame shifts;
    the slow scan runs from high y to low y over a height H (A) in about the time between consecutive frames."""
    o=sorted(range(len(F)),key=lambda k:F[k]['t']); T=np.array([F[k]['t'] for k in o]); P=np.array([F[k]['p'][:2] for k in o]); out=[]
    for i,k in enumerate(o):
        s=[j for j in (i-1,i+1) if 0<=j<len(o) and 0<abs(T[j]-T[i])<2.2*np.median(np.diff(T))]
        if not s: F[k]['p'][4:]=0; continue
        v=np.mean([(P[j]-P[i])/(T[j]-T[i]) for j in s],0); dt=np.median(np.diff(T)); v=np.clip(v*dt/H,-.06,.06); F[k]['p'][5]=-v[0]; F[k]['p'][4]=-v[1]; out.append(v)
    out=np.array(out); log('within-image drift skew, mean |x|,|y| (%%): %.2f %.2f  max %.2f'%(*(100*np.abs(out).mean(0)),100*np.abs(out).max())); return F
def reject(F,X,Y,W,k=6.,hz=.2,log=print):
    """mask pixels that disagree with the merge of all OTHER frames by more than k robust sigma (tip jumps, streaks)"""
    tot=0; new=[]
    for i,f in enumerate(F):
        V,n=merge(F,X,Y,[f['z']],'df',skip=i,hz=hz); a=warp(f['df'],f['p'],X,Y); m=warp(f['M'].astype(float),f['p'],X,Y,0,0.)>.5; ok=m&np.isfinite(V[0])&(n[0]>.3)
        if (ok&W).sum()<.4*W.sum(): new.append(None); continue
        r=np.where(ok,a-np.nan_to_num(V[0]),0.); g=np.hypot(*np.gradient(np.nan_to_num(V[0])))/(X[1]-X[0]); r-=np.median(r[ok]); s=1.4826*np.median(np.abs(r[ok])); bad=ok&(np.abs(r)>k*s+.35*g); bad=ndi.binary_opening(bad,np.ones((1,3))); bad=ndi.binary_dilation(bad,iterations=2); tot+=bad[W].mean(); q=f['p']
        new.append((bad,s))
    for f,b in zip(F,new):
        if b is None: continue
        B=b[0]; ys,xs=np.where(B)
        # push the rejected pixels back into the raw frame through the (near-translation) alignment
        M2=np.zeros_like(B); i=np.round(ys+f['p'][1]/(X[1]-X[0])).astype(int); j=np.round(xs+f['p'][0]/(X[1]-X[0])).astype(int); k_=(i>=0)&(j>=0)&(i<B.shape[0])&(j<B.shape[1]); M2[i[k_],j[k_]]=True; f['M']=f['M']&~ndi.binary_dilation(M2); f.pop('cache',None); f['resid']=b[1]
    log('rejected %.2f%% of molecule pixels as tip jumps'%(100*tot/len(F))); return F
def rotate_frames(F,th,dx,dy,X,Y,X2,Y2,dz=0.,group=1):
    """bring frames of a differently oriented copy of the molecule into the reference orientation"""
    out=[]; gx,gy=np.meshgrid(X2,Y2); a=np.radians(th); u=np.cos(a)*(gx)-np.sin(a)*(gy)+dx; v=np.sin(a)*gx+np.cos(a)*gy+dy; px=X[1]-X[0]
    for f in F:
        g=dict(z=f['z']+dz,name=f['name'],t=f['t'],group=group,p=np.zeros(6),cc=f.get('cc',1)); c=[(v-Y[0])/px,(u-X[0])/px]
        for ch in('df','I'): g[ch]=ndi.map_coordinates(np.nan_to_num(warp(f[ch],f['p'],X,Y,3)),c,order=3,mode='nearest')
        g['M']=ndi.map_coordinates((warp(f['M'].astype(float),f['p'],X,Y,0,0.)>.5).astype(float),c,order=1,mode='constant')>.99; out.append(g)
    return out
