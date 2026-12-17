import os,sys,json,pickle,time,numpy as np
sys.path[:0]=[sys.argv[1],sys.argv[2]]; W=sys.argv[3]
os.environ['PPSO']=W+'PP.so'; os.environ['FDBM_CACHE']=W+'fdbm'
import afmsolve as A,fdbm,scipy.optimize as so
from scipy import ndimage as ndi
from multiprocessing import Pool
def placeX(X0,p):
    a=np.radians(p[2]); r=X0.copy(); r[:,:2]=(X0[:,:2]*p[3])@np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]).T+p[:2]; return r
def simcube(sim,el,X,c,zo,dens=None):
    z=c['z']-c['z'].min()+zo
    with A.quiet(): xs,ys,zs,d=sim.df(el,X,c['box'],z.min(),z.max()+.01,**({'dens':dens} if dens else {}))
    i=np.clip((z-zs[0])/(zs[1]-zs[0]),0,len(zs)-1.001); a=i.astype(int); f=(i-a)[:,None,None]; return d[a]*(1-f)+d[np.minimum(a+1,len(zs)-1)]*f
def stats(S,c):
    E=c['E']; ny=min(S.shape[1],E.shape[1]); nx=min(S.shape[2],E.shape[2]); S=S[:,:ny,:nx];E=E[:,:ny,:nx];w=c['W'][None,:ny,:nx]&np.isfinite(E); e0=np.nan_to_num(E); r=np.where(w,S-e0,0); rf=np.sqrt((r**2).sum()/(np.where(w,e0,0)**2).sum()); cc=[];bp=[]
    for s,e,m in zip(S,e0,w): cc.append(np.corrcoef(s[m],e[m])[0,1]); h=lambda q:ndi.gaussian_filter(np.where(m,q,0),1)-ndi.gaussian_filter(np.where(m,q,0),6); bp.append(np.corrcoef(h(s)[m],h(e)[m])[0,1])
    return rf,np.array(cc),np.array(bp)

J=pickle.load(open(sys.argv[4],'rb'))
def go(j):
    c=j['cube']; lo,hi=np.array(j['lo']),np.array(j['hi']); el,X0=j['el'],j['X0']; dens=None
    def f(v,full=False):
        if np.any(v<lo) or np.any(v>hi): return 9.
        d=dict(zip(j['names'],v)); p=np.array(j['pose'],float); sc=d.pop('sc',1.); p[3]=sc; zo=d.pop('zo'); p[0]+=d.pop('dx',0); p[1]+=d.pop('dy',0); sim=(A.PP if j['model']=='LJ' else fdbm.FDBM)(**dict(dict(step=.2,dz=.1),**d),**({} if j['model']=='LJ' else dict(so=W+'colever.so')))
        Xp=placeX(X0,p); dn=None
        if j['model']=='DFT':
            D=pickle.load(open(j['dens'],'rb'))   # density tabulated on a fine molecular grid
            from scipy.ndimage import map_coordinates
            def dn(X,Y,Z):
                a=np.radians(p[2]); gx,gy=np.meshgrid(X-p[0],Y-p[1]); u=(np.cos(a)*gx+np.sin(a)*gy)/p[3]; v=(-np.sin(a)*gx+np.cos(a)*gy)/p[3]; out=np.empty((len(Z),)+gx.shape); kz=(Z-D['z'][0])/(D['z'][1]-D['z'][0]); c0=[(v-D['y'][0])/(D['y'][1]-D['y'][0]),(u-D['x'][0])/(D['x'][1]-D['x'][0])]
                for i,k in enumerate(kz):
                    k0=int(np.floor(k)); t=k-k0
                    if k0<0 or k0+1>=len(D['z']): out[i]=0; continue
                    out[i]=np.exp(map_coordinates(D['lr'][k0]*(1-t)+D['lr'][k0+1]*t,c0,order=1,mode='nearest'))
                return np.where(out<2e-7,0,out)
        S=simcube(sim,el,Xp,c,zo,dn); r=stats(S,c); return (r,S) if full else r[0]
    x0=np.array(j['x0'],float); sm=np.vstack([x0]+[x0+np.eye(len(x0))[i]*(hi[i]-lo[i])*j.get('st',.1) for i in range(len(x0))]); t=time.time(); o=so.minimize(f,x0,method='Nelder-Mead',options=dict(maxfev=j['n'],initial_simplex=sm,adaptive=True)); r,S=f(o.x,True); return dict(tag=j['tag'],x=dict(zip(j['names'],o.x.tolist())),R=r[0],cc=r[1],bp=r[2],S=S.astype(np.float32),t=time.time()-t)
if __name__=='__main__':
    with Pool(min(4,len(J))) as P, open(sys.argv[5],'wb') as fo:
        for r in P.imap_unordered(go,J): pickle.dump(r,fo); fo.flush(); print(r['tag'],{k:round(v,3) for k,v in r['x'].items()},'R %.3f'%r['R'],'corr',np.round(r['cc'],2),'bp',np.round(r['bp'],2),'t %.0f'%r['t'],flush=True)
