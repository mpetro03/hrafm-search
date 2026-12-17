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
