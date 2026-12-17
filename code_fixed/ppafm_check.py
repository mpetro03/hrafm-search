#!/usr/bin/env python3
"""ppafm_check - simulate one structure with PPAFM and with the density-based model and compare both with the merged data

    python ppafm_check.py merged.npz structure.xyz OUTPUT.png --heights 31.7,31.9,32.2

merged.npz comes from run_pipeline.py. The structure must be in image coordinates (A). Atom positions stay fixed; only
tip height, height scale, lateral stiffness and oscillation amplitude are fitted (plus V0 and van der Waals strength for
the density-based model). Misfit: 0 is perfect; half absolute frequency shift, half 0.3-1.5 A detail."""
import os,sys,argparse,tempfile,shutil
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); LIB=os.environ.get('AFM_LIBS',HERE)
a=argparse.ArgumentParser(); a.add_argument('merged'); a.add_argument('xyz'); a.add_argument('out'); a.add_argument('--heights',required=True); o=a.parse_args()
W=tempfile.mkdtemp()+'/'; os.environ['PPSO']=LIB+'/PP.so'; os.environ['FDBM_CACHE']=W+'fdbm'
for f in('PP.so','colever.so'): shutil.copy(LIB+'/'+f,W+f)
sys.path.insert(0,HERE); import afmsolve as A, refine as RF, run_pipeline as RP
G={}; sys.argv=['x',HERE,HERE,W,'-','-']; exec(open(HERE+'/grow_job.py').read().split('if __name__')[0],G)
z=np.load(o.merged); M=(z['x_A'],z['y_A'],z['tip_height_A'],z['df_Hz'].astype(float),z['current'],z['n_effective'],z['molecule_mask']); c=RP.cube(M,[float(h) for h in o.heights.split(',')]); G['setcfg'](c); g=G['CFG']
L=open(o.xyz).read().split('\n')[2:]; L=[l.split() for l in L if l.strip()]; el=[l[0] for l in L]; X=np.array([[float(v) for v in l[1:4]] for l in L])
def misfit(S): D=np.where(g['m'],S-g['E'],0.); r=np.r_[(D*g['w'])[g['m']],(G['hpf'](D,g['d'])*g['wh'])[g['m']]]; return float(np.sqrt(r@r))
def ppafm(v):
    zo,kz,kl,am=v; h=(c['z']-c['z'].min())*kz+zo
    with A.quiet(): xs,ys,zs,d=A.PP(klat=kl,amp=am).df(el,X,c['box'],h.min()-.01,h.max()+.2)
    i=np.clip((h-zs[0])/(zs[1]-zs[0]),0,len(zs)-1.001); k=i.astype(int); f=(i-k)[:,None,None]; return xs,ys,np.clip(d[k]*(1-f)+d[np.minimum(k+1,len(zs)-1)]*f,-60,60)
def density(v):
    zo,kz,kl,am,V0,vd=v; p=dict(zo=zo,kz=kz,klat=kl,amp=am,V0=10*V0,vdw=vd,vm=6.); xs,ys,S,_=RF.simulate(el,X,c,p,W+'colever.so',step=.3); return xs,ys,S
def fit(model,extra=()):
    lo=np.array([2.6,.2,.1,.4]+[.2,.2][:len(extra)]); hi=np.array([5.2,1.4,1.6,3.2]+[5.,3.][:len(extra)])
    def f(v):
        if (v<lo).any() or (v>hi).any(): return 9.
        xs,ys,S=model(v); return misfit(RF.sample(xs,ys,S,g['x'],g['y']))
    st=sorted((f(np.r_[zo,.5,kl,1.5,list(extra)]),zo,kl) for zo in np.arange(3.,4.7,.2) for kl in(.3,.6)); best=None
    for _,zo,kl in st[:2]:
        v0=np.r_[zo,.5,kl,1.5,list(extra)]; s=np.diag([.15,.12,.12,.3]+[.2,.3][:len(extra)]); r=minimize(f,v0,method='Nelder-Mead',options=dict(maxfev=35*len(v0),initial_simplex=np.vstack([v0]+[v0+q for q in s]))); best=r if best is None or r.fun<best.fun else best
    xs,ys,S=model(best.x); return best.fun,best.x,RF.sample(xs,ys,S,c['x'],c['y'])
dt=lambda q:ndi.gaussian_filter(q,1.5)-ndi.gaussian_filter(q,7.5)
def corr(S):
    r=[]
    for s,e in zip(S,c['E']): k=c['W']&np.isfinite(e); e=np.where(k,np.nan_to_num(e),0.); s=np.where(k,s,0.); r.append((np.corrcoef(s[k],e[k])[0,1],np.corrcoef(dt(s)[k],dt(e)[k])[0,1]))
    return np.array(r)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P=fit(ppafm); D=fit(density,(1.,1.8)); i=len(c['z'])//2; W_=c['W']; fig,ax=plt.subplots(2,3,figsize=(6.5,4.6))
for j,(n,S,q) in enumerate((('Measured',np.nan_to_num(c['E']),None),('PPAFM',P[2],P),('Density-based',D[2],D))):
    r=corr(S)
    if q: print(f'{n:14s} misfit {q[0]:.3f}  correlation by height, image',np.round(r[:,0],2),'detail',np.round(r[:,1],2))
    for k,im in enumerate((S[i],dt(S[i]))): l=np.percentile(im[W_],[1.5,99]); ax[k,j].imshow(im,origin='lower',extent=c['box'],cmap='gray',vmin=l[0],vmax=l[1]); ax[k,j].set_xticks([]); ax[k,j].set_yticks([]); ax[k,j].set_title((n if not k else 'detail')+(f', r = {r[i,k]:.2f}' if q else ''),fontsize=9)
fig.tight_layout(); fig.savefig(o.out,dpi=200); shutil.rmtree(W,ignore_errors=True)
