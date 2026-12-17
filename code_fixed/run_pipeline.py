#!/usr/bin/env python3
"""run_pipeline - several scans of one unknown molecule in, ranked molecular structures out.

    python run_pipeline.py SCAN_FOLDER OUTPUT_FOLDER [--minutes 45] [--exclude 591,596] [--merge-only]

Scans: GXSM NetCDF, constant height, CO tip:  NAME-Xp-McBSP-Freq.nc  NAME-M-Xp-Topo.nc  NAME-Xp-MixmIn-0mITunnel.nc
Steps: 1 read  2 align and merge every channel (lafmstack)  3 fast ring growth with PPAFM (afmsolve)
       4 growth, editing and ring heights with the density-based model against all heights (grow_job)  5 side-group audit (audit_job)"""
import sys,os,glob,json,pickle,subprocess,argparse,time,re
import warnings; warnings.filterwarnings('ignore')
import numpy as np, netCDF4
from scipy import ndimage as ndi
HERE=os.path.dirname(os.path.abspath(__file__)); OLD=os.environ.get('AFMSOLVE',HERE); sys.path[:0]=[HERE,OLD]
import lafmstack as L
def val(d,k): return float(np.ravel(d[k][:])[0]) if k in d.variables else 0.
def load(folder,skip):
    out=[]
    for f in sorted(glob.glob(folder+'/*-Xp-McBSP-Freq.nc')):
        b=f.replace('-Xp-McBSP-Freq.nc',''); s=os.path.basename(b)
        if any(s.endswith(q) for q in skip): continue
        r=dict(name=s)
        for ch,suf in(('df','-Xp-McBSP-Freq.nc'),('topo','-M-Xp-Topo.nc'),('I','-Xp-MixmIn-0mITunnel.nc')):
            if not os.path.exists(b+suf): continue
            d=netCDF4.Dataset(b+suf); r[ch]=np.ma.filled(d['FloatField'][0,0],np.nan).astype(float)*val(d,'dz')
            if ch=='df': r.update(x=np.array(d['dimx'][:]),y=np.array(d['dimy'][:]),z=val(d,'sranger_mk2_hwi_z_setpoint'),t=val(d,'t_start'))
            d.close()
        if {'df','topo','I'}<=set(r): out.append(r)
    return out
def find(recs):
    """common field of view, and the outline of the molecule"""
    b=[np.median([r['x'].min() for r in recs]),np.median([r['x'].max() for r in recs]),np.median([r['y'].min() for r in recs]),np.median([r['y'].max() for r in recs])]
    X,Y,F=L.make_frames(recs,b); A=[]
    for f in F: a=np.where(f['M'],f['df'],np.nan); A.append(np.abs(a-np.nanmedian(a))/(1.4826*np.nanmedian(np.abs(a-np.nanmedian(a)))+1e-9))
    a=ndi.gaussian_filter(np.nan_to_num(np.nanpercentile(np.array(A),70,axis=0)),8); cv=np.mean([f['M'] for f in F],0); a=np.where(cv>=.6*cv.max(),a,0.); m=a>max(3.,.18*np.percentile(a[a>0],99)); m=ndi.binary_opening(ndi.binary_closing(np.pad(m,30),iterations=25)[30:-30,30:-30],iterations=6); l,n=ndi.label(m)
    if not n: raise SystemExit('no molecule found above the noise')
    m=l==(np.bincount(l.ravel())[1:].argmax()+1); m=ndi.binary_fill_holes(ndi.binary_dilation(m,iterations=8)); ys,xs=np.where(m); g=4.; box=[max(b[0],X[xs.min()]-g),min(b[1],X[xs.max()]+g),max(b[2],Y[ys.min()]-g),min(b[3],Y[ys.max()]+g)]; gx,gy=np.meshgrid(X,Y); P=(X,Y,m)
    return box,P
def merge_all(recs,out,log=print):
    box,(X0,Y0,m0)=find(recs); X,Y,F=L.make_frames(recs,box); W=ndi.map_coordinates(m0.astype(float),np.meshgrid((Y-Y0[0])/L.PX,(X-X0[0])/L.PX,indexing='ij'),order=0)>.5
    cov=[(f['M']&W).sum()/W.sum() for f in F]; F=[f for f,c in zip(F,cov) if c>.6]; log(len(F),'of',len(recs),'scans cover the molecule'); zs=np.array([f['z'] for f in F]); ref=int(np.argmin(abs(zs-np.median(zs))))
    F=L.register(F,X,Y,W,ref=ref,log=log); bad=[f['name'] for f in F if f['cc']<.8]; F=[f for f in F if f['cc']>=.8]; log('left out, agreement below 0.8:',bad)
    H=float(np.median([np.ptp(r['y']) for r in recs])); hz=lambda: max(.12,1.1*np.median(np.diff(np.unique([f['z'] for f in F])))) if len({f['z'] for f in F})>1 else .14
    L.drift_correct(F,H,log)
    for k,f in enumerate(F):
        V,n=L.merge(F,X,Y,[f['z']],'df',skip=k,hz=hz()); ok=ndi.binary_erosion(n[0]>.2,iterations=3)
        if (ok&W).sum()>.4*W.sum(): f['p'],f['cc']=L.reg_pair(L.bandpass(np.nan_to_num(V[0])),ok,f['b'],f['M'],X,Y,W,f['p'],maxshift=.31)
    L.reject(F,X,Y,W,hz=hz(),log=log); z=np.unique([f['z'] for f in F]); V,n=L.merge(F,X,Y,z,'df',hz=hz()); I,_=L.merge(F,X,Y,z,'I',hz=hz())
    np.savez_compressed(out+'/merged.npz',x_A=X,y_A=Y,tip_height_A=z,df_Hz=V.astype('f4'),current=I.astype('f4'),n_effective=n.astype('f4'),molecule_mask=W,lafm_ridge_df=L.localise(F,X,Y).astype('f4'),lafm_peak_df=L.localise(F,X,Y,kind='peak').astype('f4'),lafm_ridge_current=L.localise(F,X,Y,ch='I').astype('f4'),frames=np.array([f['name'] for f in F]),frame_agreement=np.array([f['cc'] for f in F]))
    log('merged heights',np.round(z,2).tolist(),'agreement',np.round([f['cc'] for f in F],3).tolist()); return X,Y,z,V,I,n,W
def cube(M,heights,st=.2,pad=2.6):
    X,Y,z,V,I,n,W=M; B=~ndi.binary_dilation(W,iterations=15); k=int(round(st/L.PX)); E=[]
    for h in heights:
        i=int(np.argmin(abs(z-h))); ok=np.isfinite(V[i])&(n[i]>.2); bg=np.median(V[i][ok&B]) if (ok&B).any() else np.nanpercentile(V[i],80); E.append(np.where(ok,ndi.gaussian_filter(np.where(ok,V[i]-bg,0),.6),np.nan)[::k,::k])
    ys,xs=np.where(W[::k,::k]); q=int(pad/st); x,y=X[::k],Y[::k]; a0,a1,b0,b1=max(0,xs.min()-q),min(len(x)-1,xs.max()+q),max(0,ys.min()-q),min(len(y)-1,ys.max()+q); s=(slice(b0,b1+1),slice(a0,a1+1)); return dict(z=np.array([z[np.argmin(abs(z-h))] for h in heights]),E=np.array(E)[(slice(None),)+s],W=W[::k,::k][s],x=x[a0:a1+1],y=y[b0:b1+1],box=(x[a0],x[a1],y[b0],y[b1]))
def prep(M,h,fn,A):
    """one merged image in the form afmsolve wants"""
    X,Y,z,V,I,n,W=M; i=int(np.argmin(abs(z-h))); B=~ndi.binary_dilation(W,iterations=15); ok=np.isfinite(V[i]); a=np.where(ok,V[i]-np.median(V[i][ok&B]),0); ys,xs=np.where(W); b=[max(X[xs.min()]-1,X[0]),min(X[xs.max()]+1,X[-1]),max(Y[ys.min()]-1,Y[0]),min(Y[ys.max()]+1,Y[-1])]
    x=b[0]+.3*np.arange(int((b[1]-b[0])/.3)+1); y=b[2]+.3*np.arange(int((b[3]-b[2])/.3)+1); g=np.meshgrid((y-Y[0])/L.PX,(x-X[0])/L.PX,indexing='ij'); im=ndi.map_coordinates(ndi.gaussian_filter(a,.8),g,order=1,mode='nearest'); w=ndi.map_coordinates((W&ok).astype(float),g,order=1)>.5; er=ndi.distance_transform_edt(w)*.3
    pickle.dump(dict(box=(x[0],x[-1],y[0],y[-1]),e=A.lcn(im),W=ndi.gaussian_filter(w.astype(float),1.2)*w,im=im,x=x,y=y,ring=[(x[j],y[i]) for i in range(0,len(y),3) for j in range(0,len(x),3) if er[i,j]>2.8]),open(fn,'wb'))
def close_height(M):
    """heights to use: from the closest one whose detail is still clean, upward"""
    X,Y,z,V,I,n,W=M; d=[np.nanstd((ndi.gaussian_filter(np.nan_to_num(v),3)-ndi.gaussian_filter(np.nan_to_num(v),15))[W]) for v in V]; i=int(np.argmax(d)); i=min(max(i,0),max(0,len(z)-3)); top=z[i]+1.0; c=[h for h in z[i:] if h<=top+1e-6] or [z[i]]; return [c[0],c[len(c)//2],c[-1]] if len(c)>2 else list(c)
def to_smiles(m):
    from lewis import lewis
    try: return lewis(m)[0]
    except Exception: return None
def verdict(j): return "consistent with a correct structure" if j<.33 else "leading candidate, not identified" if j<.40 else "not identified"
def main():
    a=argparse.ArgumentParser(); a.add_argument('scans'); a.add_argument('out'); a.add_argument('--minutes',type=float,default=45); a.add_argument('--exclude',default=''); a.add_argument('--merge-only',action='store_true'); a.add_argument('--maxrings',type=int,default=13); o=a.parse_args(); os.makedirs(o.out,exist_ok=True); t0=time.time()
    M=merge_all(load(o.scans,[q for q in o.exclude.split(',') if q]),o.out)
    if o.merge_only: return
    import afmsolve as A; W=os.path.abspath(o.out)+'/work/'; os.makedirs(W+'fdbm',exist_ok=True); import shutil
    for f in('PP.so','colever.so'): shutil.copy(os.path.join(os.environ.get('AFM_LIBS',HERE),f),W+f)
    hs=close_height(M); print('heights used',np.round(hs,2).tolist(),flush=True); prep(M,hs[0],W+'img.pkl',A); env=dict(os.environ,PPSO=W+'PP.so',FDBM_CACHE=W+'fdbm',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    json.dump([dict(name=t,img=W+'img.pkl',kw=dict(beam=24,maxr=o.maxrings,deco=3,per=5,nref=22,sizes=s,groups=['Cl','=O','CH3','OH'])) for s,t in(((6,),'six'),((5,6),'mix'))],open(W+'pp.json','w')); subprocess.run([sys.executable,OLD+'/afmsolve.py','search',W+'pp.json',W+'pp_'],env=env,check=True)
    c=cube(M,hs); cx=np.average(c['x'],weights=c['W'].sum(0)); cy=np.average(c['y'],weights=c['W'].sum(1)); seeds=[]
    tip=dict(V0=9.5,amp=1.76,klat=.62,vdw=1.3,vm=5.5,kz=.5,tx=0.,ty=0.,qx=0.,qy=0.,qz=0.,th=0.)
    for t in('six','mix'):
        for s,b,m,z in pickle.load(open(W+f'pp_{t}.sk','rb'))[:45]: seeds.append((dict(V=[(np.array(v)-[cx,cy])/m['sc'] for v in m['V']],B=m['B'],R=m['R'],G=m['G']),dict(tip,dx=float(cx),dy=float(cy),sc=float(np.clip(m['sc'],.935,1.05)),zo=float(np.clip(z+.15,2.9,4.6)))))
    pickle.dump(dict(cube=c,relief=True,nproc=os.cpu_count(),kw=dict(lim=60*o.minutes,beam=8,seed=seeds,grow=False)),open(W+'grow.pkl','wb')); subprocess.run([sys.executable,HERE+'/grow_job.py',HERE,OLD,W,W+'grow.pkl',W+'grow.out'],env=env,check=True)
    F=pickle.load(open(W+'grow.out','rb'))['final']
    finish(M,hs,W,F,env,os.cpu_count(),o.out); print('minutes %.1f'%((time.time()-t0)/60))
def finish(M,hs,W,F,env,nproc,out,outname='structures.json',audit_file=None):
    """FIX: side-group audit of the top structure by the one cost, held-out height score, honest report.
    audit_file: an existing audit.out to reuse when it was made for the same top structure (rescore.py)"""
    import scoring, postprocess as PPR
    c=cube(M,hs); k=int(np.argmin([scoring.cost(f[0],f[1]) for f in F])); audit=None
    if audit_file and os.path.exists(audit_file):
        a=pickle.load(open(audit_file,'rb')); m=F[k][1]
        if len(a[0]['V'])==len(m.V) and dict(a[0]['truth'])==dict(m.G) and np.allclose(np.asarray(a[0]['V']),np.asarray(m.V)): audit=a; print('reusing side-group audit',flush=True)
    if audit is None:
        pickle.dump([dict(name='best',cube=c,mol=F[k][1],p=F[k][2],nproc=nproc)],open(W+'audit.pkl','wb')); subprocess.run([sys.executable,HERE+'/audit_job.py',HERE,OLD,W,W+'audit.pkl',W+'audit.out'],env=env,check=True)
        audit=pickle.load(open(W+'audit.out','rb'))
    hold=None; info=None; h=PPR.pick_holdout_height(M,hs)
    if h is not None:
        c4=cube(M,sorted(list(hs)+[h])); i=int(np.argmin(abs(c4['z']-h))); info=dict(height_A=round(float(c4['z'][i]),3),fit_heights_A=[round(float(v),3) for v in c['z']],distance_to_nearest_fit_height_A=round(float(min(abs(c4['z'][i]-v) for v in c['z'])),3),merge_window_A=round(PPR.merge_window(M),3))
        pickle.dump(dict(cube=c4,hold=[i],zshift=float(c['z'].min()-c4['z'].min()),cands=[(f[1],f[2]) for f in F],nproc=nproc),open(W+'holdout.pkl','wb'))
        subprocess.run([sys.executable,HERE+'/holdout_job.py',HERE,OLD,W,W+'holdout.pkl',W+'holdout.out'],env=env,check=True); hold=pickle.load(open(W+'holdout.out','rb'))
    R=PPR.report(F,audit,hold,info); json.dump(R,open(os.path.join(out,outname),'w'),indent=1)
    for c_ in R['candidates']: print(c_['rank'],c_['misfit'],c_['cost'],'heldout',c_.get('heldout_misfit'),'closed-shell' if c_['closed_shell'] else 'NO closed-shell form',c_['verdict'],c_['smiles'],flush=True)
    return R
if __name__=='__main__': main()
