import os,sys,pickle,numpy as np,time
sys.path.insert(0,sys.argv[1]); os.environ['FDBM_CACHE']=sys.argv[2]; import fdbm
for a in pickle.load(open(sys.argv[3],'rb')):
    if os.path.exists(a['out']): continue
    t=time.time(); R=np.array(a['X']); m,dm,mf=fdbm.scf_density(a['el'],R,a.get('basis','def2-svp')); h=a.get('h',.16); lo=R.min(0)-4.6; hi=R.max(0)+4.6; hi[2]=R[:,2].max()+4.2; lo[2]=R[:,2].min()-2.2; x,y,z=[np.arange(l,u,h) for l,u in zip(lo,hi)]
    r=fdbm.grid_density(m,dm,x,y,z); pickle.dump(dict(x=x,y=y,z=z,lr=np.log(r+1e-9).astype(np.float32),e=mf.e_tot,conv=bool(mf.converged),n=float(r.sum()*h**3)),open(a['out'],'wb')); print(a['out'],'E',mf.e_tot,mf.converged,'t %.0f'%(time.time()-t),flush=True)
