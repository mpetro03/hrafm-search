import sys; exec(open(sys.argv[1]+'/common.py').read()); import refine as RF
PRI=dict(V0=(9.5,3.),amp=(1.76,.2),klat=(.62,.15),vdw=(1.3,.35),vm=(5.5,1.5),sc=(.955,.015))
T0=dict(V0=9.5,amp=1.76,klat=.62,vdw=1.3,vm=5.5,kz=.5,sc=.955,tx=0,ty=0,qx=0,qy=0,qz=0)
def coarse(el,X0,c,i,zos,angs,cen,span=2.4,top=3):
    Rm=np.abs(X0[:,:2]).max()+4; b=(-np.ceil(Rm),np.ceil(Rm),-np.ceil(Rm),np.ceil(Rm)); fs=fdbm.FDBM(W+'colever.so',V0=9.5,amp=1.76,klat=.62,vdw=1.3,vm=5.5,step=.3); xs,ys,zz,D=fs.df(el,X0*[.955,.955,1],b,min(zos),max(zos)+.01); bp=lambda q,k:ndi.gaussian_filter(q,.35/k)-ndi.gaussian_filter(q,1.6/k); m=c['W'][::2,::2]; E=bp(np.nan_to_num(c['E'][i]),.2)[::2,::2][m]; gx,gy=np.meshgrid(c['x'][::2],c['y'][::2]); gx=gx[m];gy=gy[m]; out=[]
    for zo in zos:
        S=bp(D[np.argmin(abs(zz-zo))],.3)
        for th in angs:
            a=np.radians(th)
            for dx in np.arange(-span,span+.01,.6):
                for dy in np.arange(-span,span+.01,.6): u=gx-cen[0]-dx;v=gy-cen[1]-dy; r=ndi.map_coordinates(S,[((-np.sin(a)*u+np.cos(a)*v)-ys[0])/.3,((np.cos(a)*u+np.sin(a)*v)-xs[0])/.3],order=1,mode='nearest'); out.append((np.corrcoef(r,E)[0,1],zo,th,cen[0]+dx,cen[1]+dy))
    out.sort(reverse=True); pk=[]
    for o in out:
        if all(abs((o[2]-q[2]+180)%360-180)>15 or np.hypot(o[3]-q[3],o[4]-q[4])>1. for q in pk): pk.append(o)
        if len(pk)>=top: break
    return pk
def one(j):
    try:
        t=time.time(); c=j['cube']; el=j['el']; X0=np.array(j['X0'],float); pk=coarse(el,X0,c,j['iz'],j['zos'],j['angs'],j['cen'],j.get('span',2.4),j.get('top',3)); F=RF.Fitter(c,W+'colever.so',hold=j.get('hold',()),nproc=1,stride=j.get('stride',2)); best=None; z0=c['z'].min()
        for g in pk:
            for kz in j.get('kzs',(.45,)):
                p0=dict(T0,kz=kz,th=g[2],dx=g[3],dy=g[4],zo=g[1]-(c['z'][j['iz']]-z0)*kz); p0['zo']=float(np.clip(p0['zo'],2.7,5.6)); p,off,r=F.fit(el,X0,p0,['V0','amp','klat','vdw','vm','kz','dx','dy','th','sc','zo','tx','ty'],iters=j.get('it1',5),prior=PRI)
                if best is None or r<best[0]: best=(r,p)
        p,off,r=F.fit(el,X0,best[1],['V0','amp','klat','vdw','vm','kz','dx','dy','th','sc','zo','tx','ty','qx','qy','qz'],iters=j.get('it2',10),prior=dict(PRI,qx=(0,.25),qy=(0,.25),qz=(0,.25)))
        rep,S=F.report(el,X0,p); return dict(tag=j['tag'],r=r,p=p,rep=rep,S=S.astype(np.float32),el=el,X0=X0,X=RF.coords(X0,p),t=time.time()-t)
    except Exception as e: import traceback; return dict(tag=j['tag'],r=9,err=traceback.format_exc()[-400:])
if __name__=='__main__':
    J=pickle.load(open(sys.argv[4],'rb'))
    with Pool(4) as P, open(sys.argv[5],'wb') as fo:
        for r in P.imap_unordered(one,J): pickle.dump(r,fo); fo.flush(); print('##',r['tag'],'r %.3f'%r['r'],{k:round(v,2) for k,v in r.get('p',{}).items()},'corr',[round(v[2],2) for v in r.get('rep',[])],'hp',[round(v[3],2) for v in r.get('rep',[])],r.get('err',''),'t %.0f'%r.get('t',0),flush=True)
