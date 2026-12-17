"""rank chain types on a straight section. usage: ladder_job.py <code> <old> <work> <job.pkl> <out.pkl>"""
import sys; src=open(sys.argv[1]+'/grow_job.py').read().split("if __name__")[0]; exec(src)
def coarse2(el,X,c,span=2.6,top=5):
    b=float(np.ceil(np.abs(X[:,:2]).max()*.96+3.5)); i=len(c['z'])//2; E=hpf(CFG['E'],CFG['d'])[i]; m=CFG['m'][i]; gx,gy=np.meshgrid(CFG['x'],CFG['y']); gx,gy=gx[m],gy[m]; e=E[m]; out=[]; c2=dict(c,z=c['z'][[i]]); top_=float(X[:,2].max())
    for zo in (3.4+top_,3.7+top_):
        p=dict(TIP,zo=zo); xs,ys,S,_=RF.simulate(el,RF.coords(X,p),c2,p,SO,step=.3,box=(-b,b,-b,b)); S=hpf(S,.3)[0]
        for flip in (0,180):
            for da in (-16,-8,0,8,16):
                a=np.radians(c['ax']+flip+da)
                for dx in np.arange(-span,span+.01,.4):
                    for dy in np.arange(-span,span+.01,.4):
                        u=gx-c['cen'][0]-dx; v=gy-c['cen'][1]-dy; r=ndi.map_coordinates(S,[((-np.sin(a)*u+np.cos(a)*v)-ys[0])/.3,((np.cos(a)*u+np.sin(a)*v)-xs[0])/.3],order=1,mode='nearest'); out.append((np.corrcoef(r,e)[0,1],zo,np.degrees(a),c['cen'][0]+dx,c['cen'][1]+dy))
    out.sort(reverse=True); pk=[]
    for o in out:
        if all(abs((o[2]-q[2]+180)%360-180)>14 or np.hypot(o[3]-q[3],o[4]-q[4])>.9 for q in pk): pk.append(o)
        if len(pk)>=top: break
    return pk
def one(a):
    nm,el,X,c=a
    try:
        t=time.time(); pk=coarse2(el,X,c); z=c['z'][len(c['z'])//2]-c['z'].min(); h=float(X[:,2].max()); PR['zo']=(3.5+h,.4); RF.LIM['zo']=(2.6,6.5); B=[]
        for o in pk: p=dict(TIP,th=o[2],dx=o[3],dy=o[4],zo=o[1]-z*.5); B.append(lm(el,X,p,POSE+['kz'],3))
        B.sort(key=lambda q:q[0]); B=[lm(el,X,p,ALL,8) for _,p in B[:2]]; j,p=min(B,key=lambda q:q[0]); r=resid(el,X,p); n=len(r)//2; m=CFG['m']; R=RF.coords(X,p); xs,ys,S,_=RF.simulate(el,R,c,p,SO,step=.25); S=RF.sample(xs,ys,S,c['x'],c['y'])
        return dict(tag=nm,J=j,Jabs=float(np.sqrt(2*(r[:n]@r[:n]))),Jdet=float(np.sqrt(2*(r[n:]@r[n:]))),p=p,S=S.astype('f4'),X=R,el=el,t=time.time()-t)
    except Exception: import traceback; return dict(tag=nm,J=9,err=traceback.format_exc()[-500:])
if __name__=='__main__':
    Jb=pickle.load(open(sys.argv[4],'rb')); res=[]
    for seg,c in Jb['segs'].items():
        setcfg(c)
        with Pool(Jb.get('nproc',4)) as P:
            for r in P.imap_unordered(one,[(k,e,np.array(X,float),c) for k,(e,X) in Jb['cands'].items()]):
                r['seg']=seg; res.append(r); pickle.dump(res,open(sys.argv[5],'wb')); print(seg,r['tag'],'J %.4f abs %.3f detail %.3f'%(r['J'],r.get('Jabs',9),r.get('Jdet',9)),{k:round(v,2) for k,v in r.get('p',{}).items()},r.get('err',''),'t %.0f'%r.get('t',0),flush=True)
