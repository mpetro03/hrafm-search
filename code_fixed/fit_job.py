import sys; sys.argv=sys.argv
exec(open(sys.argv[1]+'/common.py').read()); import refine as RF
j=pickle.load(open(sys.argv[4],'rb')); out=[]
for q in j:
    t=time.time(); F=RF.Fitter(q['cube'],W+'colever.so',hold=q.get('hold',())); p,off,r=F.fit(q['el'],np.array(q['X0']),q['p0'],q['free'],iters=q.get('iters',14),prior=q.get('prior'),log=print if q.get('verb') else None); rep,S=F.report(q['el'],np.array(q['X0']),p); F.close()
    out.append(dict(tag=q['tag'],p=p,r=r,rep=rep,S=S.astype(np.float32),el=q['el'],X=RF.coords(np.array(q['X0']),p))); print('##',q['tag'],'r %.3f'%r,{k:round(v,3) for k,v in p.items()},'\n   corr',[round(v[2],2) for v in rep],'\n   hp',[round(v[3],2) for v in rep],'t %.0f'%(time.time()-t),flush=True); pickle.dump(out,open(sys.argv[5],'wb'))
