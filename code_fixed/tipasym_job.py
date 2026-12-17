import sys; src=open(sys.argv[1]+'/grow_job.py').read().split("if __name__")[0]; exec(src); SO=W+'colever2.so'
def one(a):
    nm,c,el,X,p,asym=a
    try:
        setcfg(c); X=np.array(X,float); q=dict(p,ax=0.,ay=0.,a1=0.,a2=0.); fr=[k for k in ALL if k!='amp']
        if asym is None: j,q=lm(el,X,q,fr,10); return nm,'symmetric',j,q
        q['ax'],q['ay']=asym; q['dx']-=asym[0]*.7; q['dy']-=asym[1]*.7; j,q=lm(el,X,q,POSE,3); j,q=lm(el,X,q,fr+['ax','ay','a1','a2'],14); return nm,'start %.1f %.1f'%asym,j,q
    except Exception: import traceback; return nm,asym,9.,traceback.format_exc()[-300:]
if __name__=='__main__':
    out=[]
    with Pool(4) as P:
        for r in P.imap_unordered(one,pickle.load(open(sys.argv[4],'rb'))): out.append(r); pickle.dump(out,open(sys.argv[5],'wb')); print(r[0],r[1],'J %.4f'%r[2],{k:round(r[3][k],2) for k in('ax','ay','a1','a2','klat','zo','V0','kz')} if isinstance(r[3],dict) else r[3],flush=True)
