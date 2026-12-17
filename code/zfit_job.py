"""refine candidates with ring heights. usage: zfit_job.py <code> <old> <work> <job.pkl> <out.pkl>"""
import sys; src=open(sys.argv[1]+'/grow_job.py').read().split("if __name__")[0]; exec(src)
if __name__=='__main__':
    Jb=pickle.load(open(sys.argv[4],'rb')); setcfg(Jb['cube']); out=[]
    with Pool(Jb.get('nproc',4)) as P:
        for k,(m,p) in enumerate(Jb['cands']):
            t=time.time(); j0=J(*m.atoms(),p); j,q,z=lmz(P,m,p,MID+['sc'],iters=Jb.get('iters',8)); out.append((j,m,q,z)); pickle.dump(out,open(sys.argv[5],'wb')); print(k,len(m.R),'J flat %.4f -> relief %.4f'%(j0,j),np.round(z,2).tolist(),{a:round(q[a],2) for a in('V0','vdw','vm','kz','zo','klat','tx','ty','sc')},dict(m.G),'t %.0f'%(time.time()-t),flush=True)
