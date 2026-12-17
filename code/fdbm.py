"""fdbm - full-density-based AFM model (the physics of DBSPM, Ellner/Pou/Perez), without VASP.
E(r) = V0 * integral (rho_sample * rho_CO)^alpha  [Pauli]  +  dispersion  +  electrostatics(optional point charges)
Densities: PySCF DFT (accurate) or a sum of free-atom densities (fast, for searching). CO bending is relaxed by PPAFM's engine."""
import os,sys,pickle,ctypes as C,numpy as np,hashlib
from scipy import ndimage as ndi
from scipy.interpolate import RegularGridInterpolator
B=0.529177210903
EV=16.0217656; KC=14.3996448915
CACHE=os.environ.get('FDBM_CACHE','/tmp/fdbm'); os.makedirs(CACHE,exist_ok=True)
C6={'H':2.42,'C':18.2,'N':12.5,'O':10.1,'S':76.,'F':6.9,'Cl':66.,'Br':112.}      # free-atom-like C6, eV A^6 (Grimme D2 scale ~ J nm^6 mol-1 *10.364)
C6={'H':1.451,'C':18.137,'N':12.748,'O':7.255,'S':57.73,'F':7.773,'Cl':52.55,'Br':129.24}     # Grimme D2, eV A^6
RV={'H':1.001,'C':1.452,'N':1.397,'O':1.342,'S':1.683,'F':1.287,'Cl':1.639,'Br':1.749}
def scf_density(el,R,basis='def2-svp',xc='pbe',charge=0,verbose=0):
    from pyscf import gto,dft
    mol=gto.M(atom=[(e,tuple(r)) for e,r in zip(el,R)],basis=basis,unit='Angstrom',charge=charge,verbose=verbose); odd=mol.nelectron%2
    if odd: mol=gto.M(atom=[(e,tuple(r)) for e,r in zip(el,R)],basis=basis,unit='Angstrom',charge=charge,spin=1,verbose=verbose)
    mf=(dft.UKS if odd else dft.RKS)(mol,xc=xc).density_fit(); mf.grids.level=1; mf.conv_tol=1e-6; mf.max_cycle=60; mf.level_shift=.1; mf.kernel(); dm=mf.make_rdm1(); dm=dm.sum(0) if np.ndim(dm)==3 else dm; return mol,dm,mf
def grid_density(mol,dm,X,Y,Z):
    from pyscf.dft import numint
    g=np.array(np.meshgrid(Z,Y,X,indexing='ij')).reshape(3,-1).T[:,::-1]/B; out=np.empty(len(g))
    for i in range(0,len(g),40000): ao=numint.eval_ao(mol,g[i:i+40000]); out[i:i+40000]=np.einsum('pi,pi->p',ao@dm,ao)
    return np.clip(out.reshape(len(Z),len(Y),len(X)),0,None)/B**3                       # e/A^3
_rad={}
def radial(e):
    """free-atom spherical density, tabulated once"""
    if e in _rad: return _rad[e]
    f=f'{CACHE}/atom_{e}.npy'
    if not os.path.exists(f):
        from pyscf import gto,dft
        from pyscf.dft import numint
        sp={'H':1,'C':2,'N':3,'O':2,'S':2,'F':1,'Cl':1,'Br':1}[e]; m=gto.M(atom=[(e,(0,0,0))],basis='def2-tzvp',spin=sp,verbose=0); mf=dft.UKS(m,xc='pbe'); mf.kernel(); dm=mf.make_rdm1().sum(0); r=np.linspace(0,7,701); d=np.random.default_rng(0).normal(size=(60,3)); d/=np.linalg.norm(d,axis=1)[:,None]
        ao=numint.eval_ao(m,(r[:,None,None]*d/B).reshape(-1,3)); t=f'{f[:-4]}.{os.getpid()}.npy'; np.save(t,np.einsum('pi,pi->p',ao@dm,ao).reshape(len(r),-1).mean(1)/B**3); os.replace(t,f)      # written whole, so parallel workers never read half a file
    _rad[e]=np.load(f); return _rad[e]
def atom_density(el,R,X,Y,Z,rc=4.6):
    out=np.zeros((len(Z),len(Y),len(X))); h=X[1]-X[0]; hz=Z[1]-Z[0]
    for e,r in zip(el,R):
        t=radial(e); i=slice(*np.searchsorted(X,[r[0]-rc,r[0]+rc])); j=slice(*np.searchsorted(Y,[r[1]-rc,r[1]+rc])); k=slice(*np.searchsorted(Z,[r[2]-rc,r[2]+rc]))
        d=np.sqrt(((Z[k]-r[2])**2)[:,None,None]+((Y[j]-r[1])**2)[None,:,None]+((X[i]-r[0])**2)[None,None,:]); q=d*100; n=np.minimum(q.astype(int),699); f=q-n; out[k,j,i]+=np.where(d<rc,np.exp(np.log(t[n]+1e-12)*(1-f)+np.log(t[n+1]+1e-12)*f),0)
    return out
class FDBM:
    _tip={}
    def __init__(s,so,V0=42.9,alpha=1.08,klat=.5,amp=1.,k0=1800.,f0=30210.,step=.2,dz=.1,vdw=1.,vm=1.,l0=4.,krad=30.,tol=1e-6,bg=True,tilt=(0.,0.),aniso=(0.,0.)):
        s.__dict__.update(V0=V0,alpha=alpha,klat=klat,amp=amp,k0=k0,f0=f0,step=step,dz=dz,vdw=vdw,vm=vm,l0=l0,krad=krad); s.L=C.CDLL(so); s.tilt=tilt; s.aniso=aniso
    def tip(s,shape,h,hz,mode):
        import scipy.fft as sf
        key=(shape,h,hz,mode,round(float(s.alpha),5))
        if key not in FDBM._tip:
            nz,ny,nx=shape; X=(np.arange(nx)-nx//2)*h; Y=(np.arange(ny)-ny//2)*h; Z=(np.arange(nz)-nz//2)*hz; el,R=['O','C'],np.array([[0,0,0.],[0,0,1.135]])
            if mode=='dft':
                from pyscf import gto; f=f'{CACHE}/co_dm.pkl'
                if not os.path.exists(f): m,dm,_=scf_density(el,R,'def2-tzvp'); pickle.dump((None,dm),open(f,'wb'))
                dm=pickle.load(open(f,'rb'))[1]; m=gto.M(atom=[(e,tuple(r)) for e,r in zip(el,R)],basis='def2-tzvp',verbose=0); cx=np.abs(X)<3.4; cy=np.abs(Y)<3.4; cz=(Z>-3.2)&(Z<2.6); t=np.zeros(shape); t[np.ix_(cz,cy,cx)]=grid_density(m,dm,X[cx],Y[cy],Z[cz])
            else: t=atom_density(el,R,X,Y,Z)
            t[(Z<=-3.2)|(Z>=2.6)]=0; FDBM._tip[key]=np.conj(sf.rfftn(np.fft.ifftshift(t.astype(np.float32)**np.float32(s.alpha))))
        return FDBM._tip[key]
    def field(s,el,R,box,z0,z1,dens=None,hz=.125):
        """potential energy E (eV) and force (eV/A) on the CO as a function of the oxygen position"""
        import scipy.fft as sf
        st=s.step; pad=2.6; R=np.array(R,float); lo=max(.9,z0-s.amp/2-.75); top=z1+s.amp/2+.3; nx=sf.next_fast_len(int(round((box[1]-box[0]+2*pad)/st)),True); ny=sf.next_fast_len(int(round((box[3]-box[2]+2*pad)/st)),True); n0=int(round(3.2/hz)); nE=int(np.ceil((top-lo)/hz))+1; nz=sf.next_fast_len(n0+nE+int(2.7/hz),True)
        X=box[0]-pad+st*np.arange(nx); Y=box[2]-pad+st*np.arange(ny); Z=lo-3.2+hz*np.arange(nz); Z=lo-n0*hz+hz*np.arange(nz)
        rho=(atom_density(el,R,X,Y,Z) if dens is None else dens(X,Y,Z)).astype(np.float32); mode='atom' if dens is None else 'dft'
        K=s.tip((nz,ny,nx),st,hz,mode); E=s.V0*sf.irfftn(sf.rfftn(rho**np.float32(s.alpha))*K,s=(nz,ny,nx))[n0:n0+nE].astype(float)*st*st*hz; Zc=Z[n0:n0+nE]
        gx,gy=X[None,None],Y[None,:,None]; zz=Zc[:,None,None]
        for e in set(el):
            for r in R[[i for i,q in enumerate(el) if q==e]]:
                l2=(gx-r[0])**2+(gy-r[1])**2
                if s.vdw:
                    for t,dz in(('O',0.),('C',1.135)): d2=l2+(zz+dz-r[2])**2; d=np.sqrt(d2); E-=s.vdw*.75*np.sqrt(C6[e]*C6[t])/d2**3/(1+np.exp(np.minimum(-20*(d/(RV[e]+RV[t])-1),50)))
                if s.vm: E-=s.vm*.75*np.sqrt(C6[e]*112.)/(l2+(zz+3.05-r[2])**2+1.)**3     # apex metal atom behind the CO
        gz,gy_,gx_=np.gradient(E,hz,st,st); return X,Y,Zc,np.ascontiguousarray(np.stack([-gx_,-gy_,-gz],-1)),E
    def df(s,el,R,box,z0,z1,q=None,dens=None,field=None):
        """constant-height df stack (Hz). z = height of the undeflected tip oxygen above z=0 of R"""
        X,Y,Z,F,E=field if field is not None else s.field(el,R,box,z0,z1,dens); F=np.ascontiguousarray(np.clip(F,-60,60)); st=s.step
        xs=box[0]+st*np.arange(int(round((box[1]-box[0])/st))+1); ys=box[2]+st*np.arange(int(round((box[3]-box[2])/st))+1); m=int(round(s.amp/s.dz)); nz=int(np.ceil((z1-z0)/s.dz-1e-9))+1; zz=z0-s.amp/2+s.dz*np.arange(nz+m)
        fz=np.zeros((len(xs),len(ys),len(zz))); d=np.zeros(fz.shape+(2,)); p=lambda a:a.ctypes.data_as(C.POINTER(C.c_double)); xa,ya,za=[np.ascontiguousarray(v) for v in(xs-X[0],ys-Y[0],zz[::-1]-Z[0])]
        if hasattr(s.L,'set_tip'):      # stiffness tensor = exp([[a,b],[b,-a]]), so that its determinant stays 1
            a,b=s.aniso; q=np.hypot(a,b); sh=np.sinh(q)/q if q>1e-9 else 1.; s.L.set_tip(*[C.c_double(float(v)) for v in(s.tilt[0],s.tilt[1],np.cosh(q)+a*sh,b*sh,np.cosh(q)-a*sh)])
        s.bad=s.L.relax_co(p(F),len(X),len(Y),len(Z),C.c_double(st),C.c_double(st),C.c_double(Z[1]-Z[0]),p(xa),len(xs),p(ya),len(ys),p(za),len(zz),C.c_double(s.l0),C.c_double(s.klat/EV),p(fz),p(d),60,C.c_double(1e-5))
        g=np.gradient(fz[...,::-1].transpose(2,1,0),s.dz,axis=0); t=np.linspace(-1,1,m+1); w=np.sqrt(np.clip(1-t*t,0,None)); w/=w.sum(); D=np.stack([np.tensordot(w,g[i:i+m+1],1) for i in range(nz)]); s.disp=d[:,:,::-1][:,:,m//2:m//2+nz].transpose(2,1,0,3); return xs,ys,z0+s.dz*np.arange(nz),-s.f0/(2*s.k0)*D*EV
def dft_density(el,R,basis='def2-svp'):
    """returns callable density on any grid; cached on disk"""
    R=np.array(R,float); key=hashlib.md5((''.join(el)+np.array2string(R.round(3),threshold=10**6)+basis).encode()).hexdigest(); f=f'{CACHE}/dm_{key}.pkl'
    if not os.path.exists(f): m,dm,mf=scf_density(el,R,basis); pickle.dump((dm,mf.converged,mf.e_tot),open(f,'wb'))
    from pyscf import gto; dm=pickle.load(open(f,'rb'))[0]; ne=0
    m=gto.M(atom=[(e,tuple(r)) for e,r in zip(el,R)],basis=basis,unit='Angstrom',verbose=0,spin=None)
    return lambda X,Y,Z: grid_density(m,dm,X,Y,Z)
