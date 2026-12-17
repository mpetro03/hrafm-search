// colever.c - CO tip as a rigid lever (length l0) with a harmonic lateral spring k (eV/A^2), relaxed in a force field F[z][y][x][3] (eV/A)
#include <math.h>
#include <string.h>
// tip asymmetry: rest position of the CO displaced by (AX,AY) A (tilted CO), and direction-dependent stiffness k*[[KXX,KXY],[KXY,KYY]]
static double AX=0,AY=0,KXX=1,KXY=0,KYY=1;
void set_tip(double ax,double ay,double a,double b,double c){AX=ax;AY=ay;KXX=a;KXY=b;KYY=c;}
typedef struct{const double*F;int nx,ny,nz;double hx,hy,hz;}G;
static inline void fint(const G*g,double x,double y,double z,double*f){
  double u=x/g->hx,v=y/g->hy,w=z/g->hz; if(u<0)u=0; if(v<0)v=0; if(w<0)w=0; if(u>g->nx-1.001)u=g->nx-1.001; if(v>g->ny-1.001)v=g->ny-1.001; if(w>g->nz-1.001)w=g->nz-1.001;
  int i=(int)u,j=(int)v,k=(int)w; u-=i;v-=j;w-=k; f[0]=f[1]=f[2]=0;
  for(int c=0;c<8;c++){int a=c&1,b=(c>>1)&1,d=c>>2; double q=(a?u:1-u)*(b?v:1-v)*(d?w:1-w); const double*p=g->F+3*((size_t)((k+d)*g->ny+(j+b))*g->nx+(i+a)); f[0]+=q*p[0];f[1]+=q*p[1];f[2]+=q*p[2];}
}
static inline void res(const G*g,double X,double Y,double Za,double l0,double k,double dx,double dy,double*r,double*fz){
  double s=sqrt(l0*l0-dx*dx-dy*dy),f[3]; fint(g,X+dx,Y+dy,Za-s,f); double ux=dx-AX,uy=dy-AY; r[0]=f[0]+f[2]*dx/s-k*(KXX*ux+KXY*uy); r[1]=f[1]+f[2]*dy/s-k*(KXY*ux+KYY*uy); *fz=f[2]; }
// zs: descending heights of the undeflected oxygen above grid origin. out: fz[nx][ny][nz], d[nx][ny][nz][2]
int relax_co(const double*F,int nx,int ny,int nz,double hx,double hy,double hz,const double*xs,int NX,const double*ys,int NY,const double*zs,int NZ,double l0,double k,double*fz,double*d,int maxit,double tol){
  G g={F,nx,ny,nz,hx,hy,hz}; int bad=0;
  #pragma omp parallel for collapse(2) reduction(+:bad) schedule(static)
  for(int i=0;i<NX;i++)for(int j=0;j<NY;j++){double dx=AX,dy=AY;
    for(int m=0;m<NZ;m++){double Za=zs[m]+l0,r[2],f0=0; int it; double mu=0.6/k;
      res(&g,xs[i],ys[j],Za,l0,k,dx,dy,r,&f0); double n=hypot(r[0],r[1]);
      for(it=0;it<maxit&&n>tol;it++){ double h=0.01,a[2],b[2],t; res(&g,xs[i],ys[j],Za,l0,k,dx+h,dy,a,&t); res(&g,xs[i],ys[j],Za,l0,k,dx,dy+h,b,&t);
        double A=(a[0]-r[0])/h,B=(b[0]-r[0])/h,C=(a[1]-r[1])/h,D=(b[1]-r[1])/h; double O=.5*(B+C),tr=A+D,de=A*D-O*O,sx,sy;
        if(tr<0&&de>1e-12){sx=-(D*r[0]-O*r[1])/de; sy=-(A*r[1]-O*r[0])/de;} else {sx=mu*r[0];sy=mu*r[1];}      // Newton step at a minimum, otherwise follow the force
        double L=hypot(sx,sy); if(L>.12){sx*=.12/L;sy*=.12/L;}
        double nd=1e9,ex=dx,ey=dy,q[2]; double fr=1; for(int c=0;c<5;c++){ex=dx+fr*sx;ey=dy+fr*sy; double R=hypot(ex,ey); if(R>2.6){ex*=2.6/R;ey*=2.6/R;} res(&g,xs[i],ys[j],Za,l0,k,ex,ey,q,&t); nd=hypot(q[0],q[1]); if(nd<n*1.02||L>.1)break; fr*=.4;}
        dx=ex;dy=ey;r[0]=q[0];r[1]=q[1];n=nd;f0=t; }
      if(n>tol*50)bad++; size_t o=((size_t)i*NY+j)*NZ+m; fz[o]=f0; d[2*o]=dx;d[2*o+1]=dy; } }
  return bad; }
