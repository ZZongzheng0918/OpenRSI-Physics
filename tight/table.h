// H3D-SD continuous lower-certificate replay. Binary64 nearest, no contraction.
// No reliance on external numerical library enclosures. See proof.md.
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <string.h>
#ifdef __FAST_MATH__
#error Do not enable fast math
#endif
static_assert(FLT_RADIX==2 && DBL_MANT_DIG==53 && DBL_MAX_EXP==1024,"binary64");
static inline double ab(double x){return fabs(x);}
static inline double mx(double a,double b){return a>b?a:b;}
static inline double mn(double a,double b){return a<b?a:b;}
static inline void require(int ok){if(!ok){fprintf(stderr,"inclusion check failed\n");abort();}}
static inline double up(double a){return a+(ab(a)*1e-14+1e-230);}
static inline double dn(double a){return a-(ab(a)*1e-14+1e-230);}
static inline double inflate(double a){return a*1.000000000001+1.e-220;}
struct Ball{
 double c,e;
 Ball():c(0),e(0){}
 Ball(double v,double r=0):c(v),e(r){}
 double mag()const{return up(ab(c)+e);}
};
static Ball dec(double a){return Ball(a,ab(a)*3e-15+1.e-225);}
static inline Ball operator-(Ball a){return Ball(-a.c,a.e);}
static inline Ball operator+(Ball a,Ball b){double y=a.c+b.c;return Ball(y,up(a.e+b.e+ab(y)*1e-15));}
static inline Ball operator-(Ball a,Ball b){return a+(-b);}
static inline Ball operator*(Ball a,Ball b){
 double y=a.c*b.c;
 return Ball(y,up((ab(a.c)+a.e)*b.e+a.e*ab(b.c)+ab(y)*1e-15));
}
static inline Ball operator/(Ball a,double b){
 require(b>0);double y=a.c/b;return Ball(y,up(a.e/b+ab(y)*1e-15));
}
static inline Ball bp(Ball a,int p){Ball b(1);for(int j=0;j<p;j++)b=b*a;return b;}
static Ball bexp(Ball x){
 if(x.c+x.e < -120.)return Ball(0,1.e-51);
 require(x.mag()<=128);
 Ball v=x/256.,a(1);
 for(int j=16;j>=1;j--)a=Ball(1)+a*v/j;
 a.e=up(a.e+1.e-19);
 for(int j=0;j<8;j++)a=a*a;
 return a;
}
struct Raw{int kind,p,q;double alpha,y0,beta,c;};
static const Raw raw[2][495]={
{
#include "case020.inc"
},{
#include "case022.inc"
}};
constexpr int K=30,L=14,NC=(L+1)*(L+2)/2;
struct Univariate{
 Ball a[K+1];
 double tail=0,mag=0,rest[L+2]={};
 void finish(){
    double t=tail;
    for(int j=K;j>=0;j--){t=up(t+a[j].mag());if(j<=L+1)rest[j]=t;}
    mag=t;
 }
};
static int comb(int n,int k){int v=1;for(int j=0;j<k;j++)v=v*(n-j)/(j+1);return v;}
// F(x)=x^p exp(-alpha (x-o)^2-beta x). Derivatives are in physical x.
// Expand F at x=b+h v through K+2. On |v|<=1 bound the remaining
// coefficients and their first two derivatives via a circle of radius 4.
static void expand1(double b,double h,Ball alpha,Ball o,Ball beta,int p,Univariate* out,double factor){
 Ball d=Ball(b)-o,A=-alpha*d*d-beta*b,B=-Ball(h)*(2*alpha*d+beta),C=-alpha*(h*h);
 Ball s[K+3];s[0]=bexp(A);s[1]=B*s[0];
 for(int i=2;i<=K+2;i++)s[i]=(B*s[i-1]+2*C*s[i-2])/i;
 Ball poly[6];for(int j=0;j<=p;j++)poly[j]=comb(p,j)*bp(b,p-j)*bp(h,j);
 Ball expo=A+4*Ball(B.mag())+16*Ball(C.mag());
 double ma=(bp(Ball(b)+Ball(4*h),p)*bexp(expo)).mag();
 if(expo.c+expo.e < -115){
    // Cauchy derivative bound on a disk of radius 1 about every |v|<=1.
    for(int j=0;j<3;j++)out[j].tail=inflate(out[j].tail+2*ma*factor/(mn(1,h)*mn(1,h)));
    return;
 }
 for(int j=0;j<3;j++){
   double w=factor;
   for(int k=0;k<j;k++)w/=h;
   // sum_{r>=K+1+j} r^j 4^-r <= 2* (K+3)^j *4^(-K-1-j)
   double q=1;for(int k=0;k<=K+j;k++)q*=.25;
   double mult=(j==0?1:(j==1?K+3:(K+3)*(K+3)));
   out[j].tail=inflate(out[j].tail+2*mult*ma*q*w);
   for(int i=0;i<=K;i++){
     int k=i+j;
     Ball tmp;
     for(int r=0;r<=p&&r<=k;r++)tmp=tmp+poly[r]*s[k-r];
     out[j].a[i]=out[j].a[i]+tmp*(w*(j==0?1:(j==1?k:k*(k-1))));
   }
 }
}
struct Coord{double center,h;};
static Coord yy[160],zz[160];static int ny,nz;
static int coords(Coord *co,double h,double change,double hi){
 int n=0;
 for(double x=0;x<hi;x+=h){
   if(x>=change){change*=2;h*=2;}
   co[n++]={x+h*.5,h};
 }
 require(n<=160);return n;
}
static int nearest(const Coord* co,int n,double x){
 int a=0,b=n-1;
 while(a<b){int m=(a+b)/2;if(x<co[m].center+co[m].h*.5)b=m;else a=m+1;}
 return a;
}
struct Poly{
 double coeff[NC],err,h11,h12,h22,d1,d2;
};
struct Tile{Poly p[5];};
static Tile* tiles;
static int caseid=0;
static void product(Ball *r,double &tail,const Univariate& f,const Univariate& g,Ball c){
 double e=f.rest[L+1]*g.mag;
 int idx=0;
 for(int i=0;i<=L;i++){
    Ball a=c*f.a[i];
    e+=f.a[i].mag()*g.rest[L+1-i];
    for(int j=0;j<=L-i;j++){r[idx]=r[idx]+a*g.a[j];idx++;}
 }
 tail=inflate(tail+inflate(e)*c.mag());
}
struct Three{Univariate axis[3];};
static void generate(){
 ny=coords(yy,1./16,2.,16.);
 nz=coords(zz,1./128,.125,64.);
 static Three left[495*96],down[495*96];require(ny<=96&&nz<=96);
 for(int n=0;n<495;n++){
   const Raw &a=raw[caseid][n];
   for(int i=0;i<ny;i++){
     auto f=left[n*ny+i].axis;auto c=yy[i];
     int p=2*a.p+(a.kind==2);
     if(a.y0==0)expand1(c.center,c.h,dec(a.alpha),0,0,p,f,1.);
     else for(int sign=-1;sign<=1;sign+=2)expand1(c.center,c.h,dec(a.alpha),sign*dec(a.y0),0,p,f,.5);
     for(int j=0;j<3;j++)f[j].finish();
   }
   for(int i=0;i<nz;i++){
     auto f=down[n*nz+i].axis;auto c=zz[i];
     int p=a.q+(a.kind==2?1:(a.kind==1?2:0));
     expand1(c.center,c.h,0,0,dec(a.beta),p,f,1.);
     for(int j=0;j<3;j++)f[j].finish();
   }
 }
 tiles=(Tile*)calloc(ny*nz,sizeof(Tile));require(tiles!=nullptr);
 double worst=0;
 for(int a=0;a<ny;a++)for(int b=0;b<nz;b++){
   // [rho_xx-rho_yy,2rho_zz-rho_xx-rho_yy,rho_xy,rho_xz,rho_yz].
   Ball sum[6][NC];double tail[6]={};
   for(int n=0;n<495;n++){
     const Raw &m=raw[caseid][n];Ball c=dec(m.c);
     auto f=left[n*ny+a].axis;auto g=down[n*nz+b].axis;
     if(m.kind==0)product(sum[0],tail[0],f[0],g[0],c);
     if(m.kind==1){
       product(sum[1],tail[1],f[0],g[2],c);
       product(sum[2],tail[2],f[2],g[0],c);
       product(sum[5],tail[5],f[1],g[1],-c);
     }
     if(m.kind==2){
       product(sum[3],tail[3],f[0],g[1],c);
       product(sum[4],tail[4],f[1],g[0],-c);
     }
   }
   for(int d=0;d<5;d++){
      Poly &p=tiles[a*nz+b].p[d];int idx=0;
      double err=d==0?tail[0]+tail[1]:(d==1?tail[0]+tail[1]+2*tail[2]:tail[d+1]);
      double l1=0,xx=0,xy=0,yy2=0,dx=0,dy=0;
      for(int i=0;i<=L;i++)for(int j=0;j<=L-i;j++){
        Ball r=d==0?sum[0][idx]-sum[1][idx]:(d==1?2*sum[2][idx]-sum[0][idx]-sum[1][idx]:sum[d+1][idx]);
        p.coeff[idx++]=r.c;err+=r.e;
        double v=ab(r.c);l1+=v;
        xx+=i*(i-1)*v;xy+=i*j*v;yy2+=j*(j-1)*v;
        dx+=i*v;dy+=j*v;
      }
      p.err=inflate(err+1.e-11*l1);
      p.h11=inflate(xx);p.h12=inflate(xy);p.h22=inflate(yy2);
      p.d1=inflate(dx);p.d2=inflate(dy);
      require(p.err>=0&&isfinite(p.err));worst=mx(worst,p.err);
   }
 }

 printf("tiles %dx%d global_max_poly_error %.10g\n",ny,nz,worst);fflush(stdout);
}
