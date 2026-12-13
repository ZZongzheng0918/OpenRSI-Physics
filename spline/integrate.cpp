// H3D-SD continuous upper-certificate replay. Binary64 nearest, no contraction.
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

// Affine enclosures on a normalized box. Three shared real noise variables,
// and an independent absolute remainder per output.
struct J{
 double c,x,y,z,e;
 J(){}
 J(double v):c(v),x(0),y(0),z(0),e(0){}
 J(double v,double i,double j,double k,double a):c(v),x(i),y(j),z(k),e(a){}
 double rad()const{return inflate(ab(x)+ab(y)+ab(z)+e);}
 double high()const{return up(c+rad());}
 double low()const{return dn(c-rad());}
};
static inline J fuzz(double v,double r){return J(v,0,0,0,r);}
static inline J rat(double v){return fuzz(v,ab(v)*1.e-15);}
static inline J operator-(J a){return J(-a.c,-a.x,-a.y,-a.z,a.e);}
static inline J operator+(J a,J b){
 double c=a.c+b.c,x=a.x+b.x,y=a.y+b.y,z=a.z+b.z;
 return J(c,x,y,z,inflate(a.e+b.e+2e-15*(ab(c)+ab(x)+ab(y)+ab(z))));
}
static inline J operator-(J a,J b){return a+(-b);}
static inline J operator*(J a,J b){
 double r=a.rad(),s=b.rad(),l=ab(a.c),m=ab(b.c);
 return J(a.c*b.c,a.c*b.x+b.c*a.x,a.c*b.y+b.c*a.y,a.c*b.z+b.c*a.z,
          inflate(l*b.e+m*a.e+r*s+3e-15*(l+r)*(m+s)));
}
static inline J operator*(double k,J b){
 return J(k*b.c,k*b.x,k*b.y,k*b.z,inflate(ab(k)*(b.e+2e-15*(ab(b.c)+b.rad()))));
}
static inline J compose(J a,double value,double slope,double err){
 return J(value,a.x*slope,a.y*slope,a.z*slope,inflate(err+ab(slope)*(a.e+2e-15*a.rad())));
}
static inline J reciprocal(J a){
 double r=a.rad(),m=a.c;require(m>r);
 double inv=1/m;
 return compose(a,inv,-inv*inv,inflate(inv*(4e-15+r*inv*(5e-15+r/dn(m-r)))));
}
static inline J root(J a){
 double l=a.low(),u=a.high();
 if(l<=1.e-28 || l<a.c*.1){double v=up(sqrt(mx(0,u)));return fuzz(.5*v,up(.5*v));}
 double b=sqrt(a.c),r=a.rad();
 return compose(a,b,.5/b,inflate(6e-15*b+r*r/(8*l*sqrt(l))));
}
static inline J sqr(J a){return a*a;}
static inline double atan_small(double v){
 double a=0;
 for(int i=24;i>=0;i--)a=1./(2*i+1)-v*v*a;
 return a*v;
}
static inline J near_D(J t){
 // D=sqrt(1+t^2)*atan2(1,t)-t/sqrt(1+t^2)
 double m=t.c,r=t.rad();require(m>=0&&m<=2);
 double phi=m<=.5?1.5707963267948966-atan_small(m):.7853981633974483-atan_small((m-1)/(m+1));
 double h=sqrt(1+m*m),v=1/h;
 return compose(t,h*phi-m*v,m*v*phi-v-v*v*v,inflate(1e-13+2.5*r*r));
}

static inline bool usable(double a){return a>=0 && a<=2;}
static inline bool usable(J a){return a.c>=0 && a.c<=2 && a.rad()<=1;}
struct D5{
 double a[5];
 double& operator[](int i){return a[i];}
};
static D5 operator+(D5 a,D5 b){for(int i=0;i<5;i++)a[i]+=b[i];return a;}
static D5 operator-(D5 a,D5 b){for(int i=0;i<5;i++)a[i]-=b[i];return a;}
static D5 operator*(double c,D5 a){for(int i=0;i<5;i++)a[i]*=c;return a;}
static double dot(D5 a,D5 b){double s=0;for(int i=0;i<5;i++)s+=a[i]*b[i];return s;}
static double len(D5 a){return sqrt(dot(a,a));}

static double mu,goal,rad0;
static J mr;
static inline J literal(double a){return fuzz(a,ab(a)*3.e-15+1.e-220);}
static inline double root(double a){return sqrt(a);}
static inline double reciprocal(double a){return 1/a;}
static inline double near_D(double t){double h=sqrt(1+t*t);return h*atan2(1.,t)-t/h;}
static inline bool pos(double t){return t>0;}
static inline bool pos(J t){return t.low()>1e-24;}
static inline double cen(double t){return t;}
static inline double cen(J t){return t.c;}
static inline double cs(double x,double){return x;}
static inline J cs(double x,J){return literal(x);}
// x is an exactly represented load position. In the circle branch
// the squared radius s is fixed instead, and x varies with y.
template<class V> static bool elastic(double x,V y,V z,V*o,double fixed=-1){
 if(x>8){for(int i=0;i<5;i++)o[i]=0;return true;}
 V s=V(x)*V(x)+y*y,xp=V(x);
 if(fixed>=0){
    s=V(fixed);
    V r=s-y*y;
    if(!pos(r))return false;
    xp=(x<0?-1.:1.)*root(r);
 }
 V a=s+z*z-1,disc=a*a+4*z*z;
 if(!pos(disc))return false;
 V W=root(disc),t,n;
 if(!pos(W))return false;
 if(cen(a)>=0){t=root(.5*(W+a));if(!pos(t))return false;n=z*reciprocal(t);}
 else {n=root(.5*(W-a));if(!pos(n))return false;t=z*reciprocal(n);}
 if(!pos(1+n)||!pos(1+t*t)||!usable(t))return false;
 V h=root(1+t*t);if(!pos(h))return false;
 V v=reciprocal(h),q=v*v,u=t*v,e=reciprocal(1+n),I=reciprocal(W);
 V A=n*n*n*I,B=t*n*n*I,C=t*t*n*I,X=xp*v,Y=y*v;
 V D=near_D(t),H=u*D-q;
 V F=(-.25)*D,uv=u*q;
 V G=cs(.3/16,t)*D+cs(1./24,t)*uv*(cs(1.7,t)-cs(.8,t)*e*e);
 V R=.125*B*v*q-cs(1./24,t)*uv*(3-cs(.4,t)*(n+3)*e*e*e);
 V tx=cs(mu,t)*X*(cs(5.2,t)*F+12*G+8*X*X*R);
 V ty=cs(mu,t)*X*(cs(1.2,t)*F+4*G+8*Y*Y*R);
 V tz=-cs(mu,t)*X*B*v;
 V txy=cs(mu,t)*Y*(2*F+4*G+8*X*X*R);
 V txz=cs(mu,t)*(n*(1.5*H+.5*q)-X*X*C*q);
 V tyz=-cs(mu,t)*X*Y*C*q;
 V tt=-cs(2./15,t)*q*(n+e)+n*(cs(1.3,t)*H+cs(.7,t)*q);
 V Q=q*(cs(2./15,t)*(n+2)*e*e-C);
 V xx=tt+Q*X*X+tx,yy=tt+Q*Y*Y+ty;
 o[0]=.5*(xx-yy);
 o[1]=cs(.28867513459481288225,t)*(2*(tz-A)-xx-yy);
 o[2]=Q*X*Y+txy;o[3]=-B*v*X+txz;o[4]=-B*v*Y+tyz;
 return true;
}
struct Atom{double x;D5 E;};
struct Set{int n;Atom a[6];double w[6];D5 r;double tau,val;};
// Numerical oracle only. The verifier can use any nonnegative weights.
static bool subset(Atom* list,int n,int mask,D5 d,Set&out){
 int count=0;Atom a[6];
 require(n>=1 && n<=6);
 for(int i=0;i<n;i++)if(mask&(1<<i))a[count++]=list[i];
 if(count>5)return false;
 D5 y={},dp=d,orth[5];double R[5][5]={};
 for(int i=1;i<count;i++){
   D5 w=a[i].E-a[0].E,q=w;
   for(int j=1;j<i;j++){R[j][i]=dot(q,orth[j]);q=q-R[j][i]*orth[j];}
   double l=len(q);if(l<1e-10)return false;
   R[i][i]=l;orth[i]=(1/l)*q;
   y=y+((-.5*dot(w,w)-dot(w,y))/l)*orth[i];
   dp=dp-dot(d,orth[i])*orth[i];
 }
 double r2=rad0*rad0-dot(y,y);if(r2<=0||len(dp)<1.e-11)return false;
 double tau=sqrt(r2)/len(dp);
 D5 u=y-tau*dp;
 double b[6]={1};
 for(int i=count-1;i>=1;i--){
    double p=dot((-tau)*d-u,orth[i]);
    for(int j=i+1;j<count;j++)p-=R[i][j]*b[j];
    b[i]=p/R[i][i];b[0]-=b[i];
    if(b[i]<-1e-9)return false;
 }
 if(b[0]<-1e-9)return false;
 D5 r=u-a[0].E;
 for(int i=0;i<n;i++)if(!(mask&(1<<i))&&len(r+list[i].E)>rad0+1.e-10)return false;
 out.n=count;out.r=r;out.tau=tau;out.val=dot(d,r);
 for(int i=0;i<count;i++){out.a[i]=a[i];out.w[i]=mx(0,b[i]);}
 return true;
}
static bool add(Set &s,Atom b,D5 d){
 Atom list[6];for(int i=0;i<s.n;i++)list[i]=s.a[i];
 int n=s.n+1;list[n-1]=b;
 for(int mask=(1<<n)-1;mask>=(1<<(n-1));mask--)if(subset(list,n,mask,d,s))return true;
 return false;
}
static Set opt(double y,double z,D5 d){
 Atom list[260];int n=0;
 double rim=sqrt(mx(0,1-y*y));
 auto push=[&](double x){
    Atom p;p.x=x;
    if(elastic(x,y,z,p.E.a))list[n++]=p;
 };
 push(10);for(int i=-60;i<=60;i++)push(i*.02);
 for(int sign=-1;sign<=1;sign+=2){
   push(sign*rim);
   for(double u=.000025;u<.08;u*=4){push(sign*(rim-u));push(sign*(rim+u));}
 }
 Set sol={};sol.val=-1;
 add(sol,list[0],d);
 for(int it=0;it<32;it++){
    int k=-1;double worst=rad0*rad0+1.e-11;
    for(int j=0;j<n;j++){
       D5 a=sol.r+list[j].E;double f=dot(a,a);
       if(f>worst){worst=f;k=j;}
    }
    if(k<0){
       if(it>=22)break;
       for(int j=0;j<sol.n;j++){
          double x=sol.a[j].x;if(x>8)continue;
          double dt=.003;D5 a=sol.r+sol.a[j].E;
          double m=dot(a,a);
          for(int q=0;q<3;q++){
             D5 l,h;
             if(!elastic(x-dt,y,z,l.a)||!elastic(x+dt,y,z,h.a))break;
             double f=dot(l+sol.r,l+sol.r),g=dot(h+sol.r,h+sol.r);
             double b=2*m-f-g;
             double t=b>1.e-18?mn(1.,mx(-1.,.5*(g-f)/b)):(g>f?1.:-1.);
             x+=dt*t;dt*=.18;
             if(!elastic(x,y,z,a.a))break;
             m=dot(a+sol.r,a+sol.r);
             if(m>worst){list[n]={x,a};k=n++;worst=m;}
          }
       }
       if(k<0||n>235)break;
    }
    if(!add(sol,list[k],d))break;
 }
 return sol;
}

static double row[40];
template <class V> static void getD(V s,V t,V *d){
 for(int i=0;i<4;i++){
    V f=0;
    for(int j=2;j>=0;j--){
       V v=0;
       for(int k=2;k>=0;k--)v=v*t+cs(row[4+9*i+3*j+k],t);
       f=f*s+v;
    }
    d[i?i+1:0]=f;
 }
 d[1]=cs(1.7320508075688772935,s)*d[0];
}
static bool readrow(FILE* f){
 for(int i=0;i<40;i++){
    unsigned long long bits;static_assert(sizeof(bits)==8 && sizeof(double)==8,"binary64");
    if(fscanf(f,"%llx",&bits)!=1)return false;
    memcpy(&row[i],&bits,8);require(isfinite(row[i])&&ab(row[i])<=1.e8);
 }
 require(row[1]>0&&row[3]>0);
 return true;
}

struct Stat{
 unsigned long long n,evals,cut,tally;
 double center,lb,unc,discard,mass;
};
static Stat st;
static double tol,base;
static int maxD=30;
static inline double mag(J a){return up(ab(a.c)+a.rad());}
static inline double mrad(J a){return up(ab(a.c)+a.e);}
static inline double mag5(J *a){
 double v=0;for(int i=0;i<5;i++){double x=mag(a[i]);v+=x*x;}
 return inflate(sqrt(v));
}
static void addleaf(int depth,double val,double c,double r,double mass,bool cut){
 double h=1./double(uint64_t(1)<<depth);
 // row[1] and row[3] are the half widths of the original knot intervals.
 J area=(4*h)*literal(row[1])*literal(row[3]);
 J term=area*J(val);
 require(isfinite(term.low())&&isfinite(term.high()));
 st.lb=dn(st.lb+term.low());
 st.center+=area.c*c;st.unc+=area.c*r;
 st.mass+=area.c*mass;
 st.n++;st.tally+=uint64_t(1)<<(maxD-depth);
 if(cut){st.cut++;st.discard+=area.c*ab(val);}
}
// All terms refer to half the quadratic expression. Control d is
// the weak-test vector, and the load multipliers are positive doubles.
static bool bound(J y,J z,J*d,Set &a,double v,J &f){
 J P[5],Q(0),sum(0);
 for(int k=0;k<5;k++)P[k]=d[k];
 if(!isfinite(a.tau)||a.tau<=0||a.n<1||a.n>5)return false;
 double sc=mn(1000.,1/a.tau)*v;
 for(int j=0;j<a.n;j++){
    double q=a.w[j]*sc;
    if(!(q>=0&&q<1.e12))return false;
    if(q<1e-20)continue;
    double x=a.a[j].x;
    if(!(x==10||ab(x)<1.7))return false;
    J E[5];
    double circ=(ab(x)>.36&&x*x+y.c*y.c>.73&&x<8)?x*x+y.c*y.c:-1.;
    if(!elastic(x,y,z,E,circ))return false;
    Q=Q+J(q);
    for(int k=0;k<5;k++){P[k]=P[k]+q*E[k];sum=sum+q*(E[k]*E[k]);}
 }
 if(Q.low()<1e-18)return false;
 J nrm(0);
 for(int k=0;k<5;k++)nrm=nrm+P[k]*P[k];
 f=.5*(sum-nrm*reciprocal(Q)-mr*mr*Q);
 return isfinite(f.c)&&isfinite(f.rad())&&f.e>=0;
}
static void visit(double s,double t,double u,double v,int depth){
 J a(s,u,0,0,0),b(t,0,v,0,0),d[5];
 getD(a,b,d);
 J y=literal(row[0])+literal(row[1])*a,z=literal(row[2])+literal(row[3])*b;
 D5 c={};
 for(int k=0;k<5;k++)c[k]=d[k].c;
 double l=len(c),m=mag5(d),maxerr=tol*(l+base),trivial=up(mr.high()*m);
 require(isfinite(trivial)&&isfinite(l)&&m>=0);
 bool valid=false;
 J f(0);
 if(trivial<=maxerr){addleaf(depth,-trivial,0,trivial,l,true);return;}
 if(depth>=3&&l>1e-16){
    st.evals++;
    Set a=opt(y.c,z.c,(1/l)*c);
    valid=bound(y,z,d,a,l,f);
    if(valid&&(f.e<=maxerr||depth>=maxD)){
        double lb=dn(f.c-f.e);
        if(lb>=-trivial){addleaf(depth,lb,f.c,f.e,l,false);return;}
    }
 }
 if(depth>=maxD){addleaf(depth,-trivial,0,trivial,l,true);return;}
 double sx=0,sz=0;
 for(int i=0;i<5;i++){sx+=ab(d[i].x);sz+=ab(d[i].y);}
 double k=8*l+.2;
 bool byY=(k*row[1]*u+sx>k*row[3]*v+sz);
 if(!valid&&depth>=3)byY=(row[1]*u>12*row[3]*v);
 if(u>16*v)byY=true;
 if(v>16*u)byY=false;
 if(byY){visit(s-u*.5,t,u*.5,v,depth+1);visit(s+u*.5,t,u*.5,v,depth+1);}
 else {visit(s,t-v*.5,u,v*.5,depth+1);visit(s,t+v*.5,u,v*.5,depth+1);}
}
int main(int argc,char**argv){
 if(argc!=9)return 2;
 FILE*f=fopen(argv[1],"r");require(f!=nullptr);
 int code=atoi(argv[2]),G=atoi(argv[3]);
 require((code==20||code==22)&&G>=400000&&G<=460000);
 mu=code*.01;goal=G/100000.;rad0=1/goal;mr=literal(rad0);
 tol=atof(argv[4]);base=atof(argv[5]);maxD=atoi(argv[6]);
 int l=atoi(argv[7]),r=atoi(argv[8]),n;
 require(fscanf(f,"%d",&n)==1&&l>=0&&l<r&&r<=n&&maxD>0&&maxD<=40);
 for(int i=0;i<r;i++){
    require(readrow(f));if(i<l)continue;
    st.tally=0;
    visit(0,0,1,1,0);require(st.tally==(uint64_t(1)<<maxD));
    if((i-l+1)%16==0){printf("progress %d leaves %llu lb %.11g mid %.11g err %.5g\n",i,st.n,st.lb,st.center,st.unc);fflush(stdout);}
 }
 unsigned long long bits=0;memcpy(&bits,&st.lb,8);
 printf("RESULT %d %d %d %d %d %llu %llu %llu %.17g %.12g %.12g %.12g %.12g %016llx\n",code,G,l,r,n,st.n,st.evals,st.cut,st.lb,st.center,st.unc,st.discard,st.mass,bits);
 return 0;
}
