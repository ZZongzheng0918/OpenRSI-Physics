#include "table.h"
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
 if(l<=0 || l<a.c*.1){double v=up(sqrt(mx(0,u)));return fuzz(.5*v,up(.5*v));}
 double b=sqrt(a.c),r=a.rad();
 return compose(a,b,.5/b,inflate(6e-15*b+r*r/(8*l*sqrt(l))));
}
static inline J sqr(J a){return a*a;}
static inline void trig(J q,J &s,J &c){
 // sin and cos of pi*q/2, 0<=q<=1. Only called with pure dyadic input.
 double p=1.5707963267948966,t=p*q.c,v=-t*t;
 double x=1,y=1;
 for(int i=11;i>=1;i--){x=1+v*x/((2*i+1)*(2*i));y=1+v*y/((2*i)*(2*i-1));}
 x*=t;double r=q.rad();double err=inflate(1e-13+1.24*r*r);
 s=compose(q,x,p*y,err);c=compose(q,y,-p*x,err);
}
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
struct Box{double c[3],d[3];};
static J variable(const Box &b,int i){
 return J(b.c[i],i==0?b.d[i]:0,i==1?b.d[i]:0,i==2?b.d[i]:0,0);
}
static inline J peval(const Poly &p,J a,J b){
 // Nominal polynomial and gradient by Horner. The Hessian bounds are valid on the entire square.
 double c=0,g=0,h=0;int idx=NC;
 for(int i=L;i>=0;i--){
    double row=p.coeff[--idx],s=0;
    for(int j=L-i;j>0;j--){s=s*b.c+row;row=row*b.c+p.coeff[--idx];}
    g=g*a.c+c;c=c*a.c+row;h=h*a.c+s;
 }
 double r=a.rad(),t=b.rad();
 double err=p.err+ab(g)*a.e+ab(h)*b.e+.5*p.h11*r*r+p.h12*r*t+.5*p.h22*t*t;
 return J(c,g*a.x+h*b.x,g*a.y+h*b.y,g*a.z+h*b.z,inflate(err));
}
static inline J normalize(J x,Coord h){
 return (1./h.h)*(x-J(h.center));
}
static inline int splitby(double a,double b,double c){return a>=b?(a>=c?0:2):(b>=c?1:2);}
static inline int splits(J a,J b){
 return splitby(ab(a.x)+ab(b.x),ab(a.y)+ab(b.y),ab(a.z)+ab(b.z));
}
static inline int residual(J y,J z,J *o){
 int i=nearest(yy,ny,y.c),j=nearest(zz,nz,z.c);
 J a=normalize(y,yy[i]),b=normalize(z,zz[j]);
 if(up(ab(a.c)+a.rad())>1.||up(ab(b.c)+b.rad())>1.)return splits(a,b);
 Tile &tile=tiles[i*nz+j];
 for(int k=0;k<5;k++)o[k]=peval(tile.p[k],a,b);
 return -1;
}

// Region 0: t=M in [0,2]. Region 1: v=1/M in [0,1/2], y,z bounded.
// Region 2: v in [0,1/2], whole angular domain with a tiny residual tail.
static int region,goal;
static double limit,largest;
static uint64_t attempts,leaves,cover;
static int deepest;
constexpr int DEPTH=62;
static int visit_box(const Box &b,double &score){
 J a=variable(b,0),b1=variable(b,1),b2=variable(b,2);
 J X,Y,n,w,u,v,Q,H,A,B,C,D,V2;
 J ca,sa,f[5],nxx,nyy,nzz,nxy;
 score=100;
 if(b.d[0]>.125)return 0;
 if(region!=1 && b.d[2]>.125)return 2;
 if(region==0){
    trig(b1,n,w);trig(b2,sa,ca);
    J h=root(1+a*a);v=reciprocal(h);u=a*v;V2=v*v;
    X=w*ca;Y=w*sa;
    int split=residual(h*Y,a*n,f);
    if(split>=0)return split;
    D=near_D(a);H=u*D-V2;
    J s=a*a+n*n;
    if(s.low()<.35*s.c){
       double t=mx(0,n.high()),p=mx(0,a.high());
       A=fuzz(.5*t,up(.5*t));double m=mn(p,.5*t);
       B=fuzz(.5*m,up(.5*m));C=fuzz(.5*t,up(.5*t));
    }else{
       J inv=reciprocal(s);A=(n*n*n)*inv;B=(a*n*n)*inv;C=(a*a*n)*inv;
    }
 }else{
    J h=root(1+a*a);u=reciprocal(h);v=a*u;V2=v*v;
    if(region==1){
       n=b2*a;Y=b1*v;
       if(n.low()>1||Y.low()>1){score=0;return -1;}
       J xx=1-n*n-Y*Y;
       if(xx.high()<0){score=0;return -1;}
       if(n.high()>1.5||Y.high()>1.5)return splits(n,Y);
       X=root(xx);
       int split=residual(b1,b2,f);if(split>=0)return split;
    }else{
       trig(b1,n,w);trig(b2,sa,ca);
       X=w*ca;Y=w*sa;
       for(int k=0;k<5;k++)f[k]=fuzz(0,1.e-10);
    }
    J na=n*a,den=1+na*na;
    if(den.low()<.5)return splits(na,n);
    J inv=reciprocal(den);
    A=n*na*na*inv;B=na*n*inv;C=n*inv;
    if(region==1){
      J invs=inv; // M^2/(M^2+N^2) for a=1/M
      if((1+n).low()<.5)return splits(n,Y);
      J q=reciprocal(1+n);
      Q=V2*(rat(2./15)*(n+2)*q*q-n*invs);
    }
    // atan(a)/a is regular at a=0. Alternating polynomial for a<=1/2.
    J at=rat(1./41);
    for(int i=19;i>=0;i--)at=rat(1./(2*i+1))-a*a*at;
    at.e=inflate(at.e+1.e-14);
    D=h*at-u;H=u*D-V2;
 }
 if((1+n).low()<.35)return splits(n,Y);
 J e=reciprocal(1+n),e2=e*e;
 J term=rat(2./15)*V2*(n+e);
 J tt=-term+n*(rat(1.3)*H+rat(.7)*V2);
 if(region==1){
    nxx=tt+Q*X*X;nyy=tt+Q*Y*Y;nxy=Q*X*Y;
 }else{
    J delta=2*term+A-rat(1.4)*n*V2;
    nxx=tt+delta*ca*ca;nyy=tt+delta*sa*sa;nxy=delta*ca*sa;
 }
 nzz=-A;
 J F=(-.25)*D,uv=u*V2;
 J G=rat(.3/16)*D+rat(1./24)*uv*(rat(1.7)-rat(.8)*e2);
 J R=.125*B*v*V2-rat(1./24)*uv*(3-rat(.4)*(n+3)*e*e2);
 J mu=rat(caseid?.22:.20);
 J tx=mu*X*(rat(5.2)*F+12*G+8*X*X*R);
 J ty=mu*X*(rat(1.2)*F+4*G+8*Y*Y*R);
 J tz=-mu*X*B*v;
 J txy=mu*Y*(2*F+4*G+8*X*X*R);
 J txz=mu*(n*(1.5*H+.5*V2)-X*X*C*V2);
 J tyz=-mu*X*Y*C*V2;
 J base[5]={nxx-nyy+f[0],2*nzz-nxx-nyy+f[1],txy+f[2],txz+f[3],-B*v*Y+f[4]};
 J odd[5]={tx-ty,2*tz-tx-ty,nxy,-B*v*X,tyz};
 double maxval=0,ax=0,ay=0,az=0;
 for(int sign=-1;sign<=1;sign+=2){
    J norm(0);double rx=0,ry=0,rz=0;
    for(int i=0;i<5;i++){
       J t=sign>0?base[i]+odd[i]:base[i]-odd[i];
       J weight=i==0?J(.25):(i==1?rat(1./12):J(1));
       norm=norm+weight*(t*t);
       rx+=weight.c*ab(t.x);ry+=weight.c*ab(t.y);rz+=weight.c*ab(t.z);
    }
    require(isfinite(norm.high()));
    if(norm.high()>maxval){
        maxval=norm.high();ax=ab(norm.x)+rx*rx;ay=ab(norm.y)+ry*ry;az=ab(norm.z)+rz*rz;
    }
 }
 score=maxval;
 if(maxval<limit)return -1;
 return splitby(ax,ay,az);
}
static bool visit(Box b,int depth){
 ++attempts;double score;int split=visit_box(b,score);
 if(split<0){
    require(isfinite(score)&&score<limit);
    ++leaves;cover+=uint64_t(1)<<(DEPTH-depth);
    if(depth>deepest)deepest=depth;
    largest=mx(largest,score);
    return true;
 }
 if(depth>=DEPTH||b.d[split]<1.e-10){
    printf("UNRESOLVED region %d depth %d c %.12g %.12g %.12g half %.6g %.6g %.6g bound %.12g\n",
           region,depth,b.c[0],b.c[1],b.c[2],b.d[0],b.d[1],b.d[2],score);return false;
 }
 double d=b.d[split]*.5;
 b.d[split]=d;
 Box left=b;left.c[split]-=d;b.c[split]+=d;
 return visit(left,depth+1)&&visit(b,depth+1);
}
int main(int argc,char**argv){
 if(argc<6){printf("case 0 or 1, target in ten-thousandths, region, first, stop; regions have 16 blocks\n");return 2;}
 caseid=atoi(argv[1]);goal=atoi(argv[2]);region=atoi(argv[3]);int start=atoi(argv[4]),stop=atoi(argv[5]);
 if(caseid<0||caseid>1||goal<40000||goal>45000||region<0||region>2||start<0||stop>16||start>=stop)return 2;
 limit=dn(100000000./(goal*goal));
 if(region!=2)generate();
 printf("case %d goal %d region %d start %d stop %d limit %.15g\n",caseid,goal,region,start,stop,limit);fflush(stdout);
 for(int i=start;i<stop;i++){
   cover=0;
   Box b={{1.,.5,.5},{1.,.5,.5}};
   if(region!=0)b.c[0]=b.d[0]=.25;
   if(region==1){b.c[1]=b.d[1]=8;b.c[2]=b.d[2]=32;}
   // Divide the second coordinate into sixteen strips.
   b.d[1]/=16;b.c[1]=(2*i+1)*b.d[1];
   if(!visit(b,0))return 1;
   require(cover==(uint64_t(1)<<DEPTH));
   printf("block %d cumulative %llu depth %d\n",i,(unsigned long long)leaves,deepest);fflush(stdout);
 }
 printf("PASS case=%d goal=%d region=%d blocks=[%d,%d) leaves=%llu maxDepth=%d minGap=%.9g\n",
   caseid,goal,region,start,stop,(unsigned long long)leaves,deepest,limit-largest);
 return 0;
}
