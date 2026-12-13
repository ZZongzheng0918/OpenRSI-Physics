// Diagnostic probe. This file is not used in the continuum inequalities.
#define main certificate_main
#include "integrate.cpp"
#undef main
int main(int argc,char**argv){
 if(argc!=3)return 2;
 FILE*f=fopen(argv[1],"r");require(f!=nullptr);int n;require(fscanf(f,"%d",&n)==1);
 int code=atoi(argv[2]);mu=code*.01;goal=code==20?4.31730:4.18070;rad0=1/goal;mr=literal(rad0);
 for(int i=0;i<n;i++){
    require(readrow(f));
    for(int j=0;j<5;j++){
       double u=.91*sin(31*i+j*2.13),v=.93*cos(i*7.21+j);
       double y=row[0]+row[1]*u,z=row[2]+row[3]*v;
       D5 d;getD(u,v,d.a);
       double l=len(d);if(l<1e-14)continue;
       Set a=opt(y,z,(1/l)*d);
       double hy=1./128,hz=1./128;
       J p(u,hy,0,0,0),q(v,0,hz,0,0),e[5],F;
       getD(p,q,e);
       J yj=literal(row[0])+literal(row[1])*p,zj=literal(row[2])+literal(row[3])*q;
       if(!bound(yj,zj,e,a,l,F))continue;
       printf("%d %.17g %.17g %.17g %.17g %.17g %.17g %d",i,u,v,y,z,F.c,F.e,a.n);
       for(int k=0;k<5;k++)printf(" %.17g",d[k]);
       for(int h=0;h<a.n;h++){
          auto b=a.a[h];double x=b.x;
          double circ=(ab(x)>.36&&x*x+y*y>.73&&x<8)?x*x+y*y:-1.;
          printf(" %.17g %.17g %.17g",x,circ,a.w[h]*(mn(1000.,1/a.tau)*l));
          for(int k=0;k<5;k++)printf(" %.17g",b.E[k]);
       }
       printf("\n");
    }
 }
 return 0;
}
