'use strict';
const [D,X,Z]=require('./profile11_net.json');
const n=X.length,S=2**36;
const ok=x=>{if(!x)throw Error('invalid certificate')};
ok(n===420&&Z.length===n&&D.join()==='6,4,3,2');
for(let x of X.concat(Z))ok(Number.isSafeInteger(x)&&Math.abs(x)<2**49);
const stride=D.map((v,i)=>D.slice(i+1).reduce((a,b)=>a*(b+1),1));
let N=0,pass=0,prune=0,center=0,maxDepth=0;
function good(x,z){
    for(let j=0;j<n;j++){
        if(x[j]<=0)return false;
        if(z[j]<=0)continue;
        if((BigInt(x[j])<<72n)<=BigInt(z[j])**3n)return false;
    }
    return true;
}
let memory=Array.from({length:90},()=>Array.from({length:4},()=>new Float64Array(n)))
const tmp=new Float64Array(8)
function split(z,l,r,j,upper){
    let d=D[j],m=stride[j],k=m*(d+1);
    for(let i=0;i<n;i+=k)for(let a=i;a<i+m;a++){
        for(let t=0;t<=d;t++)tmp[t]=z[a+t*m];
        l[a]=tmp[0];r[a+d*m]=tmp[d];
        for(let s=1;s<=d;s++){
            for(let t=0;t<=d-s;t++)tmp[t]=Math.floor((tmp[t]+tmp[t+1]+upper)*.5);
            l[a+s*m]=tmp[0];r[a+(d-s)*m]=tmp[d-s];
        }
    }
}
// Geometry calculations in exact fixed units. Every division must be exact.
// The heuristic below can propose a test but can never remove a box on its own.
const Q=(1n<<400n)*3n**20n*5n**12n;
function unit(x){
    const y=x*2**48;
    ok(Number.isSafeInteger(y));
    return BigInt(y)*(Q>>48n);
}
function div(x,b){ ok(x%b===0n);return x/b }
function mul(x,...rest){ for(const y of rest)x=div(x*y,Q);return x }
function verify(p,q,tag,param=0){
    const [l,a,y,c]=p.map(unit),[L,A,Y,C]=q.map(unit);
    const u=div(2n*l,3n),v=div(2n*L,3n);
    if(tag==='center'){
        ok(25n*l>=23n*Q&&25n*L<=27n*Q);
        ok(25n*(a-L+div(mul(L,L),3n))>=-Q&&25n*(A-l+div(mul(l,l),3n))<=Q);
        ok(100n*(3n*y+2n*l-mul(L,L))>=-18n*Q&&100n*(3n*Y+2n*L-mul(l,l))<=18n*Q);
        ok(10n*(30n*c+mul(l,l))>=-9n*Q&&10n*(30n*C+mul(L,L))<=9n*Q);
        return 2;
    }
    if(tag==='mass'){ok(3n*A<Q+u||3n*a>3n*Q-mul(u,u));return 1}
    if(tag==='upper'){
        const d=3n*(y-A+Q);
        ok(d>Q||(d>0n&&3n*A-3n*Q+mul(u,u)+3n*d-mul(d,d)>0n));
        return 1;
    }
    let s=unit(Math.floor(param*2**24)/2**24);
    ok(s>=0n&&s<=Q);
    if(tag==='lower'){
        const g=Q-s;
        ok(3n*Y<3n*(mul(3n*s-Q,3n*s<Q?A:a)-s-mul(s,s))+mul(u,g,g,g)+mul(u,u,s,s,s));
        return 1;
    }
    ok(['L1','L2','U1','U2'].includes(tag));
    const upper=tag[0]==='U',second=tag[1]==='2';
    if(upper&&s>Q-v)s=Q-v;
    ok(s>=0n&&(!upper||s<=Q-v));
    const r=Q-s;
    function moments(t){
        const d=mul(s,s)-mul(t,t);
        if(upper)return [Q-s+div(d,3n),Q/2n-div(2n*s,3n)+div(d,4n),Q/3n-s/2n+div(d,5n)];
        const m=Q-mul(t,t,s,s);
        return [
            div(Q+t+mul(Q-t,2n*s+mul(t,s,s)),3n),
            div(6n*mul(s,s)-3n*mul(t,t,s,s,s,s)+4n*mul(s,mul(m,r)+mul(t,r,r))+mul(m,r,r)+2n*mul(t,r,r,r),12n),
            div(mul(s,s,s),3n)-div(mul(t,t,s,s,s,s,s),5n)
                +2n*mul(t,div(mul(r,r),2n)-div(2n*mul(r,r,r),3n)+div(mul(r,r,r,r),4n))
                +mul(m-2n*mul(t,r),r,Q/3n-div(r,2n)+div(mul(r,r),5n))
        ];
    }
    const m0=moments(u),m1=moments(div(u+v,2n)),m2=moments(v);
    for(const ell of [upper?0n:s,Q]){
        const k=second?Q+ell:ell,f=second?ell:0n;
        const aa=2n*Q-3n*k+6n*f,bb=div(3n*(Q-k),2n);
        const lo=c+mul(aa,aa<0n?A:a)+mul(bb,bb<0n?Y:y);
        const hi=C+mul(aa,aa<0n?a:A)+mul(bb,bb<0n?y:Y);
        function ref([m,b,h]){return 6n*(h-mul(k,b)+mul(f,m))}
        const e0=ref(m0),e2=ref(m2),e1=2n*ref(m1)-div(e0+e2,2n);
        for(const e of [e0,e1,e2])ok(upper!==second?lo>e:hi<e);
    }
    return 1;
}
const eps=1.e-9;
function status(p,q){
    let [l,a,y,c]=p,[L,A,Y,C]=q;
    let u=2*l/3,v=2*L/3;
    if(3*A<1+u-eps||3*a>3-u*u+eps)return verify(p,q,'mass');
    let d=3*(y-A+1);
    if(d>1+eps|| (d>0 && 3*A-3+u*u+3*d-d*d>eps))return verify(p,q,'upper');
    for(let r=0;r<=32;r++){
        let t=r/32;
        if(Y+eps < (3*t-1)*(r<=10?A:a)-t-t*t+u*(1-t)*(1-t)*(1-t)/3+u*u*t*t*t/3)return verify(p,q,'lower',t);
    }
    const mu=.5*(u+v)
    function test(s,k,upper,flip,latter=false){
        // Test R=6c-6*k*b/4+6*flip*a against its value for the envelope at parameter s.
        const A1=2-3*k+6*flip,B1=1.5*(1-k)
        const lo=c+A1*(A1<0?A:a)+B1*(B1<0?Y:y);
        const hi=C+A1*(A1<0?a:A)+B1*(B1<0?y:Y);
        function ref(t){
            let at,bt,ct
            if(upper){
                at=1-s+(s*s-t*t)/3;bt=.5-2*s/3+(s*s-t*t)/4;
                ct=1/3-s/2+(s*s-t*t)/5;
            }else{
                let r=1-s,m=1-t*t*s*s;
                at=(1+t+(1-t)*(2*s+t*s*s))/3;
                bt=(6*s*s-3*t*t*s*s*s*s+4*s*(m*r+t*r*r)+m*r*r+2*t*r*r*r)/12;
                ct=s*s*s/3-t*t*s*s*s*s*s/5+2*t*(r*r/2-2*r*r*r/3+r*r*r*r/4)+(m-2*t*r)*r*(1/3-r/2+r*r/5);
            }
            return 6*(ct-k*bt+flip*at)
        }
        let vl=ref(u),vr=ref(v);
        let pad=eps+20*(v-u)*(v-u)
        return (upper?!latter:latter)?lo>Math.max(vl,vr)+pad:hi<Math.min(vl,vr)-pad;
    }
    if(L-l<.25){
      let t0=(3*(a+A)*.5-1-mu)/(1-mu);
      let s=Math.max(0,Math.min(1,t0/(1+Math.sqrt(Math.max(0,1+mu*t0)))));
      if(test(s,s,false,0)&&test(s,1,false,0))return verify(p,q,'L1',s);
      if(test(s,1+s,false,s,true)&&test(s,2,false,1,true))return verify(p,q,'L2',s);
      let r=Math.max(0,Math.min(1-v,1.5-Math.sqrt(Math.max(0,1.5*(A+a)+mu*mu-.75))));
      if(test(r,0,true,0)&&test(r,1,true,0))return verify(p,q,'U1',r);
      if(test(r,1,true,0,true)&&test(r,2,true,1,true))return verify(p,q,'U2',r);
    }
    if(l>=.9200001&&L<=1.0799999 && a-L+L*L/3>=-.0399999 && A-l+l*l/3<=.0399999 &&
       y/2+l/3-L*L/6>=-.0299999 && Y/2+L/3-l*l/6<=.0299999 &&
       c+l*l/30>=-.0299999 && C+L*L/30<=.0299999)return verify(p,q,'center');
    return 0;
}
function visit(p,q,x,z,d){
    N++;if(d>maxDepth)maxDepth=d;
    let code=status(p,q);
    if(code){if(code===1)prune++;else center++;return}
    if(good(x,z)){pass++;return}
    if(d>=76||N>3500000){
        let h=Infinity,minpos=0;
        for(let i=0;i<n;i++){let a=x[i]/S-Math.max(0,z[i]/S)**3;if(a<h){h=a;minpos=i}}
        throw Error(JSON.stringify({p,q,h,minpos,N,d,pass,prune,center}))
    }
    let j=0,k=0;
    for(let i=0;i<4;i++){let h=[1,2,3,5][i]*(q[i]-p[i]);if(h>k){j=i;k=h}}
    let mid=(p[j]+q[j])/2,lo=p.slice(),hi=q.slice();
    ok(p[j]<mid&&mid<q[j]&&mid-p[j]===q[j]-mid);
    lo[j]=hi[j]=mid;
    let [xl,xr,zl,zr]=memory[d];
    split(x,xl,xr,j,0);split(z,zl,zr,j,1);
    visit(p,hi,xl,zl,d+1);visit(lo,q,xr,zr,d+1)
}
visit([0,.25,-.5,-.125],[1.5,1,0,.125],new Float64Array(X),new Float64Array(Z),0)
console.log("PASS complete tree",N,"Bernstein leaves",pass,"geometric exclusions",prune,"central boxes",center,"maximum depth",maxDepth);
