"""Exact Laurent expansion on an L by L torus. Paths are packed integer bond currents."""
from collections import defaultdict, Counter
from functools import lru_cache
from math import comb
from itertools import product
class Grid:
    def __init__(self,L):
        self.L=L
        self.V=V=L*L
        self.origin=0
        jump=self.jump=[[] for i in range(V)]
        self.bias=sum(32<<(i*6) for i in range(2*V))
        self.shifts=[]
        for i in range(V):
            x,y=i%L,i//L
            for u,v in [(1,0),(0,1),(-1,0),(0,-1)]:
                j=(x+u)%L+L*((y+v)%L)
                edge=2*(i if u+v>0 else j)+abs(v)
                jump[i].append((j,(u+v)*(1<<(6*edge))))
            self.shifts.append([((k%L-x)%L+L*((k//L-y)%L)) for k in range(V)])
        self.long=[]
        for i in range(V):
            row=[]
            for a in range(4):
                s=0;j=i
                for h in range(4):
                    j,z=jump[j][a];s+=z
                row.append((j,s))
            self.long.append(row)
        self.maps=[]
        for d,e in product(range(4),[-1,1]):
            self.maps.append([(
                               ((i%L)*([1,0,-1,0][d])+(i//L)*([1,0,-1,0][(d+e)%4]))%L+
                               L*(((i%L)*([0,1,0,-1][d])+(i//L)*([0,1,0,-1][(d+e)%4]))%L)) for i in range(V)])
        self.dirs=[(d,(d+e)%4) for d,e in product(range(4),[-1,1])]
        self.memo={0:0}
        self.labels=[0]
    def unpack(self,key):
        v=self.bias+key
        assert v>=0
        # XOR isolates all nonzero 6-bit blocks
        xor=v^self.bias
        while xor:
            k=((xor&-xor).bit_length()-1)//6
            value=((v>>(6*k))&63)-32
            yield k//2,k%2,value
            xor &= ~(63<<(6*k))
    def orbit(self,key):
        if not key:return 0
        key=abs(key)
        if key in self.memo:return self.memo[key]
        # translate so an occupied edge starts at the origin
        items=list(self.unpack(key))
        anchor=items[0][0]
        if anchor:
            s=self.shifts[anchor]
            key=abs(sum(v<<(12*s[i]+6*a) for i,a,v in items))
            if key in self.memo:return self.memo[key]
        z=len(self.labels)
        self.labels.append(key)
        for perm,dirs in zip(self.maps,self.dirs):
            edges=[]
            for i,a,v in items:
                j=perm[i]
                b=dirs[a]
                if b>1:j=self.jump[j][b][0];v=-v
                edges.append((j,b%2,v))
            for j in {u for u,a,v in edges}:
                s=self.shifts[j]
                f=abs(sum(v<<(12*s[i]+6*a) for i,a,v in edges))
                assert self.memo.setdefault(f,z)==z
        return z
    def phase(self,key):
        L=self.L
        return sum(v*((i%L if a else 0)+(2 if L%8==0 and (i//L if a else i%L)==L-1 else 0)) for i,a,v in self.unpack(key))%4
    @lru_cache(None)
    def paths(self,h,t=0):
        if h+t==0:return {0:{0:1}}
        if h:p=self.paths(h-1,t);jumps=self.jump
        else:p=self.paths(0,t-1);jumps=self.long
        out=defaultdict(Counter)
        for x,d in p.items():
            for y,v in jumps[x]:
                b=out[y]
                for a,n in d.items():b[a+v]+=n
        return dict(out)
    def endpoint(self,x):
        L=self.L
        a,b=x%L,x//L
        return sorted([min(a,L-a),min(b,L-b)],reverse=True)
    def mult(self,i,j):
        a,b=self.endpoint(i+self.L*j)
        return (1 if a==b else 2)*(1 if 2*a in (0,self.L) else 2)*(1 if 2*b in (0,self.L) else 2)
    @lru_cache(None)
    def moment(self,h,t):
        # normalized trace of H^h T^t, splitting the closed word into paths
        m=(h+4*t)//2
        k=min(t,m//4)
        a=min(h,m-4*k)
        if not h:return self.tmoment(t)
        left,right=self.paths(a,k),self.paths(h-a,t-k)
        w=Counter()
        for x,d in left.items():
            if x not in right:continue
            i,j=self.endpoint(x)
            if x!=i+self.L*j:continue
            mult=self.mult(i,j)
            for p,n in d.items():
                for q,r in right[x].items():
                    w[self.orbit(p-q)]+=mult*n*r
        return w
    def tmoment(self,t):
        w=Counter()
        for u,v in self.paths(0,t).get(0,{}).items():w[self.orbit(u)]+=v
        return w
    @lru_cache(None)
    def kt(self,k,t=0):
        d=Counter()
        for j in range(k+1):
            f=(-4)**(k-j)*comb(k,j)
            for a,v in self.moment(2*j,t).items():d[a]+=f*v
        return d
    def blocks(self,m):
        for x,d in sorted(self.paths(m).items()):
            i,j=self.endpoint(x)
            if x!=i+self.L*j:continue
            b=sorted(d)
            ans=[self.phase(k) for k in b]
            if len(b)>len(set(p%2 for p in ans)):yield b,ans
    def active(self):
        for a,x in enumerate(self.labels):
            if a==0:continue
            s=self.phase(x)
            if not s%2:yield a,(-1)**(s//2)
