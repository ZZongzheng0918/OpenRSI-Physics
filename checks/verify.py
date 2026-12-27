"""Exact graph tests for PC-6931. Python standard library, vertices numbered from 1."""
from itertools import combinations, permutations, product
from collections import Counter, defaultdict
from functools import lru_cache

def edges(t):
    return set(combinations(sorted(t), 2))

def pairs(T):
    return sorted(set().union(*(edges(t) for t in T)))

def parity(T):
    s=set()
    for t in T:
        s.symmetric_difference_update(edges(t))
    return s

def sparse(T):
    return all(len(set().union(*sub))>=len(sub)+2
               for size in range(2,len(T)+1) for sub in combinations(T,size))

def orbit(T):
    # Theorem 3 and the nonvanishing test of Lisitsyn et al.
    labels=sorted(set().union(*T))
    seen=set()
    def rec(left,R):
        if R in seen or len(left)>3*(len(T)-len(R)):
            return
        seen.add(R)
        if not left:
            if len(R)==len(T):
                yield tuple(sorted(R))
            return
        if len(R)==len(T):
            return
        a,b=min(left)
        for c in labels:
            if c in (a,b):
                continue
            v=tuple(sorted((a,b,c)))
            if v not in R and sparse(R|{v}):
                yield from rec(left ^ edges(v),R|{v})
    return sorted(rec(parity(T),frozenset()))

# Determinant on affine columns (1,x_i). Sparse coefficient dictionary.
# A monomial key is a sorted tuple of variable indices with repetition.
def determinant(T):
    labels=sorted(set().union(*T))
    cols=labels[2:]
    entries=[]
    for a,b,c in T:
        row={a:(c,b), b:(a,c), c:(b,a)}
        entries.append({j:row[v] for j,v in enumerate(cols) if v in row})
    @lru_cache(None)
    def minor(mask):
        if not mask:
            return {():1}
        row=entries[len(T)-bin(mask).count("1")]
        ans=defaultdict(int)
        for j,pair in row.items():
            if not (mask>>j)&1:
                continue
            s=(-1)**bin(mask%(1<<j)).count("1")
            for mon,c in minor(mask^(1<<j)).items():
                for v,sign in zip(pair,(s,-s)):
                    ans[tuple(sorted(mon+(v,)))]+=sign*c
        return {m:c for m,c in ans.items() if c}
    return minor((1<<len(T))-1)

def valuation(P,a,b):
    # Divide by (x_b-x_a) until the diagonal specialization is nonzero.
    v=0
    while True:
        diag=defaultdict(int)
        nxt=defaultdict(int)
        for mon,c in P.items():
            count=mon.count(b)
            tail=tuple(x for x in mon if x!=b)
            diag[tuple(sorted(tail+(a,)*count))]+=c
            for k in range(count):
                nxt[tuple(sorted(tail+(a,)*k+(b,)*(count-k-1)))]+=c
        if any(diag.values()):
            return v
        P={m:c for m,c in nxt.items() if c}
        assert P
        v+=1

def poles(T):
    P=determinant(T)
    assert P
    labels=sorted(set().union(*T))
    deleted=tuple(labels[:2])
    mult=Counter(e for t in T for e in edges(t))
    result=set()
    for a,b in pairs(T):
        exponent=mult[a,b]+2*((a,b)==deleted)-2*valuation(P,a,b)
        assert exponent<=1
        if exponent==1:
            result.add((a,b))
    return result

def end_vertices(T):
    return sorted(set().union(*T))

def pattern(T,rank):
    return tuple(int(sum(rank[t[k]]>rank[t[(k+1)%3]] for k in range(3))==2) for t in T)

def rooted(T):
    """Enumerate unique-source acyclic orientations without circular orders."""
    E=pairs(T)
    V=end_vertices(T)
    r=max(V,key=lambda v:sum(v in e for e in E))
    fixed=[(r,a+b-r) for a,b in E if r in (a,b)]
    free=[e for e in E if r not in e]
    for signs in product((0,1),repeat=len(free)):
        A=fixed+[e[::-1] if s else e for e,s in zip(free,signs)]
        incoming={v:0 for v in V}
        out={v:[] for v in V}
        for a,b in A:
            incoming[b]+=1
            out[a].append(b)
        if any(incoming[v]==0 for v in V if v!=r):
            continue
        order=[r]
        for a in order:
            for b in out[a]:
                incoming[b]-=1
                if not incoming[b]:
                    order.append(b)
        if len(order)==len(V):
            yield A,{v:i for i,v in enumerate(order)}

def closure(A,V,skip):
    # 0-1 directed lengths, with the tested edge removed in both directions.
    n=len(V)
    d=[[0 if a==b else n+1 for b in range(n+1)] for a in range(n+1)]
    for i,j in A:
        if (i,j)!=skip:
            d[i][j]=1
            d[j][i]=0
    for k in V:
        for i in V:
            for j in V:
                if d[i][k]+d[k][j]<d[i][j]:
                    d[i][j]=d[i][k]+d[k][j]
    return d

def classes(T):
    V=end_vertices(T)
    P=poles(T)
    C=Counter()
    N=defaultdict(set)
    for A,rank in rooted(T):
        c=pattern(T,rank)
        C[c]+=1
        for i,j in A:
            e=tuple(sorted((i,j)))
            if e in P:
                continue
            D=closure(A,V,(i,j))
            if D[j][i]>0 or D[i][j]>1:
                N[c].add(e)
    assert len(C)==2**len(T)
    return C,dict(N)

def brute(T):
    """Independent comparison with the full circular word graph."""
    V=end_vertices(T)
    n=len(V)
    P=poles(T)
    E=set(pairs(T))
    colors={}
    null=defaultdict(set)
    for seq in permutations(V[1:]):
        w=(1,)+seq
        colors[w]=pattern(T,{v:i for i,v in enumerate(w)})
    pending=set(colors)
    C=Counter()
    while pending:
        start=pending.pop()
        c=colors[start]
        C[c]+=1
        queue=[start]
        for w in queue:
            for i in range(n):
                j=(i+1)%n
                e=tuple(sorted((w[i],w[j])))
                if e in E:
                    if e not in P:
                        null[c].add(e)
                    continue
                v=list(w)
                v[i],v[j]=v[j],v[i]
                k=v.index(1)
                v=tuple(v[k:]+v[:k])
                assert colors[v]==c
                if v in pending:
                    pending.remove(v)
                    queue.append(v)
    return C,dict(null)

def parse(s):
    return tuple(sorted(tuple(sorted(map(int,t))) for t in s.split()))

def example(name,T,validate=True):
    reps=orbit(T)
    assert T in reps
    P=poles(T)
    n=len(T)+2
    conn=good=both=0
    rows=[]
    for S in reps:
        assert poles(S)==P
        C,N=classes(S)
        if validate:
            assert (C,N)==brute(S)
        a=[c for c in C if C[c]==1]
        b=[c for c in C if c not in N]
        ab=sorted(set(a)&set(b))
        rows.append((sum(C.values()),len(a),len(b),len(ab)))
        conn+=len(a)
        good+=len(b)
        both+=len(ab)
    print(name,n,len(reps),conn,good,both,"histogram",sorted(Counter(rows).items()),flush=True)
    return len(reps),conn,good,both

if __name__=="__main__":
    assert __debug__
    print("name n representatives connected good both histogram((rooted,connected,good,both),frequency)")
    tests=[
        ("square","123 134"),
        ("five","123 134 135"),
        ("six","123 345 156 246"),
        ("seven","123 145 167 246 357"),
        ("eight-I","123 345 567 178 248 468"),
        ("eight-R","123 124 125 346 357 458"),
        ("nine","125 235 345 146 137 578 679"),
    ]
    for name,s in tests:
        example(name,parse(s))
