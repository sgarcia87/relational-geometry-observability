"""Independent exact census and integral homology control. Python 3, networkx, sympy."""
from collections import defaultdict, Counter
from itertools import combinations, product
import networkx as nx
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form


def poly_add(a,b):
    z=[0]*max(len(a),len(b))
    for i,x in enumerate(a): z[i]+=x
    for i,x in enumerate(b): z[i]+=x
    while len(z)>1 and z[-1]==0: z.pop()
    return tuple(z)


def poly_mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): z[i+j]+=x*y
    while len(z)>1 and z[-1]==0: z.pop()
    return tuple(z)


def det_bass(G,signs):
    # Polynomial determinant via subset DP (no interpolation or evaluations).
    n=len(G); m=G.number_of_edges(); V=sorted(G); dp={0:(1,)}
    for i,v in enumerate(V):
        nxt={}
        for mask,p in dp.items():
            for j,w in enumerate(V):
                if mask>>j&1: continue
                if v==w: q=(1,0,G.degree(v)-1)
                elif G.has_edge(v,w): q=(0,-signs[tuple(sorted((v,w)))])
                else: continue
                if (mask>>(j+1)).bit_count()%2: q=tuple(-x for x in q)
                key=mask|1<<j
                nxt[key]=poly_add(nxt.get(key,(0,)),poly_mul(p,q))
        dp=nxt
    p=dp[(1<<n)-1]
    for _ in range(m-n): p=poly_mul(p,(1,0,-1))
    return p


def signings(G):
    E=sorted(tuple(sorted(e)) for e in G.edges()); tree=nx.bfs_tree(G,min(G)); T={tuple(sorted(e)) for e in tree.edges()}
    free=[e for e in E if e not in T]
    for ss in product((1,-1),repeat=len(free)):
        s=dict.fromkeys(E,1);s.update(zip(free,ss));yield s


def equiv(G,s,H,t):
    # Different test from cycle-basis equality: solve switching vertex labels on each isomorphism.
    if len(G)!=len(H) or G.number_of_edges()!=H.number_of_edges(): return False
    for p in nx.algorithms.isomorphism.GraphMatcher(G,H).isomorphisms_iter():
        labels={}
        ok=True
        for root in G:
            if root in labels: continue
            labels[root]=1; stack=[root]
            while stack and ok:
                u=stack.pop()
                for v in G[u]:
                    a=labels[u]*s[tuple(sorted((u,v)))]*t[tuple(sorted((p[u],p[v])))];
                    if v in labels:
                        if labels[v]!=a: ok=False;break
                    else: labels[v]=a;stack.append(v)
            if not ok: break
        if ok: return True
    return False


def core(G,s):
    C=nx.k_core(G,2); return C,{tuple(sorted(e)):s[tuple(sorted(e))] for e in C.edges()}


def qnorm(G,s):
    q=Counter()
    for a,b,c in combinations(sorted(G),3):
        es=[(a,b),(a,c),(b,c)]
        if all(e in s for e in es):
            h=s[es[0]]*s[es[1]]*s[es[2]]
            for e in es:q[e]+=h
    return sum(x*x for x in q.values())


def census():
    groups=defaultdict(list); per_n=Counter(); ngraphs=0
    for G in nx.graph_atlas_g():
        n=len(G); m=G.number_of_edges()
        if not (3<=n<=6 and m>=n and nx.is_connected(G)):continue
        ngraphs+=1
        for s in signings(G):
            per_n[n]+=1;groups[m,det_bass(G,s)].append((G,s))
    ambiguous=trivial=0; exceptions=[]
    for (m,P),members in groups.items():
        if len(members)<2:continue
        reps=[]
        for G,s in members:
            if not any(equiv(G,s,H,t) for H,t in reps):reps.append((G,s))
        if len(reps)<2:continue
        ambiguous+=1;G,s=reps[0];C,c=core(G,s)
        if all(equiv(C,c,*core(H,t)) for H,t in reps[1:]):trivial+=1;continue
        vals=sorted(qnorm(H,t) for H,t in reps)
        assert len(reps)==2 and len({len(H) for H,t in reps})==1
        exceptions.append((len(G),m,vals,P))
    P=(1,0,0,0,4,0,-8,0,30,0,-56,0,4,0,-120,0,457,0,-456,0,144)
    assert sum(per_n.values())==4518 and len(groups)==1043 and ambiguous==69 and trivial==68
    assert exceptions==[(6,10,[8,16],P)],exceptions
    print('Connected cyclic graph atlas count:',ngraphs)
    print('Gauge-fixed signings by n:',dict(sorted(per_n.items())))
    print('Groups (m, reciprocal signed zeta):',len(groups))
    print('Inequivalent signings in groups:',ambiguous,'same signed 2-core:',trivial)
    print('Unique exceptional group:',exceptions[0])
    E=[(0,1),(0,2),(0,5),(1,2),(1,3),(1,4),(2,5),(3,4),(3,5),(4,5)]
    G=nx.Graph(E)
    s=dict(zip(E,(1,1,1,-1,1,1,-1,1,-1,-1)))
    t=dict(zip(E,(1,1,1,-1,1,1,1,-1,-1,1)))
    assert det_bass(G,s)==det_bass(G,t)==P and (qnorm(G,s),qnorm(G,t))==(16,8) and not equiv(G,s,G,t)
    print('Explicit pair: exact polynomial and norms verified.')


def homology():
    rays=sorted(set([tuple(int(i==k) for i in range(4)) for k in range(4)]+[tuple(1 if k==i else s if k==j else 0 for k in range(4)) for i,j in combinations(range(4),2) for s in (-1,1)]+[(1,)+s for s in product((-1,1),repeat=3)]))
    E=[(i,j) for i,j in combinations(range(24),2) if sum(a*b for a,b in zip(rays[i],rays[j]))==0]
    G=nx.Graph(E); T=[c for c in combinations(range(24),3) if all(G.has_edge(*e) for e in combinations(c,2))]; Q=[c for c in combinations(range(24),4) if all(G.has_edge(*e) for e in combinations(c,2))]
    tree={tuple(sorted(e)) for e in nx.bfs_tree(G,0).edges()};chords=[e for e in E if e not in tree]
    # Integral cycle coordinates are exactly the chord coefficients in a fundamental cycle basis.
    def tri_coeff(c,e):
        return (int(e==(c[1],c[2]))-int(e==(c[0],c[2]))+int(e==(c[0],c[1])))
    M=Matrix([[tri_coeff(c,e) for c in T] for e in chords]); S=smith_normal_form(M,domain=ZZ)
    nonzero=[abs(int(S[i,i])) for i in range(min(S.shape)) if S[i,i]]
    assert len(nonzero)==72 and set(nonzero)=={1} and len(chords)==85
    # H2 is zero: every triangle lies in exactly one tetrahedron. The projected
    # boundaries of tetrahedra form a primitive rank-24 submodule of C2;
    # rank ker d2 is 96-72=24, so their quotient vanishes.
    counts=Counter(t for q in Q for t in combinations(q,3));assert len(Q)==24 and set(counts)==set(T) and set(counts.values())=={1}
    print('Peres integral Smith factors of d2 in cycle basis:',Counter(nonzero))
    print('H0=Z, H1=Z^13, H2=H3=0 (integral, no torsion).')

if __name__=='__main__':
    census();homology()
