from itertools import product, permutations, combinations
from collections import Counter, deque
from pathlib import Path
import json, math, subprocess, tempfile

def rank(xs):
    p={}
    for x in xs:
        while x:
            j=x.bit_length()-1
            if j in p:x^=p[j]
            else:p[j]=x;break
    return len(p)

def components(n,edges):
    p=list(range(n))
    def root(x):
        while p[x]!=x:x=p[x]
        return x
    for a,b in edges:p[root(a)]=root(b)
    return len({root(x) for x in range(n)})

def obs(X,E):return tuple(X[a]*X[b] for a,b in E)
X=list(product((-1,1),repeat=12))
Q=[x for x in X if all(sum(x[i:i+4])==0 for i in (0,4,8)) and all(sum(x[i+k]*x[j+k] for k in range(4))==0 for i,j in combinations((0,4,8),2))]
assert len(Q)==48
Eblock=[(i,j) for i,j in combinations(range(12),2) if i//4==j//4]
Eall=list(combinations(range(12),2))
Echain=[(i,i+1) for i in range(11)]
Ebridge=Eblock+[(0,4),(4,8)]
q={}
for name,E in [('none',[]),('blocks',Eblock),('one_bridge',Eblock+[(0,4)]),('two_bridges',Ebridge),('chain',Echain),('all',Eall)]:
    a=Counter(obs(x,E) for x in X); b=Counter(obs(x,E) for x in Q); c=components(12,E)
    assert len(a)==2**(12-c) and set(a.values())=={2**c}
    q[name]={'components':c,'Q12_classes':len(a),'Q12_fibres':sorted(set(a.values())),'Q48_classes':len(b),'Q48_fibres':sorted(set(b.values()))}
    assert len(b)*next(iter(b.values()))==48 and len(set(b.values()))==1
    assert len({(obs(x,E),x[0]) for x in Q})==2*len(b)
assert len({(obs(x,Eblock),x[0],x[4],x[8]) for x in Q})==48
# signed permutation matrices, represented as signed column indices in each row
G=[tuple(s[i]*(p[i]+1) for i in range(3)) for p in permutations(range(3)) for s in product((-1,1),repeat=3)]
def mul(a,b):return tuple((1 if x>0 else -1)*b[abs(x)-1] for x in a)
def inv(a):return tuple(next((1 if x>0 else -1)*(i+1) for i,x in enumerate(a) if abs(x)==j) for j in range(1,4))
I=(1,2,3)
assert all(mul(a,inv(a))==I and mul(inv(a),a)==I for a in G)
D={(a,b):mul(inv(a),b) for a,b in product(G,repeat=2)}
assert all(mul(D[a,b],D[b,c])==D[a,c] for a,b,c in product(G,repeat=3))
group={}
for name,es in [('none',[]),('one_edge',[(0,1)]),('path',[(0,1),(1,2)]),('triangle',[(0,1),(1,2),(0,2)])]:
    h=Counter(tuple(D[x[i],x[j]] for i,j in es) for x in product(G,repeat=3)); c=components(3,es)
    assert len(h)==48**(3-c) and set(h.values())=={48**c}
    group[name]={'classes':len(h),'fibre':48**c,'hidden_bits':c*math.log2(48)}
# Peres 24 rays, same convention as XXII
rays=sorted({tuple(int(i==j) for i in range(4)) for j in range(4)}|{tuple(1 if k==i else s if k==j else 0 for k in range(4)) for i,j in combinations(range(4),2) for s in [-1,1]}|{(1,)+s for s in product([-1,1],repeat=3)})
E=[(i,j) for i,j in combinations(range(24),2) if sum(a*b for a,b in zip(rays[i],rays[j]))==0]; em={e:1<<i for i,e in enumerate(E)}
adj=[set() for _ in rays]
for i,j in E:adj[i].add(j);adj[j].add(i)
def cyclebasis(edges):
    a=[[] for _ in rays]
    for i,j in edges:a[i].append(j);a[j].append(i)
    seen=set(); tree=set(); paths={}
    for root in range(24):
        if root in seen:continue
        seen.add(root);paths[root]=0;todo=[root]
        for v in todo:
            for w in a[v]:
                if w not in seen:
                    e=tuple(sorted((v,w)));seen.add(w);tree.add(e);paths[w]=paths[v]^em[e];todo.append(w)
    return [paths[i]^paths[j]^em[i,j] for i,j in edges if (i,j) not in tree]
tri=[sum(em[e] for e in combinations(v,2)) for v in combinations(range(24),3) if all(e in em for e in combinations(v,2))]
assert rank(tri)==72 and rank(cyclebasis(E))==85
# Reduce modulo triangle space to a 13-dimensional cycle quotient.
p={}
for x in tri:
    while x:
        j=x.bit_length()-1
        if j in p:x^=p[j]
        else:p[j]=x;break
def reduce(x):
    for j in sorted(p,reverse=True):
        if x>>j&1:x^=p[j]
    return x
# Individual observers: induced radius-r neighbourhood with arbitrary closed paths.
local={}
for r in (0,1,2,3):
    hist=Counter(); sizes=Counter()
    for v in range(24):
        S={v}
        for _ in range(r):S|=set().union(*(adj[u] for u in S))
        sizes[len(S)]+=1
        hist[rank(map(reduce,cyclebasis([e for e in E if set(e)<=S])))]+=1
    local[r]={'rank_histogram':dict(sorted(hist.items())),'ball_sizes':dict(sorted(sizes.items()))}
# Coalition of centers sharing calibrated transports in radius-one balls, with gauge-invariant loop comparison.
# Covered graph consists of union of induced radius-one balls. No assumption of external absolute sign.
coal={}; first=None
for k in range(1,5):
    h=Counter(); witness=None
    for S in combinations(range(24),k):
        rr=rank(map(reduce,cyclebasis([e for e in E if any(set(e)<=({v}|adj[v]) for v in S)])))
        h[rr]+=1
        if rr==13 and witness is None:witness=S
    coal[k]={'rank_histogram':dict(sorted(h.items())),'full_witness':witness,'total':math.comb(24,k)}
    if witness is not None:first=k;break
# Independent complete census in C++, using projection of the triangle space
# onto the uncovered edges, rather than reducing a fundamental cycle basis.
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'coalitions'
    subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('coalitions.cpp')),'-o',str(exe)],check=True)
    output=subprocess.check_output([str(exe)],text=True)
Path(__file__).with_name('coalitions.log').write_text(output)
for line in output.splitlines():
    left,right=line.split(' witness'); parts=left.split(); k=int(parts[0])
    hist={int(a):int(b) for a,b in (x.split(':') for x in parts[1:])}
    witness=tuple(map(int,right.split())) or None
    assert sum(hist.values())==math.comb(24,k)
    if k in coal: assert hist==coal[k]['rank_histogram'] and witness==coal[k]['full_witness']
    coal[k]={'rank_histogram':hist,'full_witness':witness,'total':math.comb(24,k)}
    if witness is not None:
        first=k
        rr=rank(map(reduce,cyclebasis([e for e in E if any(set(e)<=({v}|adj[v]) for v in witness)])))
        assert rr==13
        break
assert first==7 and coal[7]['rank_histogram'][13]==312
assert all(13 not in coal[k]['rank_histogram'] for k in range(1,7))
assert local[1]['rank_histogram']=={0:24}
res={'Q12_Q48':q,'B3_three_frames':group,'Peres':{'vertices':24,'edges':len(E),'triangles':len(tri),'local':local,'coalitions':coal,'minimum_coalition':first,'total_coalitions_examined':sum(v['total'] for v in coal.values())}}
Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n')
print(json.dumps(res,sort_keys=True)); print('All checks passed.')
