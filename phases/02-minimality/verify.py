"""Exact small-sphere census. Python 3 standard library only.
Labels fixed; target is either multiset or labelled vector of integrated defects.
Distances restricted to edges. Not a census of intrinsic geodesic distance data.
"""
from collections import defaultdict, Counter
from itertools import combinations, product
from math import acos, pi, sqrt, degrees, isclose
from pathlib import Path
import json

# Angle = x*pi/3 + y*a + z*b, a=acos(t/2), b=acos(1/(2*t)).
# key = (number of incident long edges, whether opposite edge is long)
ANGLES={(0,0):(1,0,0),(2,1):(1,0,0),(0,1):(3,-2,0),
        (1,0):(0,1,0),(1,1):(0,0,1),(2,0):(3,0,-2)}
TET=list(combinations(range(4),3))
BIP=[(0,2,3),(0,3,4),(0,2,4),(1,2,3),(1,3,4),(1,2,4)]
OCT=list(product((0,1),(2,3),(4,5)))
SUB=[f for f in BIP if f!=(0,2,3)]+[(0,2,5),(0,3,5),(2,3,5)]

def edge(v,w):return tuple(sorted((v,w)))
def exact_sqrt2(c):
    x,y,z=c
    return (4*x+3*y,z)  # coefficient of pi/12 and b

def rad(c,t):
    x,y,z=c
    return x*pi/3+y*acos(t/2)+z*acos(1/(2*t))

def pair_count(counter):
    return (sum(counter.values())**2-sum(x*x for x in counter.values()))//2

def data(n,F,long):
    F=[tuple(sorted(f)) for f in F]
    E=sorted({e for f in F for e in combinations(f,2)})
    non=[e for e in combinations(range(n),2) if e not in E]
    l=lambda a,b:int(edge(a,b) in long)
    inc=tuple(sum(v in e for e in long) for v in range(n))
    shapes=tuple(sorted(sum(e in long for e in combinations(f,2)) for f in F))
    # At t=sqrt(2), every two-edge path is shorter than any >=3-edge path.
    # Every nonadjacent pair in these four graphs has a common neighbor.
    ds=tuple(min(l(a,w)+l(b,w) for w in range(n) if edge(a,w) in E and edge(b,w) in E) for a,b in non)
    coeff=[]
    for v in range(n):
        val=[6,0,0]
        for f in F:
            if v in f:
                p,q=[u for u in f if u!=v]
                val=[x-y for x,y in zip(val,ANGLES[l(v,p)+l(v,q),l(p,q)])]
        coeff.append(tuple(val))
    assert tuple(map(sum,zip(*coeff)))==(12,0,0)
    return (inc,shapes,ds),tuple(coeff),E,non

def independent(n,F,E,long,t):
    L=lambda v,w:t if edge(v,w) in long else 1.
    D=[[0. if i==j else L(i,j) if edge(i,j) in E else float('inf') for j in range(n)] for i in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):D[i][j]=min(D[i][j],D[i][k]+D[k][j])
    ang=[]
    for v in range(n):
        s=0.
        for f in F:
            if v in f:
                p,q=[u for u in f if u!=v];a,b,c=L(v,p),L(v,q),L(p,q)
                s+=acos((a*a+b*b-c*c)/(2*a*b))
        ang.append(2*pi-s)
    return D,ang

def census(name,n,F):
    E=sorted({e for f in F for e in combinations(sorted(f),2)})
    g=defaultdict(Counter);gl=defaultdict(Counter);coarse=defaultdict(set);coarse_labelled=defaultdict(set)
    examples=defaultdict(list);err=0.
    for bits in product((0,1),repeat=len(E)):
        long={e for e,b in zip(E,bits) if b}
        key,coeff,_,non=data(n,F,long)
        q=tuple(map(exact_sqrt2,coeff));uq=tuple(sorted(q))
        g[key][uq]+=1;gl[key][q]+=1;coarse[key[:2]].add(tuple(sorted(coeff)));coarse_labelled[key[:2]].add(coeff)
        examples[key].append((tuple(sorted(long)),q,coeff))
        D,K=independent(n,F,E,long,sqrt(2))
        for (i,j),k in zip(non,key[2]):assert isclose(D[i][j],2-k+k*sqrt(2),abs_tol=1e-12,rel_tol=0)
        err=max(err,*(abs(rad(c,sqrt(2))-a) for c,a in zip(coeff,K)))
    assert err<1e-12
    out={'name':name,'vertices':n,'edges':len(E),'faces':F,'degree_sequence':sorted(sum(v in e for e in E) for v in range(n)),
         'assignments':2**len(E),'signatures':len(g),'ambiguous_unlabelled':sum(len(c)>1 for c in g.values()),
         'pairs_unlabelled':sum(pair_count(c) for c in g.values()),'ambiguous_labelled':sum(len(c)>1 for c in gl.values()),
         'pairs_labelled':sum(pair_count(c) for c in gl.values()),
         'coarse_symbolic_signatures':len(coarse),'coarse_symbolic_ambiguous_unlabelled':sum(len(c)>1 for c in coarse.values()),
         'coarse_symbolic_ambiguous_labelled':sum(len(c)>1 for c in coarse_labelled.values()),
         'max_independent_angle_error_rad':err}
    for target,fn in [('unlabelled',lambda q:tuple(sorted(q))),('labelled',lambda q:q)]:
        candidates=[]
        for key,rows in examples.items():
            if len({fn(row[1]) for row in rows})<=1:continue
            for a,b in combinations(rows,2):
                if fn(a[1])!=fn(b[1]):candidates.append((len(a[0]),a,b,key))
        if candidates:
            size,A,B,key=min(candidates)
            out['minimum_long_edges_'+target]=size
            if (n==5 and target=='labelled') or (name=='subdivided_bipyramid' and target=='unlabelled'):
                out['witness_'+target]={'A':A[0],'B':B[0],'observer':key,'coeff_A':A[2],'coeff_B':B[2],
                  'deficits_degrees_A':[degrees(rad(c,sqrt(2))) for c in A[2]],'deficits_degrees_B':[degrees(rad(c,sqrt(2))) for c in B[2]]}
    return out

def check_family(n,F,A,B):
    keyA,cA,E,non=data(n,F,A);keyB,cB,_,_=data(n,F,B)
    assert keyA==keyB and all(k==0 for k in keyA[2]) # all nonadjacent distances 2 for 1<t<2
    for t in (1.001,1.01,1.1,sqrt(2),1.6,1.99):
        DA,KA=independent(n,F,E,A,t);DB,KB=independent(n,F,E,B,t)
        for v in range(n):assert all(isclose(x,y,abs_tol=1e-12,rel_tol=0) for x,y in zip(sorted(DA[v]),sorted(DB[v])))
        for expected,actual in [(cA,KA),(cB,KB)]:assert all(isclose(rad(x,t),y,abs_tol=1e-12,rel_tol=0) for x,y in zip(expected,actual))
    return {'A':sorted(A),'B':sorted(B),'observer':keyA,'coeff_A':cA,'coeff_B':cB}

if __name__=='__main__':
    rows=[census(name,n,F) for name,n,F in [('tetrahedron',4,TET),('bipyramid',5,BIP),('octahedron',6,OCT),('subdivided_bipyramid',6,SUB)]]
    assert [(r['assignments'],r['signatures'],r['ambiguous_unlabelled'],r['pairs_unlabelled']) for r in rows]==[(64,54,0,0),(512,370,0,0),(4096,2757,72,144),(4096,3328,266,440)]
    assert [r['ambiguous_labelled'] for r in rows]==[0,92,792,605]
    assert all(r['coarse_symbolic_ambiguous_unlabelled']==0 for r in rows[:2])
    assert rows[0]['coarse_symbolic_ambiguous_labelled']==0
    assert rows[-1]['minimum_long_edges_unlabelled']==2
    family=check_family(6,SUB,{(0,5),(3,4)},{(0,4),(3,5)})
    bip_family=check_family(5,BIP,{(0,3),(2,4)},{(0,2),(3,4)})
    assert sorted(bip_family['coeff_A'])==sorted(bip_family['coeff_B'])
    assert bip_family['coeff_A']!=bip_family['coeff_B']
    assert family['coeff_A']==((2,0,0),(1,2,0),(-1,2,0),(1,0,0),(4,-2,0),(5,-2,0))
    assert family['coeff_B']==((2,0,0),(3,0,0),(-3,4,0),(1,0,0),(4,-2,0),(5,-2,0))
    report={'scope':'all labelled binary edge assignments on the four simplicial sphere triangulations with 4-6 vertices, t=sqrt(2); symbolic coarse observer for all 1<t<2 at n=4,5','censuses':rows,'two_long_edge_family':family,'labelled_bipyramid_family':bip_family}
    Path(__file__).with_name('results.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
