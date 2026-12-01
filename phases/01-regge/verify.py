"""Finite octahedral Regge-metric ambiguity; standard library only.
This tests all binary edge assignments on a fixed triangulation, not all metrics.
"""
from itertools import combinations, product
from collections import Counter, defaultdict
from math import acos, pi, sqrt, degrees, isclose
import json
from pathlib import Path

V=tuple(range(6))
OPP=((0,1),(2,3),(4,5))
EDGES=tuple(e for e in combinations(V,2) if e not in OPP)
FACES=tuple(product(*OPP))
A={(0,5),(1,3),(2,5),(3,4)}
B={(0,5),(1,3),(2,4),(3,5)}
# At t=sqrt(2), angle expressed as x*pi/12 + y*alpha,
# alpha=acos(1/(2sqrt(2))). Key=(number of incident long edges, opposite long).
ANGLE={(0,0):(4,0),(2,1):(4,0),(0,1):(6,0),(1,0):(3,0),(1,1):(0,1),(2,0):(12,-2)}
ALPHA=acos(1/(2*sqrt(2)))

def edge(v,w):return tuple(sorted((v,w)))
def observe(long):
    incident=tuple(sum(v in e for e in long) for v in V)
    face_hist=tuple(sorted(sum(e in long for e in combinations(f,2)) for f in FACES))
    # Opposite vertices have four common neighbors. At t=sqrt(2), a path of
    # two edges is shorter than any >=3-edge path. The exact distance is
    # (2-k)+k*sqrt(2), where k is the min number of long edges on a 2-edge path.
    opposite=tuple(min(int(edge(v,w) in long)+int(edge(u,w) in long) for w in V if w not in (v,u)) for v,u in OPP)
    return incident,face_hist,opposite

def deficits_exact(long):
    out=[]
    for v in V:
        x,y=24,0
        for f in FACES:
            if v not in f:continue
            p,q=[u for u in f if u!=v]
            c=ANGLE[(int(edge(v,p) in long)+int(edge(v,q) in long),int(edge(p,q) in long))]
            x-=c[0];y-=c[1]
        out.append((x,y))
    return tuple(out)

def direct(long,t):
    L=lambda v,w: t if edge(v,w) in long else 1.
    angles=[]
    for v in V:
        s=0.
        for f in FACES:
            if v not in f:continue
            p,q=[u for u in f if u!=v]
            a,b,c=L(v,p),L(v,q),L(p,q)
            s+=acos((a*a+b*b-c*c)/(2*a*b))
        angles.append(2*pi-s)
    dist=[[0. if i==j else L(i,j) if edge(i,j) in EDGES else float('inf') for j in V] for i in V]
    for k in V:
        for i in V:
            for j in V:dist[i][j]=min(dist[i][j],dist[i][k]+dist[k][j])
    return angles,dist

def close_list(a,b,abs_tol=1e-12):
    return len(a)==len(b) and all(isclose(x,y,rel_tol=0,abs_tol=abs_tol) for x,y in zip(a,b))

def main():
    groups=defaultdict(Counter)
    maxerr=0.
    for bits in product((0,1),repeat=len(EDGES)):
        long={e for e,b in zip(EDGES,bits) if b}
        key=observe(long); d=deficits_exact(long)
        assert tuple(map(sum,zip(*d)))==(48,0) # 4*pi exactly
        numeric,dist=direct(long,sqrt(2))
        err=max(abs(x*pi/12+y*ALPHA-a) for (x,y),a in zip(d,numeric))
        maxerr=max(maxerr,err);assert err<1e-12
        for (i,j),k in zip(OPP,key[2]):assert isclose(dist[i][j],2-k+k*sqrt(2),abs_tol=1e-12)
        groups[key][tuple(sorted(d))]+=1
    ka,kb=observe(A),observe(B);assert ka==kb
    da,db=deficits_exact(A),deficits_exact(B);assert sorted(da)!=sorted(db)
    assert da==((11,-1),(11,-1),(13,-1),(0,2),(13,-1),(0,2))
    assert db==((11,-1),(11,-1),(8,0),(5,1),(8,0),(5,1))
    max_family_error=0.
    for t in (1.001,1.01,1.1,1.2,sqrt(2),1.6,1.8,1.99):
        a,b=acos(t/2),acos(1/(2*t))
        a_expected=[2*pi/3+a-b]*2+[4*pi/3-a-b,2*b]*2
        b_expected=[2*pi/3+a-b]*2+[2*pi/3,2*pi/3+b-a]*2
        va,ma=direct(A,t);vb,mb=direct(B,t)
        assert close_list(va,a_expected) and close_list(vb,b_expected)
        for i in V:assert close_list(sorted(ma[i]),sorted(mb[i]))
        assert 2*pi/3-a-b>0
        assert min(abs(x-2*pi/3) for x in va)>1e-10
        max_family_error=max(max_family_error,*(abs(x-y) for x,y in zip(va,a_expected)),*(abs(x-y) for x,y in zip(vb,b_expected)))
    # Every signature is (labelled incident long-edge counts, global face-type multiset,
    # labelled opposite graph distances). Curvature signatures are UNLABELLED.
    ambiguous=[counts for counts in groups.values() if len(counts)>1]
    cross_pairs=sum((sum(c.values())**2-sum(n*n for n in c.values()))//2 for c in ambiguous)
    va,ma=direct(A,sqrt(2));vb,mb=direct(B,sqrt(2))
    report={'scope':'all 4096 labelled binary assignments on octahedral sphere at t=sqrt(2); not a census of all triangulations',
      'assignments':2**len(EDGES),'observer_signatures':len(groups),'ambiguous_signatures':len(ambiguous),'labelled_pairs_same_observer_different_unlabelled_curvature':cross_pairs,
      'long_edges_A':sorted(A),'long_edges_B':sorted(B),'common_observer':ka,'deficits_exact_pi_over_12_and_alpha_A':da,'deficits_exact_pi_over_12_and_alpha_B':db,
      'deficits_degrees_A':[degrees(x) for x in va],'deficits_degrees_B':[degrees(x) for x in vb],
      'total_curvature_A':sum(va),'total_curvature_B':sum(vb),'distance_multisets_by_vertex_A':[sorted(row) for row in ma],
      'distance_multisets_by_vertex_B':[sorted(row) for row in mb], 'max_independent_angle_error_rad':maxerr,'family_test_values':8,'max_family_formula_error_rad':max_family_error}
    Path(__file__).with_name('results.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if not k.startswith('distance_multisets')},indent=2))
if __name__=='__main__':main()
