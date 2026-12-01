"""Phase XXI. Integer/rational series and independent numerical polygon LP.
Requires numpy, scipy. Run python3 -I verify.py. No network or external data.
"""
from itertools import product, permutations, combinations
from fractions import Fraction as Q
from collections import defaultdict, Counter, deque
from pathlib import Path
import json, math, random
import numpy as np
from scipy.optimize import linprog
checks=Counter()
def ck(b, kind='exact'):
    assert b,kind
    checks[kind]+=1
I=np.eye(3,dtype=np.int64)
def eq(a,b):return np.array_equal(a,b)
def tr(a):return int(np.trace(a))
def half(v):
    v=np.array(v,dtype=np.int64); n=int(v@v); a=2*np.outer(v,v)
    ck(np.all(a%n==0)); return a//n-I
axes=[(1,0,0),(0,1,0),(0,0,1)]+[tuple(1 if k==i else s if k==j else 0 for k in range(3)) for i,j in combinations(range(3),2) for s in (-1,1)]
rots=[half(v) for v in axes]
for R in rots:ck(eq(R@R,I) and tr(R)==-1 and int(R[0]@np.cross(R[1],R[2]))==1)

def graph_matrix(n,E,R):
    d=R[0].shape[0] if R else 3
    A=np.zeros((n*d,n*d),dtype=object); M=np.eye(n*d,dtype=bool); D=np.zeros(n,dtype=int)
    for (i,j),r in zip(E,R):
        a=slice(i*d,(i+1)*d);b=slice(j*d,(j+1)*d)
        A[a,b]=r;A[b,a]=r.T;M[a,b]=M[b,a]=True;D[i]+=1;D[j]+=1
    for i in range(n):M[i*d:(i+1)*d,i*d:(i+1)*d]=True
    return A,M,np.diag(np.repeat(D,d)).astype(object),d

def series(n,E,R,k):
    A,mask,D,d=graph_matrix(n,E,R); J=np.eye(n*d,dtype=object); zero=np.zeros_like(A)
    S=[J,A]; K=[J,-A]
    for j in range(2,k+1):
        V=sum((S[i]@K[j-i] for i in range(1,j)),zero.copy())
        X=-V.copy();X[mask]=0;S.append(X);K.append(-X-V)
    F=[Q(0)]+[Q(sum(i*tr(S[i]@K[j-i]) for i in range(1,j+1)),j) for j in range(1,k+1)]
    B=[J]+[(-A if j%2 else D) for j in range(1,k+1)]
    T=[J]
    for j in range(1,k+1):T.append(-sum((B[i]@T[j-i] for i in range(1,j+1)),zero.copy()))
    Z=[Q(0)]+[-Q(sum(i*tr(B[i]@T[j-i]) for i in range(1,j+1)),j) for j in range(1,k+1)]
    return F,Z

def paths(n,E,R):
    # Independent shortest path enumeration with deleted edge, not the NB recurrence.
    adj=[[] for _ in range(n)];d=R[0].shape[0] if R else 3
    for (i,j),r in zip(E,R):adj[i].append((j,r));adj[j].append((i,r.T))
    rec=[]
    for i,j in E:
        q=deque([(i,(i,),np.eye(d,dtype=object))]);length=None; total=np.zeros((d,d),dtype=object)
        while q:
            v,p,M=q.popleft()
            if length is not None and len(p)>length:break
            if v==j:length=len(p);total+=M;continue
            for u,r in adj[v]:
                if u in p or {v,u}=={i,j}:continue
                q.append((u,p+(u,),M@r))
        rec.append((length,total))
    g=min((l for l,_ in rec if l is not None),default=None)
    coeff=sum(int(np.sum(M*M)) for l,M in rec if l==g and g is not None)
    return g,coeff

def test(n,E,R,k=None):
    g,c=paths(n,E,R); k=k or (2*g-2 if g else 6)
    F,Z=series(n,E,R,k); delta=[a-b for a,b in zip(F,Z)]
    if g is None:ck(not any(delta))
    else:ck(not any(delta[:2*g-2]));ck(delta[2*g-2]==-c)
    return dict(g=g,coefficient=-c,F=[str(v) for v in F],Z=[str(v) for v in Z])

# 1. Exhaustive finite subset of SO(3) half turns, no floating point in closure.
counts=Counter();groups=defaultdict(set);nflat=0
for a,b,c in product(range(9),repeat=3):
    A,B,C=[rots[i] for i in (a,b,c)];H=A@B@C
    ts=(tr(A@B),tr(B@C),tr(C@A));h=tr(H);flat=eq(H,I)
    # Orthogonal axes iff pairwise dot=0, independent test via integer axes.
    ortho=all(sum(x*y for x,y in zip(axes[i],axes[j]))==0 for i,j in [(a,b),(b,c),(c,a)])
    ck(flat==ortho);ck((h==3)==flat);nflat+=int(flat);counts[h]+=1;groups[ts].add(h)
ambig={str(k):sorted(v) for k,v in sorted(groups.items()) if len(v)>1}
a,b,c,d=[half(v) for v in [(1,1,0),(1,0,1),(0,1,1),(0,1,-1)]]
ck((tr(a@b),tr(b@c),tr(c@a))==(0,0,0));ck((tr(a@b),tr(b@d),tr(d@a))==(0,0,0));ck(tr(a@b@c)==1 and tr(a@b@d)==-1)
# 2. Maximum pairwise relative rank-two half-turns. Enumerate intersecting families of 2-subsets by backtracking.
cliques=[]
for dim in range(2,11):
    pairs=list(combinations(range(dim),2));best=[0];nodes=[0]
    def expand(chosen,remaining):
        nodes[0]+=1;best[0]=max(best[0],len(chosen))
        if len(chosen)+len(remaining)<=best[0]:return
        for k,e in enumerate(remaining):
            expand(chosen+[e],[f for f in remaining[k+1:] if set(e)&set(f)])
    expand([],pairs)
    expected=2 if dim==2 else 4 if dim==3 else dim
    ck(best[0]+1==expected);cliques.append(dict(d=dim,max_frames=best[0]+1,search_nodes=nodes[0]))
# 3. Cycle feasibility independent LP: circulant PSD completion equivalent to weights on roots of unity.
maxerr=0.;lpcount=0
for n in range(3,25):
    roots=np.exp(2j*np.pi*np.arange(n)/n)
    for j in range(21):
        theta=math.pi*j/20;target=np.exp(1j*theta/n)
        Aeq=np.array([[1.]*n+[0.],list(roots.real)+[-target.real],list(roots.imag)+[-target.imag]])
        sol=linprog([0.]*n+[-1.],A_eq=Aeq,b_eq=[1.,0.,0.],bounds=[(0,None)]*(n+1),method='highs')
        ck(sol.success,'numerical');want=math.cos(math.pi/n)/math.cos((math.pi-theta)/n);err=abs(sol.x[-1]-want)
        maxerr=max(maxerr,err);ck(err<2e-8,'numerical');lpcount+=1
        # Explicit PSD completion at the boundary, in a distributed gauge.
        ids=np.arange(n); V=roots[None,:]**ids[:,None]
        C=(V.conj()*sol.x[:n])@V.T
        ck(np.max(np.abs(np.diag(C)-1))<2e-8,'numerical')
        ck(np.max(np.abs(C[ids,(ids+1)%n]-sol.x[-1]*target))<2e-8,'numerical')
        ck(np.linalg.eigvalsh(C)[0]>-2e-8,'numerical')
# 4. Generalized phase XX expansion, exact rational series.
tri=[(0,1),(1,2),(2,0)];square=[(0,1),(1,2),(2,3),(3,0)]
examples={}
for name,E,R in [('flat_triangle',tri,rots[:3]),('same_axis_triangle',tri,[rots[0]]*3),('pair_trace_A',tri,[a,b,c]),('pair_trace_B',tri,[a,b,d]),('ordered_square',square,[a,a,b,b]),('alternating_square',square,[a,b,a,b])]:
    H=np.eye(3,dtype=np.int64)
    for r in R:H=H@r
    record=test(len(E),E,R,8);record['trace_H']=tr(H);examples[name]=record
ck(examples['ordered_square']['trace_H']==3);ck(examples['alternating_square']['trace_H']==0)
# Direct matrix-valued nonbacktracking traces, independent of trial precision.
def nb(E,R,k):
    arcs=E+[(j,i) for i,j in E]; transports=R+[r.T for r in R];d=R[0].shape[0]
    H=np.zeros((len(arcs)*d,len(arcs)*d),dtype=object)
    for i,(u,v) in enumerate(arcs):
        for j,(w,z) in enumerate(arcs):
            if v==w and u!=z:H[i*d:(i+1)*d,j*d:(j+1)*d]=transports[j]
    P=np.eye(len(H),dtype=object);out=[Q(0)]
    for t in range(1,k+1):
        P=P@H;out.append(Q(tr(P),t))
    return out
for E,R in [(tri,[a,b,c]),(tri,[a,b,d]),(square,[a,a,b,b]),(square,[a,b,a,b])]:
    _,Z=series(len(E),E,R,8); logz=nb(E,R,8)
    for k in range(1,9):ck(Z[k]==logz[k]-(Q(3*len(E),k//2) if k%2==0 else 0))
# For a triangle full covariance is fixed. Independent determinant polynomial via sympy not necessary:
# check cubic coefficient equals 2 tr holonomy for every discrete triple by closed-walk count.
for A,B,C in product(rots,repeat=3):
    M,_,_,_=graph_matrix(3,tri,[A,B,C]);ck(tr(M@M@M)==6*tr(A@B@C))
# Random graphs with matrix transports, exact block series; seeded before inspecting outcomes.
rng=random.Random(2101);cases=0;girths=Counter()
for n in range(3,7):
    for _ in range(20):
        E=[e for e in combinations(range(n),2) if rng.random()<.48];R=[rng.choice(rots) for e in E]
        res=test(n,E,R);cases+=1;girths[str(res['g'])]+=1
# A truly noncommuting loop control: a,b have pair product trace zero.
ck(not eq(a@b,b@a));ck(eq(a@a@b@b,I));ck(not eq(a@b@a@b,I))
# Gauge changes preserve all F,Z coefficients and cycle holonomy trace; edge angle is not gauge invariant.
E=[(0,1),(1,2),(2,0),(2,3),(3,0)];R=[a,b,c,d,a];G=[rots[1],I,rots[4],rots[8]]
new=[G[i]@r@G[j].T for (i,j),r in zip(E,R)]
ck(series(4,E,R,6)==series(4,E,new,6));ck(paths(4,E,R)[1]==paths(4,E,new)[1]);ck(any(tr(x)!=tr(y) for x,y in zip(R,new)))
# Embed old signed-zeta pair into SO3 (reducible); determinant and logdet split into 2 signed + unsigned.
E=[(0,1),(0,2),(0,5),(1,2),(1,3),(1,4),(2,5),(3,4),(3,5),(4,5)]
s1=[1,1,1,-1,1,1,-1,1,-1,-1];s2=[1,1,1,-1,1,1,1,-1,-1,1]
X=test(6,E,[np.diag([s,s,1]) for s in s1],6);Y=test(6,E,[np.diag([s,s,1]) for s in s2],6)
# Entire scalar zeta equality follows from the first 20 traces of a 20x20 matrix;
# the SO3 lift splits into two signed copies and one unsigned copy.
ck(nb(E,[np.array([[s]]) for s in s1],20)==nb(E,[np.array([[s]]) for s in s2],20))
ck(X['Z']==Y['Z']);diff=[Q(x)-Q(y) for x,y in zip(X['F'],Y['F'])];ck(diff==[Q(0)]*4+[Q(-16),Q(0),Q(-80)])
res={'halfturn_axes':axes,'triples':729,'flat':nflat,'holonomy_trace_counts':dict(sorted(counts.items())),'pair_trace_signature_count':len(groups),'ambiguous_pair_trace_signatures':ambig,'complete_graph':cliques,'cycle_lp_cases':lpcount,'cycle_lp_max_error':maxerr,'examples':examples,'random_graph_cases':cases,'random_graph_girths':dict(girths),'lifted_XX_difference':[str(x) for x in diff],'checks':dict(checks),'total_checks':sum(checks.values())}
Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
