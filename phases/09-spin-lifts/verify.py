"""Exact GF(2) census. Python standard library only."""
from itertools import combinations, permutations, product
from collections import Counter, deque
from pathlib import Path
import json

def rank(rows):
    b={}
    for x in rows:
        while x:
            i=x.bit_length()-1
            if i not in b: b[i]=x; break
            x^=b[i]
    return len(b)

def null_basis(rows,n):
    rows=list(rows); piv=[]; j=0
    for k in range(n):
        i=next((i for i in range(j,len(rows)) if rows[i]>>k&1),None)
        if i is None: continue
        rows[j],rows[i]=rows[i],rows[j]
        for i in range(len(rows)):
            if i!=j and rows[i]>>k&1: rows[i]^=rows[j]
        piv.append(k); j+=1
    return [(1<<f)|sum(1<<p for p,r in zip(piv,rows) if r>>f&1) for f in range(n) if f not in piv]

def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mul(q,r):
    a,b,c,d=q; w,x,y,z=r
    return (a*w-b*x-c*y-d*z,a*x+b*w+c*z-d*y,a*y-b*z+c*w+d*x,a*z+b*y-c*x+d*w)
def conj(q): return (q[0],-q[1],-q[2],-q[3])
def cycles(n,E,k):
    for c in combinations(range(n),k):
        for p in permutations(c[1:]):
            if p[0]>p[-1]: continue
            v=(c[0],)+p
            ed=[tuple(sorted((v[i],v[(i+1)%k]))) for i in range(k)]
            if all(e in E for e in ed): yield v, sum(1<<E[e] for e in ed)

def analyse(rays,edges):
    n=len(rays); E={e:i for i,e in enumerate(edges)}; m=len(E)
    adj=[[] for _ in rays]
    for i,j in edges: adj[i].append(j); adj[j].append(i)
    tree=set(); seen={0}; queue=deque([0])
    while queue:
        i=queue.popleft()
        for j in adj[i]:
            if j not in seen: seen.add(j);queue.append(j);tree.add(tuple(sorted((i,j))))
    assert len(seen)==n
    chords=[e for e in edges if e not in tree]; nc=len(chords); assert nc==m-n+1
    def compress(x): return sum(((x>>E[e])&1)<<i for i,e in enumerate(chords))
    ts=list(cycles(n,E,3)); ss=list(cycles(n,E,4)); tr=[compress(x) for _,x in ts]; sr=[compress(x) for _,x in ss]
    basis=null_basis(tr,nc); h=len(basis)
    assert h==nc-rank(tr)
    assert all((x&b).bit_count()%2==0 for x in tr for b in basis)
    # The square evaluation of each basis element, encoded as a bit vector.
    synd=[sum(((x&b).bit_count()%2)<<i for i,x in enumerate(sr)) for b in basis]
    assert rank(synd)==h
    selected_squares=[]; independent=[]
    for i,(v,x) in enumerate(ss):
        obs=sum(((x2&b).bit_count()%2)<<j for j,b in enumerate(basis) for x2 in [sr[i]])
        if rank(independent+[obs])>len(independent):
            independent.append(obs); selected_squares.append(list(v))
    assert len(selected_squares)==h
    chordless=sum(not any(tuple(sorted((v[i],v[(i+2)%4]))) in E for i in [0,1]) for v,_ in ss)
    hist=Counter(); best=None; masks=[0]; states=[0]
    for b,s in zip(basis,synd):
        masks+= [x^b for x in masks]; states += [x^s for x in states]
    for mask,s in zip(masks,states):
        w=s.bit_count(); hist[w]+=1
        if w and (best is None or w<best[0]):best=(w,mask,s)
    assert len(set(states))==2**h and hist[0]==1
    neg=[list(chords[i]) for i in range(nc) if best[1]>>i&1] if best else []
    frustrated=[list(v) for i,(v,x) in enumerate(ss) if best and best[2]>>i&1]
    # Each edge relative quaternion is pure; products telescope up to positive normalization.
    for i,j in edges: assert mul(rays[i],conj(rays[j]))[0]==0
    for v,_ in ts+ss:
        q=(1,0,0,0)
        for i,j in zip(v,v[1:]+v[:1]): q=mul(q,mul(rays[i],conj(rays[j])))
        assert q[0]>0 and q[1:]==(0,0,0)
    return dict(vertices=n,edges=m,triangles=len(ts),squares=len(ss),cycle_rank=nc,triangle_rank=rank(tr),triangle_square_rank=rank(tr+sr),hidden_bits=h,classes=2**h,negative_square_histogram=dict(sorted(hist.items())),min_negative_squares=best[0] if best else 0,witness_negative_edges=neg,witness_negative_squares=frustrated,rays=rays, independent_squares=selected_squares, chordless_squares=chordless)

rays=sorted({tuple(int(i==j) for i in range(4)) for j in range(4)}|{tuple(1 if k==i else s if k==j else 0 for k in range(4)) for i,j in combinations(range(4),2) for s in [-1,1]}|{(1,)+s for s in product([-1,1],repeat=3)})
edges=[(i,j) for i,j in combinations(range(24),2) if dot(rays[i],rays[j])==0]
r=analyse(rays,edges)
assert (r['edges'],r['triangles'],r['squares'],r['cycle_rank'],r['triangle_rank'],r['hidden_bits'])==(108,96,504,85,72,13)
# Control: square uses alternating orthogonal quaternions; nonedges may coincide.
c=analyse([(1,0,0,0),(0,1,0,0),(1,0,0,0),(0,1,0,0)],[(0,1),(0,3),(1,2),(2,3)])
assert c['hidden_bits']==1 and c['negative_square_histogram']=={0:1,1:1}
# Complete K4 has no residual after triangles; direct rank control.
k4=analyse([tuple(int(i==j) for i in range(4)) for j in range(4)],list(combinations(range(4),2)))
assert k4['hidden_bits']==0
# KS parity witness: solve incidence over GF(2) and find an odd selection of bases.
E=set(edges); bases=[v for v in combinations(range(24),4) if all(e in E for e in combinations(v,2))]
assert len(bases)==24
inc=[sum(1<<j for j,b in enumerate(bases) if i in b) for i in range(24)]
nb=null_basis(inc,len(bases)); masks=[0]
for b in nb:masks += [x^b for x in masks]
odd=[x for x in masks if x.bit_count()%2]; witness=min(odd,key=lambda x:(x.bit_count(),x))
selected=[b for j,b in enumerate(bases) if witness>>j&1]
counts=Counter(i for b in selected for i in b)
assert len(selected)%2==1 and all(v%2==0 for v in counts.values())
r['KS_parity']={'bases':len(bases),'odd_parity_subsets':len(odd),'minimum_bases':len(selected),'rays_in_witness':len(counts),'witness_bases':selected}
# Independent exact Taylor calculation for signed maximum determinant.
# Sigma=I+rho*A+rho^2*B+..., B=nonedge part of A^2.
from fractions import Fraction
def taylor4(negative):
    neg={tuple(e) for e in negative}; A=[[0]*24 for _ in range(24)]
    for i,j in edges:A[i][j]=A[j][i]=-1 if (i,j) in neg else 1
    A2=[[sum(A[i][k]*A[k][j] for k in range(24)) for j in range(24)] for i in range(24)]
    t2=sum(A2[i][i] for i in range(24)); t3=sum(A2[i][j]*A[j][i] for i in range(24) for j in range(24)); t4=sum(x*x for row in A2 for x in row)
    b2=sum(A2[i][j]**2 for i in range(24) for j in range(24) if i!=j and not A[i][j])
    return [-t2//2, Fraction(t3,3), Fraction(b2,2)-Fraction(t4,4)]
f0=taylor4([]); f1=taylor4(r['witness_negative_edges'])
assert f0[:2]==f1[:2] and f0[2]-f1[2]==4*r['min_negative_squares']
r['scalar_F_coefficients_orders_2_3_4']={'flat':[str(x) for x in f0], 'twisted':[str(x) for x in f1]}
res={'peres24':r,'square_control':c,'K4_hidden_bits':0}
Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n')
print(json.dumps({k:v for k,v in r.items() if k not in ['rays','witness_negative_squares','KS_parity']},sort_keys=True)); print('KS parity witness:',r['KS_parity']); print('All checks passed.')
