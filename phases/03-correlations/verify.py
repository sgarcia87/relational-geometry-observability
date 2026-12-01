"""Phase XVII. Standard library only. Exact modular rank lower bound + analytic upper bound.
Run python -I verify.py. No spatial coordinates are used to construct edge correlations.
"""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction as F
from math import cos, sin, pi, sqrt, exp, log
from pathlib import Path
import json

checks = Counter()
def check(test, name):
    if not test: raise AssertionError(name)
    checks[name] += 1

def rank_mod(rows,p=101):
    a=[list(map(lambda x:x%p,r)) for r in rows]; k=0
    for j in range(len(a[0])):
        i=next((i for i in range(k,len(a)) if a[i][j]),None)
        if i is None: continue
        a[i],a[k]=a[k],a[i]
        v=pow(a[k][j],-1,p); a[k]=[(x*v)%p for x in a[k]]
        for i in range(k+1,len(a)):
            if a[i][j]:
                f=a[i][j]; a[i]=[(x-f*y)%p for x,y in zip(a[i],a[k])]
        k+=1
        if k==len(a): break
    return k

def cubic_graphs(n):
    """All labelled simple cubic graphs, by choosing the remaining neighbours of least vertex."""
    def go(i,deg,edges):
        if i==n:
            if all(x==0 for x in deg): yield tuple(edges)
            return
        k=deg[i]
        avail=[j for j in range(i+1,n) if deg[j]>0]
        if not 0<=k<=len(avail): return
        for N in combinations(avail,k):
            d=list(deg); d[i]=0
            for j in N: d[j]-=1
            if any(d[j]>n-i-2 for j in range(i+1,n)): continue
            yield from go(i+1,d,edges+[(i,j) for j in N])
    yield from go(0,[3]*n,[])

def graph_info(n,edges):
    adj=[[] for _ in range(n)]
    for i,j in edges: adj[i].append(j); adj[j].append(i)
    seen={}; ncomp=bcomp=0
    for v in range(n):
        if v in seen: continue
        ncomp+=1; seen[v]=1; stack=[v]; bip=True
        while stack:
            x=stack.pop()
            for y in adj[x]:
                if y in seen:
                    if seen[x]==seen[y]: bip=False
                else: seen[y]=-seen[x];stack.append(y)
        bcomp+=bip
    return ncomp,bcomp

def incidence(n,edges): return [[int(i in e) for i in range(n)] for e in edges]

def cov8(edges): # C*8: diagonal 8, intersecting edges 5, disjoint edges 2
    return [[2+3*len(set(e)&set(f)) for f in edges] for e in edges]

def census(n):
    by=Counter(); seen=set()
    for edges in cubic_graphs(n):
        check(edges not in seen,'cubic_no_duplicates');seen.add(edges)
        check(len(edges)==3*n//2 and all(sum(v in e for e in edges)==3 for v in range(n)),'cubic_degree')
        nc,bc=graph_info(n,edges)
        X=incidence(n,edges); D=[[x-y for x,y in zip(row,X[0])] for row in X[1:]]
        # mod-p rank is a lower bound over Q, analytic bipartite-component constraints give the upper bound.
        r=rank_mod(D); expected=n-bc-1
        check(r==expected,'incidence_affine_rank_exact')
        C=cov8(edges); m=len(edges)
        check(all(Counter(row)=={8:1,5:4,2:m-5} for row in C),'row_histogram')
        # trace ratio computed directly from centered Gram, with exact integer numerator
        # All rows sum to 8 +20 +2*(m-5) =2m+18.
        S=2*m+18; Z=[[m*x-S for x in row] for row in C]
        tr=sum(Z[i][i] for i in range(m)); sq=sum(x*x for row in Z for x in row)
        expected_pr=F(tr*tr,sq)
        by[(nc,bc,r,str(expected_pr))]+=1
    return {'n':n,'assignments':len(seen),'classes_of_counts':[{'components':nc,'bipartite_components':bc,'dimension':d,'participation_ratio':pr,'labelled_graphs':v} for (nc,bc,d,pr),v in sorted(by.items())]}

def gram_from_vars(edges):
    # X_e = R/2 + sqrt(3/8)*(Z_u+Z_v), all R,Z independent Rademacher variables.
    # Store coefficients of R and Z_u+Z_v separately, i.e. (R,S), so joint laws exact.
    n=max(max(e) for e in edges)+1
    pairlaws={}; laws={}; C=[[F(0) for _ in edges] for _ in edges]; cross=[[0 for _ in edges] for _ in edges]
    for bits in product((-1,1),repeat=n+1):
        R=bits[0]; S=[bits[u+1]+bits[v+1] for u,v in edges]
        for i,s in enumerate(S):
            laws.setdefault(i,Counter())[(R,s)]+=1
            for j,t in enumerate(S):
                C[i][j]+=F(1,4)+F(3,8)*s*t
                cross[i][j]+=R*(s+t)
                if i<j:pairlaws.setdefault((i,j),Counter())[((R,s),(R,t))]+=1
    check(all(x==0 for row in cross for x in row),'cross_terms_exactly_zero')
    den=2**(n+1); C=[[v/den for v in row] for row in C]
    check(C==[[F(v,8) for v in row] for row in cov8(edges)],'classical_covariance')
    check(len({tuple(sorted(x.items())) for x in laws.values()})==1,'one_variable_laws')
    by_overlap={}
    for (i,j),law in pairlaws.items():
        typ=len(set(edges[i])&set(edges[j])); sig=tuple(sorted(law.items()))
        if typ not in by_overlap: by_overlap[typ]=sig
        check(by_overlap[typ]==sig,'pair_joint_law')
    return by_overlap

def examples():
    A=tuple((i,j) for i in range(3) for j in range(3,6))
    B=((0,1),(0,2),(1,2),(3,4),(3,5),(4,5),(0,3),(1,4),(2,5))
    a=gram_from_vars(A);b=gram_from_vars(B);check(a==b,'same_classical_joint_laws_by_type')
    ret={}
    for name,e,ev in [('K33',A,[F(9,8)]*4),('prism',B,[F(3,2),F(9,8),F(9,8),F(3,8),F(3,8)])]:
        C=cov8(e);m=len(e); X=incidence(6,e);D=[[x-y for x,y in zip(row,X[0])] for row in X[1:]]
        check(rank_mod(D)==len(ev),'witness_rank')
        mean=F(sum(sum(row) for row in C)-8*m,8*m*(m-1));check(mean==F(7,16),'witness_mean')
        # Exact characteristic spectra via power sums through all m eigenvalues (including zeros).
        Z=[[F(x,8)-F(1,2) for x in row] for row in C]
        P=[[F(i==j) for j in range(m)] for i in range(m)]
        for k in range(1,m+1):
            P=[[sum(P[i][l]*Z[l][j] for l in range(m)) for j in range(m)] for i in range(m)]
            check(sum(P[i][i] for i in range(m))==sum(v**k for v in ev),'exact_centered_spectrum')
        ret[name]={'edges':e,'C_times_8':C,'dimension':len(ev),'positive_centered_eigenvalues':[str(v) for v in ev], 'mean':str(mean),'effective_dimension':str(sum(ev)**2/sum(v*v for v in ev))}
        # exact transposition generator on all offdiag entries, preserves uniform row sums.
        L=[[0]*m for _ in range(m)]
        for i,j in combinations(range(m),2):
            p=list(range(m));p[i],p[j]=p[j],p[i]
            for k in range(m):
                for l in range(m):L[k][l]+=C[p[k]][p[l]]-C[k][l]
        for i in range(m):
            for j in range(m):
                eq=F(8) if i==j else 8*mean
                check(F(L[i][j],2*(m-1))==eq-C[i][j],'permutation_generator')
        # eta mixing (eta=1-exp(-time) for the normalized continuous generator).
        vals=[]
        for eta in [F(0),F(1,100),F(1,10),F(1,2),F(1)]:
            lam=[(1-eta)*x+eta*F(9,16) for x in ev+[F(0)]*(m-1-len(ev))]
            eff=sum(lam)**2/sum(x*x for x in lam)
            check(eff==8/(1+(1-eta)**2),'mixing_effective_rank')
            vals.append({'eta':str(eta),'dimension':sum(x>0 for x in lam),'effective_dimension':float(eff),'eigenvalues':[str(x) for x in lam]})
        ret[name]['mixing']=vals
    return ret

def local_consistency():
    # four cyclic adjacent correlations a, opposite b; exact examples and rational grid.
    count=0
    for i in range(1,20):
        for j in range(20):
            a,b=F(i,20),F(j,20)
            # principal triples: det = (1-b)*(1+b-2*a*a).
            local=(1+b-2*a*a)>=0
            global_psd=(1-2*a+b)>=0
            if local and not global_psd:
                count+=1
                check((1-b)<=4*(1-a),'triangle_inequality')
    a,b=F(4,5),F(1,2)
    C=[[F(1) if i==j else b if (i-j)%4==2 else a for j in range(4)] for i in range(4)]
    check((1-b)*(1+b-2*a*a)==F(11,100),'triple_determinant')
    check(1-2*a+b==F(-1,10),'negative_centered_eigenvalue')
    return {'C':[[str(x) for x in row] for row in C],'triple_determinant':'11/100','C_eigenvalues':['31/10','1/2','1/2','-1/10'],'B_negative_eigenvalue':'-1/10','rational_grid_locally_PSD_globally_invalid':count,'grid_size':380}

def circle_and_simplex():
    # 9 distinct points on circle with shared reference amplitude vs equicorrelation.
    n=9; rho=7/16; alpha=(1+(n-1)*rho)/n
    pts=[(sqrt(alpha),sqrt(1-alpha)*cos(2*pi*k/n),sqrt(1-alpha)*sin(2*pi*k/n)) for k in range(n)]
    C=[[sum(x*y for x,y in zip(a,b)) for b in pts] for a in pts]
    mu=sum(C[i][j] for i in range(n) for j in range(n) if i!=j)/(n*(n-1))
    check(abs(mu-rho)<1e-14 and min(map(min,C))>0,'circle_same_mean_positive')
    # Three rings of three unit vectors, each ring is an equilateral triangle.
    # The ring centres lie at z=-1/2,0,1/2; each is rotated by pi/9 relative to the preceding.
    v=[(sqrt(1-z*z)*cos(2*pi*k/3+j*pi/9),sqrt(1-z*z)*sin(2*pi*k/3+j*pi/9),z) for j,z in enumerate([-.5,0,.5]) for k in range(3)]
    p=[(sqrt(alpha),*(sqrt(1-alpha)*x for x in u)) for u in v]
    C3=[[sum(x*y for x,y in zip(a,b)) for b in p] for a in p]
    mu3=sum(C3[i][j] for i in range(n) for j in range(n) if i!=j)/(n*(n-1))
    check(abs(mu3-rho)<1e-14 and min(map(min,C3))>0,'three_dimensional_same_mean_positive')
    check(all(abs(sum(u[k] for u in v))<1e-14 for k in range(3)),'three_dimensional_centered')
    return {'n':n,'mean':rho,'circle_dimension':2,'three_dimensional_dimension':3,'equicorrelation_dimension':8,'circle_min_correlation':min(map(min,C)),'circle_mean_numeric':mu,'three_dimensional_min_correlation':min(map(min,C3)),'three_dimensional_mean_numeric':mu3}


def cycle_graph(lengths):
    edges=[]; start=0
    for s in lengths:
        edges.extend(tuple(sorted((start+i,start+(i+1)%s))) for i in range(s)); start+=s
    return tuple(sorted(edges))

def deck(edges,k):
    # The strong-correlation graph on edge variables is a disjoint union of cycles.
    # An induced subgraph of it is fully described up to isomorphism by the
    # multiset of sizes and types (path or cycle) of its connected components.
    m=len(edges); adj=[0]*m
    for i,j in combinations(range(m),2):
        if set(edges[i])&set(edges[j]): adj[i]|=1<<j; adj[j]|=1<<i
    out=Counter()
    for subset in combinations(range(m),k):
        rem=sum(1<<i for i in subset); signature=[]
        while rem:
            seed=rem&-rem; frontier=seed; component=0
            while frontier:
                component|=frontier; nxt=0; f=frontier
                while f:
                    bit=f&-f;f-=bit;nxt|=adj[bit.bit_length()-1]
                frontier=nxt&rem&~component
            rem &= ~component
            d=0; x=component
            while x:
                bit=x&-x;x-=bit; d+=(adj[bit.bit_length()-1]&component).bit_count()
            n=component.bit_count();signature.append(('cycle' if d==2*n else 'path',n))
        out[tuple(sorted(signature))]+=1
    return out

def deck_homometry():
    from math import comb
    rows=[]; total=0
    for s in (3,5,7,9):
        n=2*s; A=cycle_graph((n,)); B=cycle_graph((s,s))
        dims=[]
        for E in (A,B):
            X=incidence(n,E);D=[[x-y for x,y in zip(row,X[0])] for row in X[1:]]
            dims.append(rank_mod(D))
        check(dims==[n-2,n-1],'cycle_witness_rank')
        comparisons=[]
        for k in range(1,s+1):
            a,b=deck(A,k),deck(B,k); total+=2*comb(n,k)
            check(sum(a.values())==sum(b.values())==comb(n,k),'deck_counts')
            check((a==b)==(k<s),'deck_threshold')
            if k==s:
                check(a.get((('cycle',s),),0)==0 and b[(('cycle',s),)]==2,'distinguishing_cycle')
            comparisons.append({'k':k,'subsets_each':comb(n,k),'types_A':len(a),'types_B':len(b),'equal':a==b})
        rows.append({'observed_elements':n,'cycle_lengths_A':[n],'cycle_lengths_B':[s,s],'dimensions':dims,'first_differing_deck':s,'comparisons':comparisons})
    return {'families':rows,'subsets_examined':total}

if __name__=='__main__':
    out={'local':local_consistency(),'witnesses':examples(),'circle':circle_and_simplex(),'cubic_census':[census(6),census(8)],'deck_homometry':deck_homometry()}
    out['checks']=dict(checks);out['total_checks']=sum(checks.values())
    txt=json.dumps(out,indent=2,sort_keys=True)+'\n'
    Path('results.json').write_text(txt);print(txt,end='')
