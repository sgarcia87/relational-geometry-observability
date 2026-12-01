"""Exact coefficient tests for signed maxdet versus Ihara. Python 3 + numpy.
No external inputs. All Taylor arithmetic is integer or Fraction.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import deque, Counter
from pathlib import Path
import json
import numpy as np
checks=0
def check(c):
    global checks
    assert c
    checks+=1

def mat(n,E,signs):
    A=np.zeros((n,n),dtype=object)
    for (i,j),s in zip(E,signs): A[i,j]=A[j,i]=s
    return A

def shortest(n,E,signs):
    # for each edge delete it and count shortest paths, signed and unsigned
    adj=[[] for _ in range(n)]
    for (i,j),s in zip(E,signs): adj[i].append((j,s));adj[j].append((i,s))
    records=[]
    for i,j in E:
        d=[-1]*n; a=[0]*n;b=[0]*n;d[i]=0;a[i]=b[i]=1;queue=deque([i])
        while queue:
            u=queue.popleft()
            for v,s in adj[u]:
                if (u==i and v==j) or (u==j and v==i):continue
                if d[v]<0:d[v]=d[u]+1;queue.append(v)
                if d[v]==d[u]+1:a[v]+=a[u];b[v]+=s*b[u]
        records.append((d[j]+1 if d[j]>=0 else None,a[j],b[j]))
    g=min((x[0] for x in records if x[0] is not None),default=None)
    q=[s*z[2] if z[0]==g and g is not None else 0 for s,z in zip(signs,records)]
    return g,q

def exact(n,E,signs,k):
    A=mat(n,E,signs); I=np.eye(n,dtype=object);Z=np.zeros_like(A)
    mask=np.array((A!=0)|(I!=0),dtype=bool)
    S=[I,A]; K=[I,-A]
    for j in range(2,k+1):
        V=sum((S[i]@K[j-i] for i in range(1,j)),Z.copy())
        X=-V.copy();X[mask]=0;S.append(X);K.append(-X-V)
    F=[Q(0)]+[Q(sum(i*int(np.trace(S[i]@K[j-i])) for i in range(1,j+1)),j) for j in range(1,k+1)]
    # Bethe inverse determinant via sparse precision series, independent of zeta walk counts
    D=np.diag(A.astype(bool).sum(axis=1)).astype(object)
    B=[I]+[(-A if j%2 else D) for j in range(1,k+1)]
    T=[I]
    for j in range(1,k+1):T.append(-sum((B[i]@T[j-i] for i in range(1,j+1)),Z.copy()))
    FB=[Q(0)]+[-Q(sum(i*int(np.trace(B[i]@T[j-i])) for i in range(1,j+1)),j) for j in range(1,k+1)]
    return F,FB

def test(n,E,signs,extra=0):
    g,q=shortest(n,E,signs)
    k=(2*g-2 if g else 8)+extra
    F,B=exact(n,E,signs,k);R=[x-y for x,y in zip(F,B)]
    if g is None:check(not any(R))
    else:
        check(not any(R[:2*g-2]));check(R[2*g-2]==-sum(x*x for x in q))
    return g,q,R

# scalar power series, independent ring solution from t=r-h*t^(n-1)*(1-r*t)
def mul(a,b,k):
    c=[Q(0)]*(k+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:k+1-i]):
                if y:c[i+j]+=x*y
    return c

def power(a,p,k):
    b=[Q(1)]+[Q(0)]*k
    while p:
        if p%2:b=mul(a,b,k)
        p//=2
        if p:a=mul(a,a,k)
    return b

def log1(a,k):
    # a[0]=1; use a'=a*(log a)'
    b=[Q(0)]*(k+1)
    for j in range(1,k+1):b[j]=a[j]-sum((i*b[i]*a[j-i] for i in range(1,j)),Q(0))/j
    return b

def ring(n,h,k):
    r=[Q(0),Q(1)]+[Q(0)]*(k-1);one=[Q(1)]+[Q(0)]*k;t=r.copy()
    for _ in range(k+1):
        f=mul(power(t,n-1,k),[a-b for a,b in zip(one,mul(r,t,k))],k)
        u=[a-h*b for a,b in zip(r,f)]
        if u==t:break
        t=u
    else: raise AssertionError("scalar series did not stabilize")
    check(u==t)
    tn=power(t,n,k);t2=power(t,2,k)
    F=[n*a+(n-2)*b-n*c for a,b,c in zip(log1([a-b for a,b in zip(one,t2)],k),log1([a-h*b for a,b in zip(one,tn)],k),log1([a+h*b for a,b in zip(one,tn)],k))]
    return F

def zeta_polynomial(E,s):
    arcs=E+[(j,i) for i,j in E];w=list(s)*2;m=len(arcs)
    H=np.array([[w[j] if v==a and u!=b else 0 for j,(a,b) in enumerate(arcs)] for u,v in arcs],dtype=object)
    P=np.eye(m,dtype=object);tr=[0]
    for _ in range(m):P=P@H;tr.append(int(np.trace(P)))
    c=[Q(1)]
    for k in range(1,m+1):c.append(-sum((c[k-i]*tr[i] for i in range(1,k+1)),Q(0))/k)
    check(all(x.denominator==1 for x in c))
    return c,tr

def homometric_witness():
    E=[(0,1),(0,2),(0,5),(1,2),(1,3),(1,4),(2,5),(3,4),(3,5),(4,5)]
    a=[1,1,1,-1,1,1,-1,1,-1,-1]; b=[1,1,1,-1,1,1,1,-1,-1,1]
    za,ta=zeta_polynomial(E,a);zb,tb=zeta_polynomial(E,b)
    check(za==zb);check(ta==tb)
    ga,qa,ra=test(6,E,a,extra=2);gb,qb,rb=test(6,E,b,extra=2)
    fa,ba=exact(6,E,a,6);fb,bb=exact(6,E,b,6)
    check(ga==gb==3);check(ba==bb);check(sum(x*x for x in qa)==16);check(sum(x*x for x in qb)==8)
    d=[x-y for x,y in zip(fa,fb)];check(not any(d[:4]));check(d[4]==-8)
    return dict(n=6,edges=E,signs_A=a,signs_B=b,reciprocal_zeta=[str(x) for x in za],q_A=qa,q_B=qb,F_A=[str(x) for x in fa],F_B=[str(x) for x in fb],F_A_minus_F_B=[str(x) for x in d])

def main():
    cases=Counter(); signed=0; cancelled=None
    for n in range(1,6):
        pairs=list(combinations(range(n),2))
        for mask in range(1<<len(pairs)):
            E=[e for i,e in enumerate(pairs) if mask>>i&1]
            g,q,R=test(n,E,[1]*len(E));cases[str(g)]+=1
    # all signings of K4 and K2,3, plus sign cancellation on octahedron
    for n,E in [(4,list(combinations(range(4),2))),(5,[(i,j) for i in range(2) for j in range(2,5)])]:
        for s in product([-1,1],repeat=len(E)):
            test(n,E,s);signed+=1
    E=[(i,j) for i,j in combinations(range(6),2) if i//2!=j//2]
    for s in product([-1,1],repeat=len(E)):
        g,q=shortest(6,E,s)
        if not any(q):
            g,q,R=test(6,E,s,extra=4);cancelled={'n':6,'edges':E,'signs':s,'girth':g,'q':q,'nonzero_residual':[(i,str(x)) for i,x in enumerate(R) if x]};signed+=1;break
    check(cancelled is not None)
    examples={}
    for name,n,E in [('triangle',3,[(0,1),(1,2),(0,2)]),('diamond',4,[(0,1),(0,2),(1,2),(0,3),(1,3)]),('K2,3',5,[(i,j) for i in range(2) for j in range(2,5)]),('K3,3',6,[(i,j) for i in range(3) for j in range(3,6)]),('cube',8,[(i,i^(1<<j)) for i in range(8) for j in range(3) if i<i^(1<<j)])]:
        g,q,R=test(n,E,[1]*len(E));examples[name]={'g':g,'q':q,'coefficient':str(R[2*g-2])}
    rings=[]
    for n in range(4,21):
        k=3*n;fp=ring(n,1,k);fm=ring(n,-1,k);diff=[a-b for a,b in zip(fp,fm)]
        expected={n:Q(4),3*n-4:Q(2*n*(n-1)),3*n-2:Q(-4*n*n)}
        check({i:v for i,v in enumerate(diff[:3*n]) if v}==expected)
        # for n>=5 fifth formal h contribution begins strictly above 3n
        if n>=5:check(diff[3*n]==2*n*n+2*n+Q(4,3))
        if n<=8:
            E=[(i,(i+1)%n) for i in range(n)]
            F,_=exact(n,E,[1]*n,k);G,_=exact(n,E,[1]*(n-1)+[-1],k);check(F==fp);check(G==fm)
        rings.append({'n':n,'nonzero':[(i,str(x)) for i,x in enumerate(diff) if x]})
    # n=3 separate degeneracy of expansion orders
    d=[a-b for a,b in zip(ring(3,1,9),ring(3,-1,9))];E=[(0,1),(1,2),(0,2)];F,_=exact(3,E,[1]*3,9);G,_=exact(3,E,[1,1,-1],9);check(d==[a-b for a,b in zip(F,G)])
    result={'unsigned_graphs':sum(cases.values()),'girth_counts':dict(cases),'signed_cases':signed,'examples':examples,'cancelled_octahedron':cancelled,'rings':rings,'triangle_difference':[(i,str(x)) for i,x in enumerate(d) if x],'zeta_homometric_witness':homometric_witness(),'checks':checks}
    p=Path(__file__).with_name('results.json');p.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
