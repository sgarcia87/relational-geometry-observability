"""Exact formal Taylor series for signed maximum-determinant covariance.
Requires numpy; all matrix entries are Python integers and coefficients Fraction.
"""
import numpy as np
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

checks=0
def check(x):
    global checks
    assert x
    checks+=1

def series(A, edges, order):
    n=len(A); I=np.eye(n,dtype=object); zero=np.zeros((n,n),dtype=object)
    fixed=np.eye(n,dtype=bool)
    for i,j in edges: fixed[i,j]=fixed[j,i]=True
    S=[I,A.copy()]; K=[I,-A.copy()]
    for k in range(2,order+1):
        Q=sum((S[i]@K[k-i] for i in range(1,k)),zero.copy())
        M=-Q.copy(); M[fixed]=0
        S.append(M); K.append(-M-Q)
    for k in range(1,order+1):
        check(np.all(sum((S[i]@K[k-i] for i in range(k+1)),zero.copy())==0))
        check(np.all(K[k][~fixed]==0))
        check(np.all(S[k]==S[k].T))
        if k>=2: check(np.all(S[k][fixed]==0))
    return [Fraction(0)]+[Fraction(sum(i*int(np.trace(K[k-i]@S[i])) for i in range(1,k+1)),k) for k in range(1,order+1)]

def mat(n,edges,weights):
    A=np.zeros((n,n),dtype=object)
    for (i,j),w in zip(edges,weights): A[i,j]=A[j,i]=w
    return A

def compare(n,edges,wp,wm,W,expected):
    Ap=mat(n,edges,wp); Am=mat(n,edges,wm)
    fp=series(Ap,edges,W+1); fm=series(Am,edges,W+1)
    diff=[a-b for a,b in zip(fp,fm)]
    check(all(d==0 for d in diff[:W])); check(diff[W]==expected)
    return diff,Ap,Am

def heat_derivs(A,edges,W):
    n=len(A); deg=[sum(i in e for e in edges) for i in range(n)]
    M=A-np.diag(np.array(deg,dtype=object)); P=np.eye(n,dtype=object); out=[]
    for k in range(W+1):
        out.append(Fraction(int(np.trace(P)),n)); P=P@M
    return out

def main():
    rows=[]; ladders=[]; weighted=[]; switching=0
    for W in range(3,13):
        edges=[(i,(i+1)%W) for i in range(W)]
        diff,Ap,Am=compare(W,edges,[1]*W,[1]*(W-1)+[-1],W,4)
        hp=heat_derivs(Ap,edges,W); hm=heat_derivs(Am,edges,W)
        check(hp[:W]==hm[:W]); check(hp[W]-hm[W]==4)
        check(diff[W+1]==0)
        rows.append(dict(W=W,logdet_coeff=str(diff[W]),normalized_heat_derivative=str(hp[W]-hm[W])))
        # independently adjustable integer magnitudes, and a gauge switch at alternating vertices
        w=[1+(i%3) for i in range(W)]
        from math import prod
        dd,A,_=compare(W,edges,w,w[:-1]+[-w[-1]],W,4*prod(w))
        g=[(-1)**i for i in range(W)]
        B=mat(W,edges,[x*g[i]*g[j] for (i,j),x in zip(edges,w)])
        check(series(A,edges,W+1)==series(B,edges,W+1)); switching+=1
        weighted.append(dict(W=W,product=prod(w),difference=str(dd[W])))
    for W in range(4,11):
        edges=[(j*W+i,j*W+(i+1)%W) for j in range(2) for i in range(W)]+[(i,W+i) for i in range(W)]
        wp=[1]*len(edges); wm=wp.copy(); wm[W-1]=wm[2*W-1]=-1
        dd,Ap,Am=compare(2*W,edges,wp,wm,W,8)
        for i in range(W):
            j=(i+1)%W
            check(Am[i,j]*Am[j,W+j]*Am[W+j,W+i]*Am[W+i,i]==1)
        hp=heat_derivs(Ap,edges,W); hm=heat_derivs(Am,edges,W)
        check(hp[:W]==hm[:W]); check(hp[W]-hm[W]==4)
        ladders.append(dict(W=W,n=2*W,plaquettes=W,logdet_coeff=str(dd[W]),per_vertex=str(dd[W]/(2*W)),heat_derivative=str(hp[W]-hm[W])))
    # all sign assignments of K4: equality of triangle products iff gauge equivalent;
    # mixed coefficients recovered by setting all other edge amplitudes zero.
    edges=[(i,j) for i in range(4) for j in range(i+1,4)]
    classes={}
    for s in product([-1,1],repeat=6):
        A=mat(4,edges,s)
        signs=tuple(int(A[i,j]*A[j,k]*A[k,i]) for i,j,k in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)])
        canon=tuple(int(A[0,i]*A[i,j]*A[0,j]) for i,j in [(1,2),(1,3),(2,3)])
        classes.setdefault(canon,set()).add(signs)
        for i,j,k in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]:
            B=np.zeros((4,4),dtype=object)
            for u,v in [(i,j),(j,k),(k,i)]: B[u,v]=B[v,u]=A[u,v]
            check(series(B,edges,3)[3]==2*int(A[i,j]*A[j,k]*A[k,i]))
    check(len(classes)==8); check(all(len(x)==1 for x in classes.values()))
    out=dict(cycles=rows,weighted_cycles=weighted,gauge_controls=switching,ladders=ladders,K4_switching_classes=len(classes),assertions=checks)
    Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
