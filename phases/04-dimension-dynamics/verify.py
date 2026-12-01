"""Rebuilt Phase XVIII. Python 3 + NumPy. Exact proofs in README.md.
New simulation protocol, not an archived reproduction of the interrupted turn.
"""
import json, math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np

A=Q(9,20)
checks=0
def check(x):
    global checks
    assert x
    checks+=1

def energy_rank(r,a): return Q(1,3*r*r)-a*Q(1,2*r)

def exact_checks():
    for r in range(1,64):
        a=Q(2,3)*(Q(1,r)+Q(1,r+1))
        check(energy_rank(r,a)==energy_rank(r+1,a))
        for k in range(1,66): check(energy_rank(k,a)>=energy_rank(r,a))
    check(energy_rank(3,A)<energy_rank(4,A))
    # Stability for proper supports r>=2 (internal, invasion eigenvalues).
    for r in range(2,32):
        internal=-(Q(2,r)-A)/r
        invasion=(Q(1,r)-A)/r
        check((internal<0 and invasion<0)==(r in (3,4)))
    # alpha=1, any pair of probabilities with sum 1 has identical energy.
    for j in range(101):
        p=Q(j,100); q=1-p
        check((p**3+q**3)/3-(p*p+q*q)/2==-Q(1,6))

def moments(s,split,limit):
    n=2*s
    a=np.eye(n,dtype=np.int64)*2
    for start,length in ([(0,s),(s,s)] if split else [(0,n)]):
        for i in range(length):
            j=start+i;k=start+(i+1)%length
            a[j,k]=a[k,j]=1
    p=np.eye(n,dtype=np.int64)
    den=2*n-4
    out={0:Q(n-1)}
    for k in range(1,limit+1):
        p=p@a
        # center by removing the global constant eigenvector, eigenvalue 4
        out[k]=Q(int(np.trace(p))-4**k,den**k)
    return out

def jets(m,order,a,limit):
    # Taylor coefficients (not derivatives). d m_k/dt = -k(m_{k+2}-a*m_{k+1}-(m_3-a*m_2)*m_k).
    j={k:[v] for k,v in m.items() if k>=1}
    for l in range(order):
        for k in range(1,limit-2*(l+1)+1):
            z=sum((j[3][i]-a*j[2][i])*j[k][l-i] for i in range(l+1))
            j[k].append(-Q(k,l+1)*(j[k+2][l]-a*j[k+1][l]-z))
    return [(j[3][l]/3-a*j[2][l]/2)*math.factorial(l) for l in range(order+1)]

def cycle_checks():
    rows=[]
    for s in (3,5,7,9,11,13,15):
        m0,m1=[moments(s,split,s) for split in (False,True)]
        for k in range(1,s): check(m0[k]==m1[k])
        d=Q(4*s,(4*s-4)**s)
        check(m1[s]-m0[s]==d)
        order=(s-3)//2
        factor=Q((-1)**order,3)*math.prod(range(3,s,2))
        pred=factor*d
        for a in (Q(0),A,Q(1),Q(7,5)):
            j0,j1=[jets(m,order,a,s) for m in (m0,m1)]
            for k in range(order):check(j0[k]==j1[k])
            check(j1[-1]-j0[-1]==pred)
        rows.append(dict(s=s,n=2*s,first_derivative=order,delta_m_s=str(d),delta_F_derivative=str(pred),approx=float(pred)))
    return rows

def F(p,a=.45):return (p**3).sum(1)/3-a*(p*p).sum(1)/2

def run(p,dt,T,alpha=.45):
    p=p.copy();maxinc=0.
    for t in range(round(T/dt)):
        g=p*p-alpha*p
        new=p*np.exp(-dt*g);new/=new.sum(1,keepdims=True)
        if t%100==0 or t==round(T/dt)-1:
            maxinc=max(maxinc,float(np.max(F(new,alpha)-F(p,alpha))))
            check(np.all(new>=0));check(np.max(abs(new.sum(1)-1))<1e-14)
        p=new
    deff=1/(p*p).sum(1)
    check(maxinc<1e-12);check(np.max(abs(deff-np.rint(deff)))<1e-6)
    return p,np.rint(deff).astype(int),maxinc

def simulations():
    rng=np.random.default_rng(20261201);rows=[]
    for n in (8,16,32):
        p=np.vstack([rng.dirichlet(np.full(n-1,c),size=36) for c in (.2,.5,1,2)])
        p=np.maximum(p,1e-250);p/=p.sum(1,keepdims=True)
        q,r,inc=run(p,.5,5000)
        q2,r2,inc2=run(p,.25,5000)
        check(set(r2)<=set((3,4)))
        rows.append(dict(n=n,coarse_counts={str(i):int(sum(r==i)) for i in (3,4)},fine_counts={str(i):int(sum(r2==i)) for i in (3,4)},changed=int(sum(r!=r2)),max_sampled_F_increase=max(inc,inc2),max_final_spectrum_difference=float(np.max(abs(q-q2))),max_final_deff_error=float(max(abs(1/(q2*q2).sum(1)-r2)))))
    return rows

def noise_checks():
    # Symmetric branches, r large modes x, M-r small modes y; solve the stationary scalar equation by bisection.
    rows=[];M=15
    for r in (3,4):
        lam=(.45-1/r)/r
        for eps in (1e-6,1e-5,1e-4):
            def residual(y):
                x=(1-(M-r)*y)/r
                g=x*x-.45*x;h=y*y-.45*y
                avg=r*x*g+(M-r)*y*h
                return -y*(h-avg)+eps*(1/M-y)
            lo=0;hi=2*eps/(M*lam)
            check(residual(lo)>0 and residual(hi)<0)
            for _ in range(80):
                mid=(lo+hi)/2
                if residual(mid)>0:lo=mid
                else:hi=mid
            y=(lo+hi)/2;x=(1-(M-r)*y)/r
            p=np.array([x]*r+[y]*(M-r));g=p*p-.45*p;avg=p@g
            check(np.max(abs(-p*(g-avg)+eps*(1/M-p)))<1e-14)
            # Jacobian restricted to sum-zero tangent (basis e_i-e_M).
            gp=2*p-.45
            mat=np.diag(avg-g-p*gp-eps)+np.outer(p,g+p*gp)
            tangent=mat[:-1,:-1]-mat[:-1,-1,None]
            ev=np.linalg.eigvals(tangent)
            check(max(ev.real)<0)
            rows.append(dict(r=r,M=M,eps=eps,small_mode=y,first_order=eps/(M*lam),dimension_eff=1/float(p@p),max_tangent_eigenvalue=float(max(ev.real))))
    return rows

def feasibility():
    # n=3, v=(-1,0,1), w=(1,-2,1). Centered trace-one P. Exact valid lift at initial spectrum (9/10,1/10).
    v=[-1,0,1];w=[1,-2,1];P=[[Q(9,20)*v[i]*v[j]+Q(1,60)*w[i]*w[j] for j in range(3)] for i in range(3)]
    # B=P/10, C=1-(B_ii+B_jj-2 B_ij)/2. This has unit diagonal, positive principal minors.
    B=[[x/10 for x in row] for row in P]
    C=[[1-(B[i][i]+B[j][j]-2*B[i][j])/2 for j in range(3)] for i in range(3)]
    det=lambda c:sum(c[0][i]*(c[1][(i+1)%3]*c[2][(i+2)%3]-c[1][(i+2)%3]*c[2][(i+1)%3]) for i in range(3))
    check(det(C)>0);check(all(1-C[i][j]**2>0 for i in range(3) for j in range(i)))
    # rank-one limiting P has three distinct collinear points, no scaled spherical lift.
    L=[[Q(v[i]*v[j],2) for j in range(3)] for i in range(3)]
    d=[L[i][i]+L[j][j]-2*L[i][j] for i,j in ((0,1),(1,2),(0,2))]
    check(d==[Q(1,2),Q(1,2),Q(2)])
    return dict(initial_C=[[str(x) for x in row] for row in C],det=str(det(C)),limit_squared_distances=[str(x) for x in d])

def main():
    exact_checks(); result=dict(cycles=cycle_checks(),simulations=simulations(),noise=noise_checks(),feasibility=feasibility(),checks=checks)
    raw=json.dumps(result,indent=2,sort_keys=True)+'\n';Path(__file__).with_name('results.json').write_text(raw);print(raw,end='')
if __name__=='__main__':main()
