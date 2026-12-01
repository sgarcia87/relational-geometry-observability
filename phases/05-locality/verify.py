"""Phase XIX: constrained covariance flow, weak-correlation entropy and local/deck blindness.
Independent tests; Python 3, NumPy, SciPy, NetworkX. No physical spacetime claim.
"""
import math, json, itertools, collections
from fractions import Fraction
from pathlib import Path
import numpy as np
import networkx as nx
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parent
RNG=np.random.default_rng(20261201)
checks=collections.Counter()
def check(x,group):
    assert bool(x),group
    checks[group]+=1

def maxent(G,rho):
    n=len(G); A=nx.to_numpy_array(G,nodelist=list(range(n)))
    mask=np.triu((A==0),1); i,j=np.where(mask)
    S0=np.eye(n)+rho*A
    def matrix(x):
        S=S0.copy(); S[i,j]=x; S[j,i]=x; return S
    def fun(x):
        S=matrix(x)
        try: np.linalg.cholesky(S)
        except np.linalg.LinAlgError: return 1e100,np.zeros_like(x)
        K=np.linalg.inv(S)
        return -np.linalg.slogdet(S)[1],-2*K[i,j]
    if len(i)==0: return S0
    # BFGS can stop from numerical rounding; verify the first-order residual.
    opt=minimize(fun,np.zeros(len(i)),jac=True,method='BFGS',options={'gtol':1e-12,'maxiter':200})
    S=matrix(opt.x)
    # Newton refinement in the free entries, at positive definite feasible points.
    for _ in range(10):
        K=np.linalg.inv(S); g=-2*K[i,j]
        if max(abs(g))<2e-14: break
        H=2*(K[np.ix_(i,i)]*K[np.ix_(j,j)]+K[np.ix_(i,j)]*K[np.ix_(j,i)])
        step=np.linalg.solve(H,-g)
        S[i,j]+=step; S[j,i]+=step
    check(np.linalg.eigvalsh(S)[0]>0,'maxent SPD')
    check(np.max(np.abs(np.linalg.inv(S)[mask]),initial=0)<2e-11,'precision sparsity')
    return S

def contiguous(G): return nx.convert_node_labels_to_integers(G)

def entropy_tests():
    # All labelled bipartite graphs with parts 3+3. This includes disconnected cases.
    maxerr=0.; coeff_err=[]
    for bits in range(1<<9):
        G=nx.Graph(); G.add_nodes_from(range(6)); G.add_edges_from((i,3+j) for i in range(3) for j in range(3) if (bits>>(3*i+j))&1)
        A=nx.to_numpy_array(G); m=G.number_of_edges(); deg=A.sum(1)
        c4=round((np.trace(np.linalg.matrix_power(A,4))-2*sum(deg**2)+sum(deg))/8)
        # Formal order-four coefficient via matrix Taylor coefficients (integers).
        A=A.astype(np.int64); A2=A@A; B=A2.copy(); np.fill_diagonal(B,0); B[A!=0]=0
        val2=-int(np.trace(A2))/2
        val4= -int(np.trace(B@B))/2+int(np.trace(A2@B))-int(np.trace(A2@A2))/4
        check(val2==-m,'entropy second coefficient')
        check(val4==2*c4-m/2,'entropy fourth coefficient')
        for rho in (.02,.01):
            S=maxent(G,rho); y=np.linalg.slogdet(S)[1]
            approx=-m*rho*rho+(2*c4-m/2)*rho**4
            maxerr=max(maxerr,abs(y-approx))
            if rho==.01: coeff_err.append(abs((y+m*rho*rho)/rho**4-(2*c4-m/2)))
    rows=[]
    for name,G in [('C6',nx.cycle_graph(6)),('K3,3',nx.complete_bipartite_graph(3,3)),('P6',nx.path_graph(6)),('C4',nx.cycle_graph(4))]:
        A=nx.to_numpy_array(G); deg=A.sum(1); m=G.number_of_edges(); c4=round((np.trace(np.linalg.matrix_power(A,4))-2*sum(deg**2)+sum(deg))/8)
        row={'name':name,'m':m,'C4':c4,'predicted':2*c4-m/2,'estimated':{}}
        for rho in (.05,.02,.01,.005):
            S=maxent(G,rho); row['estimated'][str(rho)]=(np.linalg.slogdet(S)[1]+m*rho**2)/rho**4
        rows.append(row)
    return {'graphs':512,'max_logdet_error_rho_0.02_or_0.01':maxerr,'max_coefficient_error_rho_0.01':max(coeff_err),'examples':rows}

def flow_tests():
    rows=[]
    for name,G in [('path',nx.path_graph(8)),('cycle',nx.cycle_graph(8)),('grid',contiguous(nx.grid_2d_graph(3,3))),('K3,3',nx.complete_bipartite_graph(3,3)),('two_cycles',nx.disjoint_union(nx.cycle_graph(4),nx.cycle_graph(4)))]:
        n=len(G); A=nx.to_numpy_array(G); i,j=np.where(np.triu(A==0,1)); rho=.15
        S0=np.eye(n)+rho*A; target=maxent(G,rho)
        for rep in range(4):
            x0=RNG.uniform(-.02,.02,len(i))
            def mat(x):
                S=S0.copy(); S[i,j]=x; S[j,i]=x; return S
            def rhs(t,x): return np.linalg.inv(mat(x))[i,j]
            sol=solve_ivp(rhs,(0,50),x0,rtol=1e-10,atol=1e-12,t_eval=np.linspace(0,50,101))
            check(sol.success,'flow solved')
            logs=[]; mineig=1e9
            for x in sol.y.T:
                S=mat(x); eig=np.linalg.eigvalsh(S); mineig=min(mineig,eig[0]); logs.append(np.linalg.slogdet(S)[1]);
                check(eig[0]>0,'flow SPD')
                check(np.array_equal(np.diag(S),np.ones(n)) and np.all(S[A!=0]==rho),'flow fixed diagonal/edges')
            err=np.linalg.norm(mat(sol.y[:,-1])-target)
            check(min(np.diff(logs))>=-1e-11,'flow entropy monotone')
            check(err<1e-7,'flow target')
            rows.append({'graph':name,'rep':rep,'rank_centered':n-1,'min_eigenvalue':mineig,'error_to_optimum':err,'logdet_gain':logs[-1]-logs[0]})
    return rows

def weak_distance_tests():
    rows=[]
    for name,G in [('path6',nx.path_graph(6)),('C8',nx.cycle_graph(8)),('grid3x3',contiguous(nx.grid_2d_graph(3,3)))]:
        n=len(G); A=nx.to_numpy_array(G); rows_graph=[]
        for u,v in itertools.combinations(range(n),2):
            d=nx.shortest_path_length(G,u,v)
            if d>4: continue # avoid roundoff in tiny coefficients
            paths=len(list(nx.all_shortest_paths(G,u,v)))
            check(round(np.linalg.matrix_power(A,d)[u,v])==paths,'shortest paths')
            rows_graph.append((u,v,d,paths))
        for rho in (.08,.04,.02):
            S=maxent(G,rho)
            rel=[abs(S[u,v]/rho**d/paths-1) for u,v,d,paths in rows_graph]
            rows.append({'graph':name,'rho':rho,'pairs':len(rel),'max_relative_coefficient_error':max(rel)})
    return rows

# Exact rooted ball of 3D tori, without enumerating the full tori.
def ball(shape,R):
    verts={tuple(x%l for x,l in zip(v,shape)) for v in itertools.product(range(-R,R+1),repeat=3) if sum(map(abs,v))<=R}
    signed=lambda v:tuple(x if x<=l//2 else x-l for x,l in zip(v,shape))
    es=set()
    for v in verts:
        for i in range(3):
            for k in (-1,1):
                w=list(v); w[i]=(w[i]+k)%shape[i]; w=tuple(w)
                if w in verts: es.add(tuple(sorted((signed(v),signed(w)))))
    return set(map(signed,verts)),es

def walks_ring(L,k):
    return sum(math.comb(k,j) for j in range(k+1) if (2*j-k)%L==0)

def walk_torus(shape,k):
    return sum(math.comb(k,i)*math.comb(k-i,j)*walks_ring(shape[0],i)*walks_ring(shape[1],j)*walks_ring(shape[2],k-i-j) for i in range(k+1) for j in range(k-i+1))
def heat_derivative(shape,k):
    # L=6I-A, return derivative (A-6I)^k at any vertex.
    return sum(math.comb(k,j)*(-6)**(k-j)*walk_torus(shape,j) for j in range(k+1))
def shapes(W,a): return [(W,W,W*a**6),(W,W*a**3,W*a**3),(W*a**2,)*3]

def torus_tests():
    records=[]
    for q in range(2,11):
        W=2*q+2
        for a in (2,3,4):
            ss=shapes(W,a); ref=ball(ss[0],q-1)
            for s in ss:
                check(math.prod(s)==W**3*a**6,'same size')
                check(ball(s,q-1)==ref,'same rooted balls')
            for k in range(W):
                vals=[heat_derivative(s,k) for s in ss]
                check(len(set(vals))==1,'same return derivatives')
            vals=[heat_derivative(s,W) for s in ss]
            check([x-vals[-1] for x in vals]==[4,2,0],'first return difference')
            records.append({'q':q,'W':W,'a':a,'vertices':math.prod(ss[0]),'root_ball_vertices':len(ref[0]),'first_difference':W,'derivative_differences':[x-vals[-1] for x in vals]})
    return records

def rooted_hom(F,shape):
    # Enumerate assignments of unit edge steps on a spanning tree of the pattern.
    # Each non-tree edge is then tested modulo the three side lengths.
    tree=list(nx.bfs_edges(F,0)); others=[(u,v) for u,v in F.edges() if (u,v) not in tree and (v,u) not in tree]
    steps=[tuple(s if j==i else 0 for j in range(3)) for i in range(3) for s in (-1,1)]
    count=0
    for choice in itertools.product(steps,repeat=len(tree)):
        x={0:(0,0,0)}
        for (u,v),step in zip(tree,choice): x[v]=tuple((a+b)%l for a,b,l in zip(x[u],step,shape))
        if all(sum(min((a-b)%l,(b-a)%l) for a,b,l in zip(x[u],x[v],shape))==1 for u,v in others): count+=1
    return count

def deck_tests():
    # Hom counts for every connected unlabeled simple pattern through five vertices.
    patterns=[G for G in nx.graph_atlas_g() if 1<=len(G)<=5 and nx.is_connected(G)]
    rows=[]
    for W in (6,8,10):
        ss=shapes(W,2)
        for F in patterns:
            vals=[rooted_hom(F,s) for s in ss]
            check(len(set(vals))==1,'rooted hom counts up to 5')
        vals=[rooted_hom(nx.cycle_graph(W),s) for s in ss] if W<=6 else [walk_torus(s,W) for s in ss]
        check([v-vals[-1] for v in vals]==[4,2,0],'deck first distinguishing cycle')
        rows.append({'W':W,'tested_connected_patterns':len(patterns),'cycle_hom_difference_per_root':[v-vals[-1] for v in vals]})
    return rows

def heat_dim(shape,t):
    logreturn=0.; d=0.
    for L in shape:
        # 2-2*cos suffers cancellation at large L; use sin².
        lam=4*np.sin(np.pi*np.arange(L)/L)**2
        w=np.exp(-t*lam); z=sum(w)
        logreturn+=math.log(z/L); d+=2*t*np.dot(lam,w)/z
    return {'dimension':float(d),'return_probability':math.exp(logreturn)}

def volume_ball(shape,r):
    arr=[1]+[0]*r
    for L in shape:
        shell=[int(j==0)+int(0<j<L/2)*2+int(2*j==L) for j in range(r+1)]
        arr=[sum(arr[i]*shell[j-i] for i in range(j+1)) for j in range(r+1)]
    return sum(arr)

def scale_tests():
    rows=[]
    W=10; a=4; ss=shapes(W,a)
    for t in (0.1,1,3,10,30,100,300,1000,3000,10000):
        rows.append({'t':t,'systems':[heat_dim(s,t) for s in ss]})
    for t in (30,100,300):
        for d,s in enumerate(ss,1):
            check(abs(heat_dim(s,t)['dimension']-d)<.04,'dimension plateau')
    N=math.prod(ss[0]); rho=Fraction(1,10)
    trB=N-1-6*rho; trB2=N*(1+6*rho*rho)-(1+6*rho)**2
    check(trB>0 and 1-6*rho>0,'correlation positive definite bound')
    volume=[{'r':r,'counts':[volume_ball(s,r) for s in ss]} for r in (1,2,4,10,20,40,60)]
    for r in (1,2,4): check(len({volume_ball(s,r) for s in ss})==1,'same local ball volumes')
    return {'shapes':ss,'vertices':N,'rho':str(rho),'mean_off_diagonal':str(6*rho/(N-1)),'rank_centered':N-1,'participation_ratio_exact':str(trB**2/trB2),'participation_ratio':float(trB**2/trB2),'ball_volumes':volume,'rows':rows}

if __name__=='__main__':
    res={'entropy':entropy_tests(),'flow':flow_tests(),'weak_distance':weak_distance_tests(),'torus':torus_tests(),'deck':deck_tests(),'scaling':scale_tests()}
    res['checks']=dict(checks); res['total_checks']=sum(checks.values())
    (ROOT/'results.json').write_text(json.dumps(res,indent=2)+'\n')
    print('Checks:',res['checks'], 'TOTAL',res['total_checks'])
    print('Entropy:',res['entropy'])
    print('Flow max error',max(r['error_to_optimum'] for r in res['flow']))
    print('Weak distance:',res['weak_distance'])
    for r in res['scaling']['rows']: print(r['t'],[round(s['dimension'],6) for s in r['systems']])
