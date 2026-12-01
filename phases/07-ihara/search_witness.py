import sys,numpy as np,networkx as nx,itertools as it, collections
from verify import shortest
buckets={}; tested=0
for G in nx.graph_atlas_g():
 n=len(G)
 if n<3 or not nx.is_connected(G):continue
 E=list(G.edges());m=len(E);g,q=shortest(n,E,[1]*m)
 if g is None:continue
 # signed variants on graphs with cycle rank <= 7
 T=set(tuple(sorted(e)) for e in nx.minimum_spanning_tree(G).edges()); free=[k for k,e in enumerate(E) if tuple(sorted(e)) not in T]
 if len(free)>7:continue
 arcs=E+[(j,i) for i,j in E]; base=np.array([[int(v==w and u!=z) for w,z in arcs] for u,v in arcs],dtype=np.int64)
 for ss in it.product([-1,1],repeat=len(free)):
  s=[1]*m
  for k,v in zip(free,ss):s[k]=v
  B=base*np.array(s+s)[None,:];P=np.eye(2*m,dtype=np.int64);key=[]
  for _ in range(2*g-2):P=P@B;key.append(int(np.trace(P)))
  key=(n,m,g,tuple(key));_,q=shortest(n,E,s);val=sum(x*x for x in q);tested+=1
  for old in buckets.get(key,[]):
   if old[0]==val:continue
   oldB=old[3].astype(object);newB=B.astype(object);po=np.eye(2*m,dtype=object);pn=po.copy()
   for _ in range(2*m):
    po=po@oldB;pn=pn@newB
    if np.trace(po)!=np.trace(pn):break
   else:
    print('FOUND',n,m,g,'a',old[:3],'b',(val,E,s),'tested',tested,flush=True);raise SystemExit
  # dedup same graph zeta approximate? keep all
  buckets.setdefault(key,[]).append((val,E,s,B))
print('none',tested)
