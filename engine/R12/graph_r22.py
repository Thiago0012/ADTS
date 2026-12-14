"""Exact minimax over the *observed, verified* finite graph. No global PES claim."""
import heapq,math
from search_r9 import rank_graph as enumerate_paths,K

def bottleneck(nodes,edges,start,end):
    adj=[[] for _ in nodes]
    for i,e in enumerate(edges):
        a,b=e['ends'];w=float(e['E']);
        if not math.isfinite(w) or a==b:raise ValueError('Invalid graph edge')
        adj[a].append((b,w,i));adj[b].append((a,w,i))
    cost={start:-math.inf};prev={};heap=[(-math.inf,start)]
    while heap:
        c,u=heapq.heappop(heap)
        if c!=cost[u]:continue
        if u==end:
            route=[u];path=[]
            while u!=start:u,i=prev[u];route.append(u);path.append(i)
            return dict(nodes=route[::-1],edges=path[::-1],max_TS_E=c,barrier_kcal=(c-nodes[start]['E'])*K)
        for v,w,i in adj[u]:
            t=max(c,w)
            if t<cost.get(v,math.inf):cost[v]=t;prev[v]=(u,i);heapq.heappush(heap,(t,v))
    return None

def rank_graph(nodes,edges,start,end,max_paths=10000):
    r=enumerate_paths(nodes,edges,start,end,max_paths);r['lowest']=bottleneck(nodes,edges,start,end);r['lowest_scope']='exact minimax on observed graph, independent of enumeration truncation';return r
