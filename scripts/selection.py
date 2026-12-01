"""Deterministic graph reconstruction from separately obtained public inputs."""
from collections import deque
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
import gzip
import json
from priority import rank as priority_rank

def read_graph(path):
    graph={}
    with gzip.open(path,'rt') as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            u,v=map(int,line.split()[:2])
            if u!=v:
                graph.setdefault(u,set()).add(v);graph.setdefault(v,set()).add(u)
    return graph

def extract(graph,name,size,count,ordering=None):
    if ordering is not None and (size not in (10,18) or count!=4):
        raise ValueError('Published sensitivity priorities support only sizes 10/18 and four patches')
    def rank(*values):
        if ordering is not None:return priority_rank(name,ordering,*values)
        return sha256(name.encode()+b'/'+b'/'.join(str(x).encode() for x in values)).digest()
    used=set();out=[]
    for anchor in sorted(graph,key=rank):
        if anchor in used:continue
        todo=deque([anchor]);seen={anchor};nodes=[]
        while todo and len(nodes)<size:
            u=todo.popleft();nodes.append(u)
            for v in sorted(graph[u],key=lambda x:rank(anchor,x)):
                if v not in used and v not in seen:
                    seen.add(v);todo.append(v)
        if len(nodes)<size:continue
        used.update(nodes)
        edges=[[i,j] for i,u in enumerate(nodes) for j,v in enumerate(nodes) if i<j and v in graph[u]]
        out.append((nodes,edges))
        if len(out)==count:break
    if len(out)!=count:raise ValueError('Insufficient patches under the declared protocol')
    return out

def selection_hash(labels,edges):
    return sha256(json.dumps([labels,edges],separators=(',',':')).encode()).hexdigest()

def describe(n,edges):
    adj=[set() for _ in range(n)]
    for u,v in edges:adj[u].add(v);adj[v].add(u)
    degree=list(map(len,adj));bridges=[]
    for u,v in edges:
        seen={u};todo=[u]
        while todo:
            a=todo.pop()
            for b in adj[a]:
                if {a,b}=={u,v}:continue
                if b not in seen:seen.add(b);todo.append(b)
        if v not in seen:bridges.append([u,v])
    bs={tuple(e) for e in bridges}
    R=[sum(degree[v]//gcd(degree[u],degree[v]) for v in adj[u]) for u in range(n)]
    L=[sum(degree[v]//gcd(degree[u],degree[v]) if tuple(sorted((u,v))) in bs else 1 for v in adj[u]) for u in range(n)]
    return dict(n=n,m=len(edges),degrees=degree,max_degree=max(degree),cycle_rank=len(edges)-n+1,bridges=bridges,bridge_count=len(bridges),
                reversible_rows=R,max_R=max(R),bridge_rows=L,max_L=max(L),row_lower_bits=(max(degree)-1).bit_length(),
                bridge_lower_bits=(max(L)-1).bit_length(),reversible_bits=(max(R)-1).bit_length())

def reconstruct(record,labels,edges):
    if selection_hash(labels,edges)!=record['selection_sha256']:
        raise ValueError('Selection fingerprint differs from the archived certificate')
    c=dict(record);info=describe(len(labels),edges)
    for key in ('row_lower_bits','reversible_bits','bridge_lower_bits','max_R','max_L','m','n'):
        if key in c: assert c[key]==info[key]
    c.update(info,labels=labels,edges=edges)
    c['arcs']=sorted({(u,u) for u in range(len(labels))}|{arc for u,v in edges for arc in ((u,v),(v,u))})
    c['required_reversible_numerators']=info['reversible_rows']
    return c

def diagnostics(c):
    d=c['degrees'];n=len(d);width=c.get('feasible_bits',c.get('stationary_bits'));M=2**width;Z=sum(d)
    K=dict(zip(map(tuple,c['arcs']),c['numerators'],strict=True))
    H=Fraction(sum(d[u]*K[u,u] for u in range(n)),Z*M)
    D=sum(Fraction(d[u],2*Z)*abs(Fraction(K.get((u,v),0),M)-(Fraction(1,d[u]) if u!=v and (u,v) in K else 0)) for u in range(n) for v in range(n))
    return dict(holding_exact=str(H),tv_exact=str(D),holding=float(H),weighted_tv=float(D))
