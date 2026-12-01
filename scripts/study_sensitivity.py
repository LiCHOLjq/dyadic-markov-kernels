"""Frozen 64-instance size/order sensitivity sweep; original evidence is read-only."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
if hasattr(os, "sched_getaffinity"):
    available = sorted(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {available[0]})
import argparse
from collections import deque
from datetime import datetime, timezone
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
import gzip
import json
import platform
import time
import numpy as np
import scipy
from scipy.optimize import milp, Bounds, LinearConstraint

SOURCES = ["ca-GrQc.txt.gz", "facebook_combined.txt.gz", "p2p-Gnutella06.txt.gz", "wiki-Vote.txt.gz"]
SIZES = [10, 18]
SALTS = ["A", "B"]
from priority import rank as priority_rank
LIMIT = 10.0

def bits(x): return (int(x)-1).bit_length()
def digest(path): return sha256(Path(path).read_bytes()).hexdigest()
def key(*a): return sha256(b"/".join(x if isinstance(x, bytes) else str(x).encode() for x in a)).digest()

def load_graph(path):
    graph = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"): continue
            u, v = map(int, line.split()[:2])
            if u != v:
                graph.setdefault(u, set()).add(v)
                graph.setdefault(v, set()).add(u)
    return graph

def extract(graph, name, size, count, salt=""):
    if salt and (size not in SIZES or count!=4):raise ValueError("Unsupported fixed-priority setting")
    def order(*ids):return priority_rank(name,salt,*ids) if salt else key(name,*ids)
    used = set(); out = []
    for anchor in sorted(graph, key=lambda v: order(v)):
        if anchor in used: continue
        queue = deque([anchor]); seen = {anchor}; nodes = []
        while queue and len(nodes) < size:
            v = queue.popleft(); nodes.append(v)
            for u in sorted(graph[v], key=lambda u: order(anchor, u)):
                if u not in used and u not in seen:
                    seen.add(u); queue.append(u)
        if len(nodes) < size: continue
        used.update(nodes)
        edges = [(i,j) for i,u in enumerate(nodes) for j,v in enumerate(nodes) if i<j and v in graph[u]]
        out.append((nodes, edges))
        if len(out) == count: break
    return out

def structural(n, edges):
    adj = [[] for _ in range(n)]
    for u,v in edges: adj[u].append(v); adj[v].append(u)
    d = list(map(len, adj)); disc = [-1]*n; low = [-1]*n; timer = [0]; bridges = []
    def visit(u, parent):
        disc[u] = low[u] = timer[0]; timer[0] += 1
        for v in adj[u]:
            if v == parent: continue
            if disc[v] < 0:
                visit(v,u); low[u] = min(low[u],low[v])
                if low[v] > disc[u]: bridges.append(tuple(sorted((u,v))))
            else: low[u] = min(low[u],disc[v])
    visit(0,-1); assert all(v>=0 for v in disc)
    bridge_set = set(bridges)
    R = [0]*n; L = [0]*n
    for u,v in edges:
        q = gcd(d[u],d[v]); R[u] += d[v]//q; R[v] += d[u]//q
        if tuple(sorted((u,v))) in bridge_set:
            L[u] += d[v]//q; L[v] += d[u]//q
        else: L[u] += 1; L[v] += 1
    return dict(n=n,m=len(edges),degrees=d,max_degree=max(d),cycle_rank=len(edges)-n+1,
                bridges=sorted(bridges),bridge_count=len(bridges),reversible_rows=R,max_R=max(R),
                bridge_rows=L,max_L=max(L),row_lower_bits=bits(max(d)),bridge_lower_bits=bits(max(L)),
                reversible_bits=bits(max(R)))

def exact_check(info, edges, arcs, nums, width):
    n=info["n"]; d=info["degrees"]; M=1<<width; edge_set={tuple(sorted(e)) for e in edges}
    K=[[0]*n for _ in range(n)]
    for (u,v),k in zip(arcs,nums):
        if k < int(u!=v) or k > M: return None
        if u!=v and tuple(sorted((u,v))) not in edge_set: return None
        K[u][v]=k
    if any(sum(row)!=M for row in K): return None
    if any(sum(d[u]*K[u][v] for u in range(n))!=M*d[v] for v in range(n)): return None
    Z=sum(d)
    H=sum(Fraction(d[u]*K[u][u],Z*M) for u in range(n))
    D=sum(Fraction(d[u],2*Z)*abs(Fraction(K[u][v],M)-(Fraction(1,d[u]) if u!=v and tuple(sorted((u,v))) in edge_set else 0)) for u in range(n) for v in range(n))
    return {"holding_exact":str(H),"tv_exact":str(D),"holding":float(H),"weighted_tv":float(D)}

def reversible(info, edges):
    M=1<<info["reversible_bits"]; d=info["degrees"]; n=len(d); K={}
    for u,v in edges:
        q=gcd(d[u],d[v]); K[u,v]=d[v]//q; K[v,u]=d[u]//q
    for u in range(n): K[u,u]=M-info["reversible_rows"][u]
    arcs=sorted(K); return arcs,[K[a] for a in arcs]

def finite(value):
    if value is None: return None
    if isinstance(value,(int,np.integer)): return int(value)
    return float(value) if np.isfinite(value) else None

def solve(info,edges):
    n=info["n"];d=info["degrees"]
    arcs=sorted([(u,v) for a,b in edges for u,v in ((a,b),(b,a))]+[(v,v) for v in range(n)])
    A=np.zeros((2*n,len(arcs)))
    for j,(u,v) in enumerate(arcs): A[u,j]=1; A[n+v,j]=d[u]
    lower=[int(u!=v) for u,v in arcs]; cost=[d[u] if u==v else 0 for u,v in arcs]
    attempts=[]; accepted=None
    for width in range(info["row_lower_bits"],info["reversible_bits"]+1):
        M=1<<width; rhs=np.array([M]*n+[M*x for x in d]); start=time.perf_counter()
        fit=milp(cost,integrality=np.ones(len(arcs)),bounds=Bounds(lower,M),constraints=LinearConstraint(A,rhs,rhs),options={"time_limit":LIMIT,"mip_rel_gap":0})
        elapsed=time.perf_counter()-start
        nums=None if fit.x is None else [round(x) for x in fit.x]
        check=None if nums is None else exact_check(info,edges,arcs,nums,width)
        attempts.append(dict(bits=width,wall_seconds=elapsed,status=int(fit.status),message=str(fit.message),
                             mip_gap=finite(getattr(fit,"mip_gap",None)),mip_dual_bound=finite(getattr(fit,"mip_dual_bound",None)),
                             mip_node_count=finite(getattr(fit,"mip_node_count",None)),objective=finite(getattr(fit,"fun",None)),
                             exact_witness_accepted=check is not None))
        if check is not None:
            accepted=dict(arcs=arcs,numerators=nums,feasible_bits=width,origin="milp",holding_optimality="numerical_solver" if fit.status==0 else "not_certified",**check)
            break
    if accepted is None:
        arcs,nums=reversible(info,edges); width=info["reversible_bits"]
        check=exact_check(info,edges,arcs,nums,width); assert check is not None
        accepted=dict(arcs=arcs,numerators=nums,feasible_bits=width,origin="reversible_fallback",holding_optimality="not_certified",**check)
    accepted.update(attempts=attempts,solver_wall_seconds=sum(a["wall_seconds"] for a in attempts),
                    reliable_lower_bits=info["bridge_lower_bits"],row_optimal=accepted["feasible_bits"]==info["row_lower_bits"],
                    bridge_optimal=accepted["feasible_bits"]==info["bridge_lower_bits"],saved_bits=info["reversible_bits"]-accepted["feasible_bits"])
    return accepted

def write(path,data):
    Path(path).write_text(json.dumps(data,indent=2,allow_nan=False),encoding="utf8")

def main():
    parser=argparse.ArgumentParser(); parser.add_argument("--inputs",type=Path,required=True);parser.add_argument("--primary",type=Path,required=True)
    parser.add_argument("--protocol",type=Path,default=Path("protocol.md"));parser.add_argument("--output",type=Path,default=Path("results.json"));args=parser.parse_args()
    start=time.perf_counter();primary=json.loads(args.primary.read_bytes());graphs={s:load_graph(args.inputs/s) for s in SOURCES}
    metadata=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,system=platform.system(),machine=platform.machine(),
                  affinity=list(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else None,
                  thread_environment={k:os.environ[k] for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS")})
    cpuinfo=Path("/proc/cpuinfo")
    if cpuinfo.exists(): metadata["cpu_model"]=next((l.split(":",1)[1].strip() for l in cpuinfo.read_text().splitlines() if l.startswith("model name")),None)
    out=dict(status="running",started_utc=datetime.now(timezone.utc).isoformat(),environment=metadata,
             source_sha256=digest(__file__),protocol_sha256=digest(args.protocol),primary_sha256=digest(args.primary),
             input_sha256={s:digest(args.inputs/s) for s in SOURCES},time_limit_per_width=LIMIT,
             planned_cases=64,primary=[],cases=[],extraction_checks={})
    for source in SOURCES:
        original=primary["datasets"][source]["cases"]
        patches=extract(graphs[source],source,14,16)
        assert len(patches)==len(original)==16
        for i,((labels,edges),c) in enumerate(zip(patches,original),1):
            assert labels==c["labels"] and [list(e) for e in edges]==c["edges"]
            info=structural(14,edges);check=exact_check(info,edges,c["arcs"],c["numerators"],c["stationary_bits"]);assert check
            out["primary"].append(dict(source=source,patch=i,**info,feasible_bits=c["stationary_bits"],saved_bits=c["reversible_bits"]-c["stationary_bits"],
                                       row_optimal=c["stationary_bits"]==info["row_lower_bits"],bridge_optimal=c["stationary_bits"]==info["bridge_lower_bits"],**check))
        out["extraction_checks"][source]="all 16 original labels and induced edge lists match"
    write(args.output,out)
    for size in SIZES:
        for salt in SALTS:
            for source in SOURCES:
                patches=extract(graphs[source],source,size,4,salt)
                assert len(patches)==4, "Protocol shortfall; retain partial result and investigate without resampling"
                for i,(labels,edges) in enumerate(patches,1):
                    info=structural(size,edges);sol=solve(info,edges)
                    out["cases"].append(dict(source=source,size=size,salt=salt,patch=i,labels=labels,edges=edges,**info,**sol))
                    write(args.output,out)
                    print(source,size,salt,i,"bounds",sol["reliable_lower_bits"],sol["feasible_bits"],"saved",sol["saved_bits"],"seconds",round(sol["solver_wall_seconds"],4),flush=True)
    out.update(status="complete",completed_utc=datetime.now(timezone.utc).isoformat(),total_wall_seconds=time.perf_counter()-start)
    write(args.output,out)

if __name__=="__main__": main()
