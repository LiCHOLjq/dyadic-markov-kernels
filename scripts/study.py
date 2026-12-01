"""Stationary dyadic kernels with and without detailed balance."""
from hashlib import sha256
from math import gcd
from pathlib import Path
from collections import deque
import gzip
import json
import time
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint

HERE=Path(__file__).resolve().parent


def key(*args):
    return sha256("/".join(map(str,args)).encode()).digest()


def read(path):
    g={}
    with gzip.open(path,"rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):continue
            u,v=map(int,line.split()[:2])
            if u!=v:
                g.setdefault(u,set()).add(v)
                g.setdefault(v,set()).add(u)
    return g


def patches(g,name):
    used=set(); answer=[]
    for anchor in sorted(g,key=lambda v:key(name,v)):
        if anchor in used:continue
        queue=deque([anchor]);seen={anchor};nodes=[]
        while queue and len(nodes)<14:
            v=queue.popleft();nodes.append(v)
            for u in sorted(g[v],key=lambda u:key(name,anchor,u)):
                if u not in used and u not in seen:
                    seen.add(u);queue.append(u)
        if len(nodes)<14:continue
        used.update(nodes)
        es=[(i,j) for i,u in enumerate(nodes) for j,v in enumerate(nodes) if i<j and v in g[u]]
        answer.append((nodes,es))
        if len(answer)==16:break
    return answer


def bits(value):
    return (int(value)-1).bit_length()


def solve(n,edges):
    deg=[0]*n
    for u,v in edges:deg[u]+=1;deg[v]+=1
    needs=[0]*n
    for u,v in edges:
        q=gcd(deg[u],deg[v])
        needs[u]+=deg[v]//q;needs[v]+=deg[u]//q
    low=bits(max(deg)); reversible=bits(max(needs))
    arcs=sorted([(u,v) for a,b in edges for u,v in ((a,b),(b,a))]+[(v,v) for v in range(n)])
    A=np.zeros((2*n,len(arcs)))
    for i,(u,v) in enumerate(arcs):
        A[u,i]=1;A[n+v,i]=deg[u]
    lb=[int(u!=v) for u,v in arcs]
    cost=[deg[u] if u==v else 0 for u,v in arcs]
    attempts=[]
    for width in range(low,reversible+1):
        M=1<<width
        rhs=np.array([M]*n+[d*M for d in deg])
        fit=milp(cost,integrality=np.ones(len(arcs)),bounds=Bounds(lb,M),
                 constraints=LinearConstraint(A,rhs,rhs),
                 options={"time_limit":30,"mip_rel_gap":0})
        attempts.append(dict(bits=width,status=int(fit.status),message=fit.message))
        if fit.x is None:continue
        nums=[round(x) for x in fit.x]
        assert all(x>=m for x,m in zip(nums,lb))
        assert all(sum(x for (u,v),x in zip(arcs,nums) if u==i)==M for i in range(n))
        assert all(sum(deg[u]*x for (u,v),x in zip(arcs,nums) if v==i)==deg[i]*M for i in range(n))
        holding=sum(deg[u]*x for (u,v),x in zip(arcs,nums) if u==v)/(sum(deg)*M)
        distortion=sum(deg[u]*abs(x/M-(1/deg[u] if u!=v else 0))
                       for (u,v),x in zip(arcs,nums))/(2*sum(deg))
        return dict(degrees=deg,required_reversible_numerators=needs,row_lower_bits=low,
                    reversible_bits=reversible,stationary_bits=width,
                    minimality_certified_by_rows=(width==low),arcs=arcs,numerators=nums,
                    holding=holding,stationary_weighted_tv=distortion,attempts=attempts)
    raise RuntimeError("The explicit reversible feasible bound was not found")


def main():
    start=time.perf_counter();out={"datasets":{}}
    for path in sorted((HERE/"inputs").glob("*.gz")):
        rows=[]
        for labels,edges in patches(read(path),path.name):
            rows.append(dict(labels=labels,edges=edges,**solve(len(labels),edges)))
        out["datasets"][path.name]=dict(sha256=sha256(path.read_bytes()).hexdigest(),cases=rows)
        print(path.name,len(rows),sum(r["reversible_bits"]>r["stationary_bits"] for r in rows),
              sum(r["minimality_certified_by_rows"] for r in rows),flush=True)
        (HERE/"results.json").write_text(json.dumps(out,indent=1),encoding="utf8")
    out["seconds"]=time.perf_counter()-start
    (HERE/"results.json").write_text(json.dumps(out,indent=1),encoding="utf8")


if __name__=="__main__":
    main()
