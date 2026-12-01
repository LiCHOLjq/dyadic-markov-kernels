"""Independent standard-library-only audit; does not import the study or solver."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path
from statistics import median

PRIORITY_FOLDER=Path(__file__).resolve().parent
if not (PRIORITY_FOLDER/'priorities.json').exists():PRIORITY_FOLDER=PRIORITY_FOLDER.parent/'config'
PRIORITY_MANIFEST=json.loads((PRIORITY_FOLDER/'priorities.json').read_bytes())
PRIORITY_RAW=(PRIORITY_FOLDER/PRIORITY_MANIFEST['file']).read_bytes()
assert hashlib.sha256(PRIORITY_RAW).hexdigest()==PRIORITY_MANIFEST['sha256']
PRIORITIES=json.loads(gzip.decompress(PRIORITY_RAW))

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def ceilbits(x):
    b=0
    while 2**b<x: b+=1
    return b

def graph_from_archive(p):
    links={}
    with gzip.open(p,"rt") as f:
        for row in f:
            if row.startswith("#") or not row.strip(): continue
            u,v=map(int,row.split()[:2])
            if u==v: continue
            links.setdefault(u,set()).add(v);links.setdefault(v,set()).add(u)
    return links

def pick(links,name,n,count,salt=""):
    if salt and (n not in (10,18) or count!=4):raise ValueError('Unsupported fixed-priority setting')
    def rank(*ids):
        if not salt:return hashlib.sha256('/'.join(map(str,(name,*ids))).encode()).digest()
        domain='anchor' if len(ids)==1 else 'neighbor'
        token=hashlib.sha256(json.dumps([name,domain,*ids],separators=(',',':')).encode()).hexdigest()
        return PRIORITIES[salt][name][domain][token]
    occupied=set(); patches=[]
    for a in sorted(links,key=lambda x:rank(x)):
        if a in occupied:continue
        discovered={a};frontier=[a];position=0;chosen=[]
        while position<len(frontier) and len(chosen)<n:
            u=frontier[position];position+=1;chosen.append(u)
            for v in sorted(links[u],key=lambda x:rank(a,x)):
                if v in occupied or v in discovered:continue
                frontier.append(v);discovered.add(v)
        if len(chosen)!=n:continue
        occupied.update(chosen)
        edges=[[i,j] for i,j in itertools.combinations(range(n),2) if chosen[j] in links[chosen[i]]]
        patches.append((chosen,edges))
        if len(patches)==count:return patches
    return patches

def check_case(c,labels,edges):
    assert c["labels"]==labels and c["edges"]==edges
    n=len(labels);adj=[set() for _ in labels]
    for u,v in edges:adj[u].add(v);adj[v].add(u)
    deg=list(map(len,adj));bridges=[]
    for u,v in edges:
        seen={u};todo=[u]
        while todo:
            a=todo.pop()
            for b in adj[a]:
                if (a==u and b==v) or (a==v and b==u):continue
                if b not in seen:seen.add(b);todo.append(b)
        if v not in seen:bridges.append([u,v])
    R=[sum(deg[v]//math.gcd(deg[u],deg[v]) for v in adj[u]) for u in range(n)]
    bs={tuple(e) for e in bridges}
    L=[sum(deg[v]//math.gcd(deg[u],deg[v]) if tuple(sorted((u,v))) in bs else 1 for v in adj[u]) for u in range(n)]
    row=ceilbits(max(deg));bridge=ceilbits(max(L));rev=ceilbits(max(R))
    width=c.get("feasible_bits",c.get("stationary_bits"));M=2**width
    arcs=[tuple(e) for e in c["arcs"]];nums=c["numerators"]
    expected={(u,v) for u in range(n) for v in adj[u]}|{(u,u) for u in range(n)}
    assert len(arcs)==len(set(arcs))==len(nums) and set(arcs)==expected
    K=dict(zip(arcs,nums));assert all(isinstance(k,int) and int(u!=v)<=k<=M for (u,v),k in K.items())
    assert all(sum(K.get((u,v),0) for v in range(n))==M for u in range(n))
    assert all(sum(deg[u]*K.get((u,v),0) for u in range(n))==M*deg[v] for v in range(n))
    Mr=2**rev;KR={(u,v):deg[v]//math.gcd(deg[u],deg[v]) for u in range(n) for v in adj[u]}
    KR.update({(u,u):Mr-R[u] for u in range(n)})
    assert all(k>=int(u!=v) for (u,v),k in KR.items())
    assert all(deg[u]*KR.get((u,v),0)==deg[v]*KR.get((v,u),0) for u in range(n) for v in range(n))
    assert all(sum(KR.get((u,v),0) for v in range(n))==Mr for u in range(n))
    Z=sum(deg)
    H=sum(Fraction(deg[u]*K[u,u],Z*M) for u in range(n))
    D=sum(Fraction(deg[u],2*Z)*abs(Fraction(K.get((u,v),0),M)-(Fraction(1,deg[u]) if v in adj[u] else 0)) for u in range(n) for v in range(n))
    answer=dict(n=n,m=len(edges),max_degree=max(deg),cycle_rank=len(edges)-n+1,bridge_count=len(bridges),
                max_R=max(R),max_L=max(L),row_lower_bits=row,bridge_lower_bits=bridge,reversible_bits=rev,
                feasible_bits=width,saved_bits=rev-width,row_optimal=width==row,bridge_optimal=width==bridge,
                holding_exact=str(H),tv_exact=str(D),holding=float(H),weighted_tv=float(D))
    assert row<=bridge<=width<=rev
    assert c["degrees"]==deg
    if "holding_exact" in c: assert Fraction(c["holding_exact"])==H and Fraction(c["tv_exact"])==D
    if "n" in c:
        for k in answer:
            if k in c:assert answer[k]==c[k],(k,answer[k],c[k])
        assert c["bridges"]==bridges and c["reversible_rows"]==R and c["bridge_rows"]==L
    return answer

def summarize(cases):
    return dict(n=len(cases),strict_savings=sum(c["saved_bits"]>0 for c in cases),row_optima=sum(c["row_optimal"] for c in cases),
                bridge_optima=sum(c["bridge_optimal"] for c in cases),median_saved=median(c["saved_bits"] for c in cases),
                median_H=median(Fraction(c["holding_exact"]) for c in cases).__float__(),median_D=median(Fraction(c["tv_exact"]) for c in cases).__float__())

def main():
    p=argparse.ArgumentParser();p.add_argument("--inputs",type=Path,required=True);p.add_argument("--primary",type=Path,required=True)
    p.add_argument("--results",type=Path,default=Path("results.json"));p.add_argument("--output",type=Path,default=Path("audit.json"));a=p.parse_args()
    result=json.loads(a.results.read_bytes());primary=json.loads(a.primary.read_bytes());assert result["status"]=="complete"
    assert sha(a.primary)==result["primary_sha256"]
    sources=list(result["input_sha256"]);graphs={}
    for source in sources:
        assert sha(a.inputs/source)==result["input_sha256"][source];graphs[source]=graph_from_archive(a.inputs/source)
    primary_rows=[];new_rows=[];vertex_sets={};overlaps=[]
    for source in sources:
        orig=primary["datasets"][source]["cases"];patches=pick(graphs[source],source,14,16);assert len(patches)==16
        stored=[c for c in result["primary"] if c["source"]==source]
        for i,(c,(labels,edges)) in enumerate(zip(orig,patches),1):
            checked=check_case(c,labels,edges)
            for k,v in checked.items():assert stored[i-1][k]==v
            primary_rows.append(dict(source=source,patch=i,**checked))
        vertex_sets[source,"original14"]={v for c in orig for v in c["labels"]}
    for size in (10,18):
        for salt in ("A","B"):
            for source in sources:
                rows=[c for c in result["cases"] if c["source"]==source and c["size"]==size and c["salt"]==salt]
                patches=pick(graphs[source],source,size,4,salt);assert len(rows)==len(patches)==4
                used=set()
                for i,(c,(labels,edges)) in enumerate(zip(rows,patches),1):
                    assert c["patch"]==i and not (used&set(labels));used.update(labels)
                    checked=check_case(c,labels,edges)
                    accepted=[x for x in c["attempts"] if x["exact_witness_accepted"]]
                    if c["origin"]=="milp":assert len(accepted)==1 and accepted[0]["bits"]==checked["feasible_bits"]
                    else:assert c["origin"]=="reversible_fallback" and checked["feasible_bits"]==checked["reversible_bits"]
                    new_rows.append(dict(source=source,size=size,salt=salt,patch=i,**checked))
                vertex_sets[source,f"{size}/{salt[-1]}"]=used
    for source in sources:
        names=[name for s,name in vertex_sets if s==source]
        for x,y in itertools.combinations(names,2):
            X=vertex_sets[source,x];Y=vertex_sets[source,y]
            overlaps.append(dict(source=source,cell_a=x,cell_b=y,shared_vertices=len(X&Y),union_vertices=len(X|Y),jaccard=len(X&Y)/len(X|Y)))
    attempts=[z for c in result["cases"] for z in c["attempts"]]
    report=dict(status="all_checks_passed",verifier_sha256=sha(__file__),results_sha256=sha(a.results),
                primary_summary=summarize(primary_rows),supplement_summary=summarize(new_rows),primary=primary_rows,cases=new_rows,
                cells=[dict(source=s,size=n,salt=t,**summarize([c for c in new_rows if c["source"]==s and c["size"]==n and c["salt"]==t])) for n in (10,18) for t in ("A","B") for s in sources],
                overlap_across_cells=overlaps,
                attempts=dict(count=len(attempts),status_counts={str(status):sum(z["status"]==status for z in attempts) for status in sorted(set(z["status"] for z in attempts))},
                              total_solver_seconds=sum(z["wall_seconds"] for z in attempts),median_attempt_seconds=median(z["wall_seconds"] for z in attempts),max_attempt_seconds=max(z["wall_seconds"] for z in attempts),
                              fallback_count=sum(c["origin"]=="reversible_fallback" for c in result["cases"])))
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
    for name,rows in (("primary_structure.csv",primary_rows),("supplement_cases.csv",new_rows),("cell_summary.csv",report["cells"]),("overlap_across_cells.csv",overlaps)):
        with (a.output.parent/name).open("w",encoding="utf8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps({k:report[k] for k in ("status","primary_summary","supplement_summary","attempts")},indent=2))

if __name__=="__main__":main()
