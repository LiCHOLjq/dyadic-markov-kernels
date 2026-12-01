"""Independent integer verification and rowwise quantization control."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
import gzip
import json
import sys

HERE=Path(__file__).resolve().parent


def inspect(path):
    data=json.loads(path.read_bytes()); totals=[]; records={}
    for name,ds in data["datasets"].items():
        raw=HERE/"inputs"/name
        assert sha256(raw.read_bytes()).hexdigest()==ds["sha256"]
        g=set()
        with gzip.open(raw,"rt") as f:
            for line in f:
                if line.startswith("#") or not line.strip():continue
                u,v=map(int,line.split()[:2])
                if u!=v:g.add(tuple(sorted((u,v))))
        out=[];seen=set()
        for r in ds["cases"]:
            labels=r["labels"];n=len(labels);assert not seen.intersection(labels);seen.update(labels)
            edges=[(u,v) for u in range(n) for v in range(u+1,n) if tuple(sorted((labels[u],labels[v]))) in g]
            assert edges==list(map(tuple,r["edges"]))
            degrees=Counter(v for e in edges for v in e);d=[degrees[v] for v in range(n)]
            assert d==r["degrees"] and min(d)>0
            support={x for u,v in edges for x in ((u,v),(v,u))}|{(v,v) for v in range(n)}
            a={tuple(e):x for e,x in zip(r["arcs"],r["numerators"],strict=True)}
            assert set(a)==support and len(a)==len(r["arcs"])
            assert all(type(x) is int and x>=int(u!=v) for (u,v),x in a.items())
            M=1<<r["stationary_bits"]
            assert all(sum(x for (u,v),x in a.items() if u==i)==M for i in range(n))
            assert all(sum(d[u]*x for (u,v),x in a.items() if v==i)==M*d[i] for i in range(n))
            need=[sum(d[v]//gcd(d[u],d[v]) for v in range(n) if (u,v) in support and u!=v) for u in range(n)]
            br=(max(need)-1).bit_length()
            assert need==r["required_reversible_numerators"] and br==r["reversible_bits"]
            Mr=1<<br
            rev={(u,v):d[v]//gcd(d[u],d[v]) for u,v in support if u!=v}
            for u in range(n):rev[u,u]=Mr-need[u]
            assert min(rev.values())>=0
            assert all(d[u]*rev[u,v]==d[v]*rev[v,u] for u,v in rev)
            assert max(need)>Mr//2 or br==0
            lo=(max(d)-1).bit_length()
            assert lo==r["row_lower_bits"] and (lo==r["stationary_bits"])==r["minimality_certified_by_rows"]
            # Largest remainder for simple-walk rows at the same denominator.
            rounded={}
            for u in range(n):
                nbrs=sorted(v for v in range(n) if (u,v) in support and u!=v)
                q,rem=divmod(M,len(nbrs))
                for j,v in enumerate(nbrs):rounded[u,v]=q+int(j<rem)
            residual=[sum(d[u]*x for (u,v),x in rounded.items() if v==i)-M*d[i] for i in range(n)]
            holding=Fraction(sum(d[u]*x for (u,v),x in a.items() if u==v),sum(d)*M)
            tv=sum((Fraction(d[u],sum(d))*abs(Fraction(x,M)-(Fraction(1,d[u]) if u!=v else 0))
                    for (u,v),x in a.items()),Fraction(0))/2
            out.append(dict(saved_bits=br-r["stationary_bits"],row_bound_attained=lo==r["stationary_bits"],
                            holding=str(holding),weighted_tv=str(tv),
                            rounded_stationarity=not any(residual),rounded_residual_l1=sum(map(abs,residual)),
                            reversible_construction=sorted([u,v,x] for (u,v),x in rev.items())))
        records[name]=out;totals.extend(out)
    return dict(reference_sha256=sha256(path.read_bytes()).hexdigest(),cases=len(totals),
                bit_savings=sum(r["saved_bits"]>0 for r in totals),
                row_bound_attained=sum(r["row_bound_attained"] for r in totals),
                row_rounding_breaks_stationarity=sum(not r["rounded_stationarity"] for r in totals),
                datasets=records)


if __name__=="__main__":
    source=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"results.json"
    result=inspect(source)
    output=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/"audit.json"
    output.write_text(json.dumps(result,indent=1),encoding="utf8")
    print({k:v for k,v in result.items() if k!="datasets"})
