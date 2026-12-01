"""Enumerate complete small kernels independently of the numerical optimizer."""
from itertools import combinations, product
from math import gcd
from pathlib import Path
import json
import argparse


def compositions(total, count):
    if count==1:
        yield (total,)
    else:
        for first in range(total+1):
            for rest in compositions(total-first,count-1):
                yield (first,)+rest


def brute(n, edges, width):
    d=[sum(v in e for e in edges) for v in range(n)]
    choices=[];M=1<<width
    for u in range(n):
        nbrs=[v for v in range(n) if tuple(sorted((u,v))) in edges]
        rows=[]
        for x in compositions(M-len(nbrs),len(nbrs)+1):
            row=[0]*n;row[u]=x[-1]
            for v,k in zip(nbrs,x):row[v]=k+1
            rows.append(row)
        choices.append(rows)
    count=0
    for matrix in product(*choices):
        count+=1
        if all(sum(d[u]*matrix[u][v] for u in range(n))==M*d[v] for v in range(n)):
            return matrix,count
    return None,count


def main():
    records=[];separation=None
    for n in range(2,5):
        es=list(combinations(range(n),2))
        for mask in range(1,1<<len(es)):
            edges=[e for j,e in enumerate(es) if mask>>j&1]
            seen={0}
            for _ in range(n):
                seen|={v for u,v in edges if u in seen}|{u for u,v in edges if v in seen}
            if len(seen)<n:continue
            d=[sum(u in e for e in edges) for u in range(n)]
            requirements=[sum(d[v]//gcd(d[u],d[v]) for v in range(n) if tuple(sorted((u,v))) in edges) for u in range(n)]
            result={"row_lower_bits":(max(d)-1).bit_length(),"reversible_bits":(max(requirements)-1).bit_length()};checks=0
            for width in range(result["row_lower_bits"],result["reversible_bits"]+1):
                witness,trials=brute(n,edges,width);checks+=trials
                if witness is not None:break
            assert witness is not None
            row=dict(vertices=n,edges=edges,reversible_bits=result["reversible_bits"],
                     stationary_bits=width,checked_kernels=checks)
            records.append(row)
            if separation is None and width<result["reversible_bits"]:
                separation={**row,"numerators":witness}
    out=dict(graphs=len(records),checked_kernels=sum(r["checked_kernels"] for r in records),
             first_separation=separation,records=records)
    parser=argparse.ArgumentParser();parser.add_argument("--output",type=Path,required=True);args=parser.parse_args()
    args.output.write_text(json.dumps(out,indent=1),encoding="utf8")
    print({k:v for k,v in out.items() if k!="records"})


if __name__=="__main__":
    main()
