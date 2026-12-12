"""Exact small-graph enumeration, with optional per-graph study.solve comparison.

The default path needs only the standard library. --compare-study imports the
published numerical solver and actually calls it on every enumerated graph.
"""
from itertools import combinations, product
from math import gcd
from pathlib import Path
from hashlib import sha256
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


def enumerate_graphs():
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
    return dict(graphs=len(records),checked_kernels=sum(r["checked_kernels"] for r in records),
                first_separation=separation,records=records)


def compare_reference(actual, reference):
    """Compare graph identities and individual exact results, not just totals."""
    def indexed(rows):
        result={}
        for row in rows:
            key=(row['vertices'],tuple(map(tuple,row['edges'])))
            if key in result:raise ValueError('Duplicate graph in enumeration records')
            result[key]=row
        return result
    left,right=indexed(actual['records']),indexed(reference['records'])
    if left.keys()!=right.keys():raise AssertionError('Archived graph identities differ')
    for key,row in left.items():
        for field in ('stationary_bits','reversible_bits','checked_kernels'):
            if row[field]!=right[key][field]:
                raise AssertionError(('Archived per-graph mismatch',key,field,row[field],right[key][field]))
    for field in ('graphs','checked_kernels','first_separation'):
        # Normalize tuples from enumeration to the archive's JSON arrays.
        if json.loads(json.dumps(actual[field]))!=reference[field]:
            raise AssertionError(('Archived enumeration mismatch',field))
    return {'status':'matched','graphs_compared':len(left),'per_graph_fields':
            ['vertices','edges','stationary_bits','reversible_bits','checked_kernels']}


def verify_solver_witness(n, edges, result):
    """Check the returned matrix using integers, independently of study.solve."""
    width=result['stationary_bits']
    if type(width) is not int or width<0:raise ValueError('Invalid solver width')
    M=1<<width
    d=[sum(u in e for e in edges) for u in range(n)]
    arcs=list(map(tuple,result['arcs']));nums=result['numerators']
    support={(u,u) for u in range(n)}|{a for u,v in edges for a in ((u,v),(v,u))}
    if len(arcs)!=len(nums) or len(arcs)!=len(set(arcs)) or set(arcs)!=support:
        raise ValueError('Solver arc list differs from graph support')
    if any(type(k) is not int or not int(u!=v)<=k<=M for (u,v),k in zip(arcs,nums)):
        raise ValueError('Invalid solver numerator')
    K=dict(zip(arcs,nums))
    if any(sum(K.get((u,v),0) for v in range(n))!=M for u in range(n)):
        raise ValueError('Solver row sum failed')
    if any(sum(d[u]*K.get((u,v),0) for u in range(n))!=M*d[v] for v in range(n)):
        raise ValueError('Solver stationarity failed')


def compare_study(records, solve=None):
    solver_info={'solver':'supplied callable (controlled test)'}
    if solve is None:
        from study import solve
        solver_info={'solver':'study.solve','solver_source_sha256':
                     sha256(Path(solve.__code__.co_filename).read_bytes()).hexdigest()}
    comparisons=[]
    for index,row in enumerate(records,1):
        edges=list(map(tuple,row['edges']));n=row['vertices']
        item={'graph_index':index,'vertices':n,'edges':edges,
              'enumerated_stationary_bits':row['stationary_bits'],
              'enumerated_reversible_bits':row['reversible_bits']}
        try:
            result=solve(n,edges)
            verify_solver_witness(n,edges,result)
            item.update(solver_stationary_bits=result['stationary_bits'],
                        solver_reversible_bits=result['reversible_bits'],
                        arcs=result['arcs'],numerators=result['numerators'],
                        attempts=result['attempts'],witness_verified=True)
            if result['stationary_bits']<row['stationary_bits']:
                raise ValueError('Solver witness contradicts the exhaustive minimum')
            if result['reversible_bits']!=row['reversible_bits']:
                raise ValueError('Solver reversible bound differs from exact formula')
            item['status']='matched' if result['stationary_bits']==row['stationary_bits'] else 'feasible_width_gap'
        except Exception as error:
            item.update(status='failed',error=f'{type(error).__name__}: {error}')
        comparisons.append(item)
    failures=sum(r['status']=='failed' for r in comparisons)
    gaps=sum(r['status']=='feasible_width_gap' for r in comparisons)
    return {**solver_info,'status':'failed' if failures else ('differences' if gaps else 'matched'),
            'graphs_compared':len(comparisons),'matched_graphs':len(comparisons)-failures-gaps,
            'feasible_width_gaps':gaps,'failures':failures,
            'interpretation':'Every returned witness is checked exactly. A feasible width gap is reported, not certified optimal.',
            'records':comparisons}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--reference',type=Path,help='Compare every graph with an archived enumeration (standard library only).')
    parser.add_argument('--compare-study',action='store_true',help='Actually call study.solve on every graph (requires NumPy/SciPy).')
    args=parser.parse_args()
    out=enumerate_graphs()
    out['archive_comparison']=compare_reference(out,json.loads(args.reference.read_bytes())) if args.reference else {'status':'not_requested'}
    out['solver_comparison']=compare_study(out['records']) if args.compare_study else {'status':'not_run','graphs_compared':0}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(out,indent=1),encoding="utf8")
    print({k:v for k,v in out.items() if k not in ('records','solver_comparison')})
    print('Solver comparison:',{k:v for k,v in out['solver_comparison'].items() if k!='records'})
    if out['solver_comparison']['status']=='failed':
        raise AssertionError('Small-graph solver comparison failed; see saved per-graph diagnostics')


if __name__=="__main__":
    main()
