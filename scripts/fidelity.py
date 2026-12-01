"""Minimize one-step TV at the archived width and holding mass, on all 64 patches.

Run from any directory. Writes JSON to the specified new path. If a solve stops
early, retain the best verified witness among its incumbent and the original.
"""
import argparse
import hashlib
import json
import platform
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


def diagnostics(k, arcs, d, m):
    """Exact verification and direct (absolute-deviation) definition of D."""
    n = len(d)
    rows, columns = [0]*n, [0]*n
    holding = deviation = 0
    for (u, v), x in zip(arcs, k, strict=True):
        assert isinstance(x, int) and x >= int(u != v)
        rows[u] += x
        columns[v] += d[u]*x
        holding += int(u == v)*d[u]*x
        deviation += abs(d[u]*x - int(u != v)*m)
    assert rows == [m]*n and columns == [m*di for di in d]
    return holding, Fraction(deviation, 2*m*sum(d))


def optimize(row, cap):
    arcs = list(map(tuple, row['arcs']))
    d, initial = row['degrees'], row['numerators']
    m = 1 << row['stationary_bits']
    n, n_arcs = len(d), len(arcs)
    original_h, original_d = diagnostics(initial, arcs, d, m)
    off = [(i, u) for i,(u,v) in enumerate(arcs) if u != v]
    n_off = len(off)
    a = lil_matrix((2*n+1+n_off, n_arcs+n_off))
    for i,(u,v) in enumerate(arcs):
        a[u,i] = 1
        a[n+v,i] = d[u]
        if u == v:
            a[2*n,i] = d[u]
    for j,(i,u) in enumerate(off):
        a[2*n+1+j,i] = d[u]
        a[2*n+1+j,n_arcs+j] = 1
    # For each directed edge, z >= max(0, M-d[u]*k); sum(z)/(M*sum(d)) is D.
    eq = [m]*n + [m*x for x in d] + [original_h]
    bounds = Bounds([int(u!=v) for u,v in arcs]+[0]*n_off, m)
    started = time.perf_counter()
    res = milp([0]*n_arcs+[1]*n_off, integrality=[1]*n_arcs+[0]*n_off,
               bounds=bounds, constraints=LinearConstraint(a.tocsr(),eq+[m]*n_off,eq+[np.inf]*n_off),
               options={'time_limit':cap,'mip_rel_gap':0})
    elapsed = time.perf_counter()-started
    best, best_d = initial, original_d
    if res.x is not None:
        candidate = [int(round(x)) for x in res.x[:n_arcs]]
        holding, tv = diagnostics(candidate, arcs, d, m)
        assert holding == original_h
        if res.status == 0:
            assert tv <= original_d and abs(res.fun-float(tv*m*sum(d))) < 1e-5
        if tv <= best_d:
            best, best_d = candidate, tv
    assert res.status != 2, 'Frozen feasible numerator vector contradicts infeasibility.'
    return {'width':row['stationary_bits'],'holding':str(Fraction(original_h,m*sum(d))),
            'original_D':str(original_d),'attained_D':str(best_d),'numerators':best,
            'solver_status':int(res.status),'solver_message':res.message,'seconds':elapsed,
            'dual_bound_scaled':getattr(res,'mip_dual_bound',None),'node_count':getattr(res,'mip_node_count',None)}


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[2]/'artifact'/'results.json')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=3.0)
    args=parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new output path.')
    raw=args.input.read_bytes()
    result={'input_sha256':hashlib.sha256(raw).hexdigest(),'time_limit':args.seconds,
            'platform':platform.platform(),'python':platform.python_version(),'scipy':scipy.__version__,
            'numpy':np.__version__,'datasets':{}}
    for source, data in json.loads(raw)['datasets'].items():
        result['datasets'][source]=[optimize(row,args.seconds) for row in data['cases']]
        print(source,len(result['datasets'][source]),flush=True)
    args.output.write_text(json.dumps(result,indent=1),encoding='utf-8')
