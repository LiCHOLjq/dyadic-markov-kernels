"""Independently audit saved fidelity witnesses using only the standard library.

No optimization is run and no input file is changed. Reconstructs the support
and degree counts from original edge lists and computes full-matrix H and D.
"""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from statistics import median


def matrix_and_diagnostics(case, numerators, M):
    n = len(case['labels'])
    edges = [tuple(e) for e in case['edges']]
    assert len(set(edges)) == len(edges)
    assert all(0 <= u < v < n for u, v in edges)
    d = [sum(u in e for e in edges) for u in range(n)]
    assert d == case['degrees'] and all(x > 0 for x in d)
    support = {(u, u) for u in range(n)}
    support |= {arc for u, v in edges for arc in ((u, v), (v, u))}
    arcs = [tuple(arc) for arc in case['arcs']]
    assert len(arcs) == len(set(arcs)) and set(arcs) == support
    assert len(numerators) == len(arcs)
    K = [[0] * n for _ in range(n)]
    for (u, v), k in zip(arcs, numerators):
        assert type(k) is int and int(u != v) <= k <= M
        K[u][v] = k
    assert all(sum(row) == M for row in K)
    Z = sum(d)
    assert all(sum(d[u] * K[u][v] for u in range(n)) == M * d[v]
               for v in range(n))
    h = sum(d[u] * K[u][u] for u in range(n))
    H = Fraction(h, Z * M)
    D = Fraction(0)
    for u in range(n):
        for v in range(n):
            p0 = Fraction(1, d[u]) if u != v and (u, v) in support else Fraction(0)
            D += Fraction(d[u], 2 * Z) * abs(Fraction(K[u][v], M) - p0)
    deficit = sum(max(0, M - d[u] * K[u][v])
                  for u in range(n) for v in range(n)
                  if u != v and (u, v) in support)
    assert D == Fraction(deficit, Z * M)
    assert 0 <= H <= D <= 1
    positive_diagonal = [u for u in range(n) if K[u][u] > 0]
    return H, D, h, deficit, positive_diagonal


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--artifact', type=Path, default=here.parents[1] / 'artifact')
    parser.add_argument('--results', type=Path, default=here / 'fidelity_results.json')
    parser.add_argument('--output', type=Path, default=here / 'fidelity_audit.json')
    args = parser.parse_args()
    original_file = args.artifact / 'results.json'
    original_audit_file = args.artifact / 'audit.json'
    original_raw = original_file.read_bytes()
    original = json.loads(original_raw)
    original_audit = json.loads(original_audit_file.read_bytes())
    result_raw = args.results.read_bytes()
    results = json.loads(result_raw)
    assert results['input_sha256'] == sha256(original_raw).hexdigest()
    assert original_audit['reference_sha256'] == sha256(original_raw).hexdigest()
    assert set(results['datasets']) == set(original['datasets']) == set(original_audit['datasets'])
    datasets, records = {}, []
    for name, dataset in original['datasets'].items():
        base_rows = dataset['cases']
        new_rows = results['datasets'][name]
        audit_rows = original_audit['datasets'][name]
        assert len(base_rows) == len(new_rows) == len(audit_rows) == 16
        summaries = []
        for index, (base, result, old_audit) in enumerate(zip(base_rows, new_rows, audit_rows), 1):
            assert result['width'] == base['stationary_bits']
            M = 1 << result['width']
            H0, D0, h0, deficit0, diag0 = matrix_and_diagnostics(base, base['numerators'], M)
            H1, D1, h1, deficit1, diag1 = matrix_and_diagnostics(base, result['numerators'], M)
            assert H0 == H1 == Fraction(result['holding']) == Fraction(old_audit['holding'])
            assert h0 == h1
            assert D0 == Fraction(result['original_D']) == Fraction(old_audit['weighted_tv'])
            assert D1 == Fraction(result['attained_D']) and D1 <= D0
            status = result['solver_status']
            assert type(status) is int and status in (0, 1)
            message = result['solver_message'].lower()
            assert ('optimal' in message) if status == 0 else ('time limit' in message)
            assert result['seconds'] >= 0
            dual = result['dual_bound_scaled']
            if dual is not None:
                assert isfinite(dual) and dual <= deficit1 + 1e-4
                if status == 0:
                    assert abs(dual - deficit1) < 1e-4
            record = {'dataset': name, 'patch_one_based': index,
                      'width': result['width'], 'holding_numerator': h0,
                      'holding': str(H0), 'original_D': str(D0), 'attained_D': str(D1),
                      'strict_improvement': D1 < D0, 'solver_status': status,
                      'positive_diagonal_support_changed': diag0 != diag1,
                      'attains_trivial_D_ge_H_bound': D1 == H1,
                      'original_deficit_units': deficit0, 'attained_deficit_units': deficit1}
            records.append(record)
            summaries.append(record)
        datasets[name] = {
            'cases': len(summaries),
            'strict_improvements': sum(x['strict_improvement'] for x in summaries),
            'solver_status_counts': dict(Counter(x['solver_status'] for x in summaries)),
            'median_H_exact': str(median(Fraction(x['holding']) for x in summaries)),
            'median_D0_exact': str(median(Fraction(x['original_D']) for x in summaries)),
            'median_D1_exact': str(median(Fraction(x['attained_D']) for x in summaries)),
            'median_D1_decimal': float(median(Fraction(x['attained_D']) for x in summaries)),
        }
    report = {
        'status': 'passed', 'checker': 'Standard-library full-matrix exact arithmetic; no solving.',
        'input_results_sha256': sha256(original_raw).hexdigest(),
        'input_audit_sha256': sha256(original_audit_file.read_bytes()).hexdigest(),
        'fidelity_results_sha256': sha256(result_raw).hexdigest(),
        'fidelity_program_sha256': sha256((here / 'fidelity.py').read_bytes()).hexdigest(),
        'cases_verified': len(records),
        'strict_improvements': sum(x['strict_improvement'] for x in records),
        'unchanged_D': sum(not x['strict_improvement'] for x in records),
        'solver_status_counts': dict(Counter(x['solver_status'] for x in records)),
        'same_width_holding_original_edge_support_target': True,
        'positive_diagonal_support_changed': sum(x['positive_diagonal_support_changed'] for x in records),
        'exact_D_ge_H_attainments': sum(x['attains_trivial_D_ge_H_bound'] for x in records),
        'datasets': datasets,
        'interpretation': [
            'Every attained H and D was independently recomputed as an exact fraction.',
            'Strict decreases certify attainable improvement at fixed width and stationary-weighted holding.',
            'Solver status 0 is a numerical optimality report, not an exact global certificate.',
            'Status 1 attained values are verified upper bounds on the optimal D.',
            'The original edge support and allowed diagonals are fixed; positive diagonal support can change.',
            'No conclusion compares distortion against all reversible kernels or guarantees mixing improvement.',
        ],
        'records': records,
    }
    args.output.write_text(json.dumps(report, indent=2), encoding='utf8')
    print(json.dumps({k: report[k] for k in ('status', 'cases_verified', 'strict_improvements',
                     'solver_status_counts', 'positive_diagonal_support_changed')}))


if __name__ == '__main__':
    main()
