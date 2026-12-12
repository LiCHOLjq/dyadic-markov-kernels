"""Exact checks accompanying the revised arithmetic theory.

Uses only Python's standard library and never modifies the frozen artifact.
The finite checks complement, rather than replace, the manuscript proofs.
Run through scripts/reproduce.py to supply an external work directory.
"""
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path
import argparse
import json


def bits(value):
    assert value >= 1
    return (value - 1).bit_length()


def connected(n, edges, excluded=None):
    seen = {0}
    while True:
        more = seen | {v for u, v in edges if (u, v) != excluded and u in seen}
        more |= {u for u, v in edges if (u, v) != excluded and v in seen}
        if more == seen:
            return len(seen) == n
        seen = more


def validate(n, edges, weights, K, M, reversible=False):
    support = {arc for u, v in edges for arc in ((u, v), (v, u))}
    assert all(len(row) == n for row in K)
    for u in range(n):
        assert sum(K[u]) == M
        for v in range(n):
            assert type(K[u][v]) is int
            if u == v:
                assert K[u][v] >= 0
            elif (u, v) in support:
                assert K[u][v] >= 1
            else:
                assert K[u][v] == 0
    assert all(sum(weights[u] * K[u][v] for u in range(n)) == M * weights[v]
               for v in range(n))
    if reversible:
        assert all(weights[u] * K[u][v] == weights[v] * K[v][u]
                   for u in range(n) for v in range(n))


def check_general_reversible():
    graphs = 0
    cases = 0
    for n in range(2, 5):
        possible = list(combinations(range(n), 2))
        for mask in range(1, 1 << len(possible)):
            edges = [e for j, e in enumerate(possible) if (mask >> j) & 1]
            if not connected(n, edges):
                continue
            graphs += 1
            degree = [sum(u in e for e in edges) for u in range(n)]
            for w in product(range(1, 4), repeat=n):
                K = [[0] * n for _ in range(n)]
                for u, v in edges:
                    g = gcd(w[u], w[v])
                    K[u][v] = w[v] // g
                    K[v][u] = w[u] // g
                R = [sum(row) for row in K]
                M = 1 << bits(max(R))
                for u in range(n):
                    K[u][u] = M - R[u]
                validate(n, edges, w, K, M, reversible=True)
                assert M >= max(R) and (M == 1 or M // 2 < max(R))
                assert bits(max(degree)) <= bits(max(R))
                # Common weight scaling does not change primitive allocations.
                for u, v in edges:
                    assert (7 * w[v]) // gcd(7 * w[u], 7 * w[v]) == K[u][v]
                cases += 1
    assert graphs == 43 and cases == 3195
    return {'connected_labeled_graphs': graphs, 'weights_per_vertex': [1, 2, 3],
            'weighted_cases': cases, 'status': 'passed'}


def check_four_vertex():
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    d = [3, 3, 2, 2]
    K = [[1, 1, 1, 1], [1, 1, 1, 1], [1, 2, 1, 0], [2, 1, 0, 1]]
    validate(4, edges, d, K, 4)
    cycle = [(0, 2), (2, 1), (1, 3), (3, 0)]
    assert all(d[u] * K[u][v] - d[v] * K[v][u] == 1 for u, v in cycle)
    assert d[0] * K[0][1] - d[1] * K[1][0] == 0
    return {'stationary_bits': 2, 'reversible_bits': 3,
            'unit_current_cycle': cycle, 'status': 'passed'}


def check_bipartite(a):
    c = a + 1
    n = a + c
    edges = [(u, a + j) for u in range(a) for j in range(c)]
    degree = [c] * a + [a] * c
    K = [[0] * n for _ in range(n)]
    M0 = 2 * c
    for i in range(a):
        for j in range(c):
            K[i][a + j] = 1 if j < 2 else 2
            K[a + j][i] = (1 + int(i == 0)) if j < 2 else (2 + 2 * int(i == j - 1))
    for u in range(n):
        K[u][u] = M0 - sum(K[u])
    validate(n, edges, degree, K, M0)
    assert all(K[u][u] == 2 for u in range(a))
    assert K[a][a] == K[a + 1][a + 1] == c
    assert all(K[u][u] == 0 for u in range(a + 2, n))
    # Exact lower-bound contradiction: 2*a^2*c > a*c^2 for a>=2.
    assert c * a * 2 * a > a * c * c
    M = 1 << bits(M0)
    for u in range(n):
        K[u][u] += M - M0
    validate(n, edges, degree, K, M)
    R = [sum(degree[v] // gcd(degree[u], degree[v])
             for v in range(n) if (u < a) != (v < a)) for u in range(n)]
    assert set(R) == {a * c}
    gap = bits(a * c) - bits(M0)
    assert 0 <= gap <= bits(c * c) - bits(c) <= bits(c)
    return {'a': a, 'other_partition': c, 'vertices': n, 'max_degree': c,
            'minimum_integer_denominator': M0, 'binary_denominator': M,
            'stationary_bits': bits(M0), 'reversible_bits': bits(a * c),
            'gap_bits': gap, 'status': 'passed'}


def check_bridge_bound(artifact, mode='check'):
    source = artifact / 'results.json'
    data = json.loads(source.read_bytes())
    rows = []
    row_total = bridge_total = 0
    for name, ds in data['datasets'].items():
        for index, case in enumerate(ds['cases'], 1):
            d = case['degrees']
            n = len(d)
            edges = [tuple(e) for e in case['edges']]
            assert connected(n, edges)
            bridges = {e for e in edges if not connected(n, edges, excluded=e)}
            L = [0] * n
            for u, v in edges:
                if (u, v) in bridges:
                    L[u] += d[v] // gcd(d[u], d[v])
                    L[v] += d[u] // gcd(d[u], d[v])
                else:
                    L[u] += 1
                    L[v] += 1
            row_bits, bridge_bits = bits(max(d)), bits(max(L))
            feasible = case['stationary_bits']
            assert row_bits <= bridge_bits <= feasible
            row_total += feasible == row_bits
            bridge_total += feasible == bridge_bits
            if feasible == bridge_bits and feasible != row_bits:
                rows.append({'dataset': name, 'patch_one_based': index,
                             'row_bits': row_bits, 'bridge_bits': bridge_bits,
                             'feasible_bits': feasible, 'L': L,
                             'bridges': sorted(bridges)})
    expected = {'row_certified': 46, 'bridge_certified': 48,
                'newly_certified_instances': [['ca-GrQc.txt.gz', 6], ['ca-GrQc.txt.gz', 15]]}
    observed = {'row_certified': row_total, 'bridge_certified': bridge_total,
                'newly_certified_instances': [[x['dataset'], x['patch_one_based']] for x in rows]}
    differences = {key: {'expected': expected[key], 'observed': observed[key]}
                   for key in expected if expected[key] != observed[key]}
    if mode == 'check':
        assert not differences, ('Archived bridge-reference mismatch', differences)
    return {'source_file': 'results.json',
            'source_sha256': sha256(source.read_bytes()).hexdigest(),
            'original_row_certified': row_total, 'bridge_certified': bridge_total,
            'count_scope': 'Counts describe the supplied primary results, including replay results.',
            'newly_certified': rows, 'status': 'passed',
            'archive_comparison': {'enforced': mode == 'check', 'matches': not differences,
                                   'differences': differences}}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--artifact', type=Path,
                        default=Path(__file__).resolve().parents[2] / 'artifact')
    parser.add_argument('--output', type=Path,
                        default=Path(__file__).with_name('theory_verification.json'))
    parser.add_argument('--mode', choices=('check', 'replay'), default='check',
                        help='Enforce historical bridge counts only in check mode.')
    args = parser.parse_args()
    family = [check_bipartite(a) for a in range(2, 65)]
    for t in range(2, 7):
        r = family[(2 ** t - 1) - 2]
        assert r['stationary_bits'] == t + 1
        assert r['reversible_bits'] == 2 * t and r['gap_bits'] == t - 1
    report = {
        'status': 'passed',
        'mode': args.mode,
        'scope': 'Supplementary exact checks for revised theory; original experiment files unchanged.',
        'arithmetic': 'Unbounded Python integers; no floating-point optimizer.',
        'general_reversible': check_general_reversible(),
        'four_vertex': check_four_vertex(),
        'bipartite': {'checked_a': [2, 64], 'constructions': family,
                      'dyadic_gap_family_t': [2, 6], 'status': 'passed'},
        'bridge_bound': check_bridge_bound(args.artifact, args.mode),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2), encoding='utf8')
    print(f"Passed: {report['general_reversible']['weighted_cases']} weighted reversible cases, "
          f"{len(family)} bipartite constructions, four-state current, "
          f"{report['bridge_bound']['bridge_certified']} bridge certificates in the supplied results.")


if __name__ == '__main__':
    main()
