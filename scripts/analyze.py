"""Analyze checked or replayed kernels using exact integer/rational arithmetic.

Usage: python scripts/analyze.py --results /path/to/reproduction-output [--csv]

Writes analysis.json (and optional analysis_*.csv) only in the supplied output
directory. No optimizer, external packages, network access, or archived count
assertions are used. A completed reproduce.py output supplies summary.json with
mode=check or mode=replay, selecting the corresponding result files explicitly.
"""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd
from pathlib import Path
from statistics import median


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bits(value):
    require(value >= 1, 'A positive row budget is required.')
    return (value - 1).bit_length()


def exact_median(values):
    """Keep medians rational, including even-sized samples and empty groups."""
    values = list(values)
    if not values:
        return None
    value = median(Fraction(x) for x in values)
    return {'exact': str(value), 'decimal': float(value)}


def connected_and_bridges(adj):
    """Bridge test independent of stored structural summaries."""
    def visit(exclude=None):
        seen, todo = {0}, [0]
        while todo:
            u = todo.pop()
            for v in adj[u]:
                if exclude == (min(u, v), max(u, v)):
                    continue
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        return len(seen) == len(adj)
    require(visit(), 'The graph must be connected.')
    return {(u, v) for u, neighbors in enumerate(adj) for v in neighbors
            if u < v and not visit((u, v))}


def validate_kernel(adj, degree, kernel, denominator, context):
    """Check the full support, rows and stationary columns, then return H,D."""
    n = len(degree)
    allowed = {(u, v) for u in range(n) for v in adj[u]} | {(u, u) for u in range(n)}
    require(set(kernel) == allowed, context + ': unexpected or missing arcs')
    rows, inflow = [0] * n, [0] * n
    holding = deviation = 0
    for (u, v), value in kernel.items():
        require(type(value) is int and int(u != v) <= value <= denominator,
                context + ': invalid numerator')
        rows[u] += value
        inflow[v] += degree[u] * value
        holding += int(u == v) * degree[u] * value
        deviation += abs(degree[u] * value - (denominator if u != v else 0))
    require(rows == [denominator] * n, context + ': row normalization failed')
    require(inflow == [denominator * d for d in degree], context + ': stationarity failed')
    total = sum(degree) * denominator
    return Fraction(holding, total), Fraction(deviation, 2 * total)


def analyze_case(case, source, index, size=None, order=None):
    context = f'{source}, patch {index}'
    degree = case['degrees']
    n = len(degree)
    require(n >= 2, context + ': graph is too small')
    adj = [set() for _ in range(n)]
    for edge in case['edges']:
        require(len(edge) == 2, context + ': invalid edge')
        u, v = edge
        require(type(u) is int and type(v) is int and 0 <= u < n and 0 <= v < n
                and u != v and v not in adj[u], context + ': nonsimple edge list')
        adj[u].add(v)
        adj[v].add(u)
    require(degree == list(map(len, adj)), context + ': degree mismatch')
    require(len(case['labels']) == len(set(case['labels'])) == n,
            context + ': invalid original vertex list')
    bridges = connected_and_bridges(adj)
    reversible_rows = [sum(degree[v] // gcd(degree[u], degree[v]) for v in adj[u])
                       for u in range(n)]
    bridge_rows = [sum(degree[v] // gcd(degree[u], degree[v])
                       if (min(u, v), max(u, v)) in bridges else 1 for v in adj[u])
                   for u in range(n)]
    row_bits, bridge_bits = bits(max(degree)), bits(max(bridge_rows))
    reversible_bits = bits(max(reversible_rows))
    width = case.get('feasible_bits', case.get('stationary_bits'))
    require(type(width) is int and row_bits <= bridge_bits <= width <= reversible_bits,
            context + ': inconsistent feasible width or bounds')
    arcs = list(map(tuple, case['arcs']))
    require(len(arcs) == len(set(arcs)) == len(case['numerators']),
            context + ': duplicate or missing numerator')
    kernel = dict(zip(arcs, case['numerators']))
    holding, distortion = validate_kernel(adj, degree, kernel, 1 << width, context)
    result = dict(source=source, patch=index, vertices=n,
                  edges=sum(degree) // 2, max_degree=max(degree),
                  cycle_rank=sum(degree) // 2 - n + 1, bridges=len(bridges),
                  row_bits=row_bits, bridge_bits=bridge_bits,
                  reversible_bits=reversible_bits, feasible_bits=width,
                  saved_bits=reversible_bits - width,
                  row_minimum=width == row_bits, bridge_minimum=width == bridge_bits,
                  equality_proved=bridge_bits == reversible_bits,
                  H_exact=str(holding), D_exact=str(distortion))
    if size is not None:
        require(size == n, context + ': size disagrees with graph')
        result.update(size=size, order=order)
    return result, adj, kernel


def summary(rows):
    no_saving = [r for r in rows if r['saved_bits'] == 0]
    return dict(cases=len(rows), strict_savings=sum(r['saved_bits'] > 0 for r in rows),
                row_minima=sum(r['row_minimum'] for r in rows),
                bridge_minima=sum(r['bridge_minimum'] for r in rows),
                no_observed_saving=len(no_saving),
                equality_proved=sum(r['equality_proved'] for r in no_saving),
                no_saving_unresolved=sum(not r['equality_proved'] for r in no_saving),
                median_saved_bits=exact_median(r['saved_bits'] for r in rows),
                median_H=exact_median(r['H_exact'] for r in rows),
                median_D=exact_median(r['D_exact'] for r in rows))


def grouped_summaries(rows):
    return [{'source': source, **summary([r for r in rows if r['source'] == source])}
            for source in sorted({r['source'] for r in rows})]


def budget_class(row, budget):
    if row['reversible_bits'] <= budget:
        return 'reversible_fits'
    if row['feasible_bits'] <= budget:
        return 'stationary_only_certified'
    if row['bridge_bits'] > budget:
        return 'stationary_impossible'
    return 'unresolved'


def budget_counts(rows, budget):
    classes = ('reversible_fits', 'stationary_only_certified',
               'stationary_impossible', 'unresolved')
    counts = Counter(budget_class(r, budget) for r in rows)
    return {'B': budget, 'cases': len(rows), **{c: counts[c] for c in classes}}


def row_quantization(adj, denominator):
    """Relaxed column subset sums rule out every row-rounding tie assignment.

    A failure proves impossibility. Passing every relaxed column is not a proof
    that simultaneous row/column choices exist. Two exact subset-sum algorithms
    (integer bitsets and sets) cross-check the reachable values.
    """
    degree = list(map(len, adj))
    quotient = [denominator // d for d in degree]
    remainder = [denominator % d for d in degree]
    optimum = Fraction(sum(r * (d - r) for r, d in zip(remainder, degree)),
                       sum(degree) * denominator)
    blocked = []
    for v, neighbors in enumerate(adj):
        baseline = sum(degree[u] * quotient[u] for u in neighbors)
        weights = sorted(degree[u] for u in neighbors if remainder[u] > 0)
        reachable_bits, reachable_set = 1, {0}
        for weight in weights:
            reachable_bits |= reachable_bits << weight
            reachable_set |= {x + weight for x in reachable_set}
        require(reachable_set == {x for x in range(sum(weights) + 1)
                                  if (reachable_bits >> x) & 1},
                'Subset-sum cross-check failed')
        target = denominator * degree[v]
        if target - baseline not in reachable_set:
            blocked.append(dict(vertex_index=v, degree=degree[v], baseline=baseline,
                                required_inflow=target, needed_extra=target - baseline,
                                eligible_neighbor_degrees=weights,
                                attainable_inflows=sorted(baseline + x for x in reachable_set)))
    blocked.sort(key=lambda c: (c['degree'], c['vertex_index']))
    return dict(D_row_exact=str(optimum), impossible_for_every_tie_breaking=bool(blocked),
                blocked_columns=len(blocked), obstruction_columns=blocked)


def fidelity_summary(rows):
    return dict(cases=len(rows), strict_improvements=sum(r['fidelity_improved'] for r in rows),
                unchanged=sum(not r['fidelity_improved'] for r in rows),
                solver_status_counts=dict(sorted(Counter(str(r['solver_status']) for r in rows).items())),
                time_limits=sum(r['time_limit'] for r in rows),
                improved_at_time_limit=sum(r['time_limit'] and r['fidelity_improved'] for r in rows),
                positive_diagonal_support_changed=sum(r['diagonal_support_changed'] for r in rows),
                median_D0=exact_median(r['D_exact'] for r in rows),
                median_D1=exact_median(r['D1_exact'] for r in rows),
                median_paired_decrease=exact_median(Fraction(r['D_exact']) - Fraction(r['D1_exact'])
                                                  for r in rows),
                D1_strictly_above_D_row=sum(Fraction(r['D1_exact']) > Fraction(r['D_row_exact'])
                                           for r in rows),
                median_D_row=exact_median(r['D_row_exact'] for r in rows),
                median_D1_minus_D_row=exact_median(Fraction(r['D1_exact']) - Fraction(r['D_row_exact'])
                                                 for r in rows))


def threshold_counts(rows):
    output = []
    for tolerance in (Fraction(1, 20), Fraction(1, 10), Fraction(3, 20), Fraction(1, 5), Fraction(1, 4)):
        original = [Fraction(r['D_exact']) <= tolerance for r in rows]
        attained = [Fraction(r['D1_exact']) <= tolerance for r in rows]
        # A blocked column makes D_row a strict lower bound at this M.
        ruled_out = []
        for r in rows:
            bound = Fraction(r['D_row_exact'])
            strict = r['row_rounding_obstruction']['impossible_for_every_tie_breaking']
            ruled_out.append(Fraction(r['H_exact']) > tolerance or bound > tolerance
                             or (strict and bound == tolerance))
        require(not any(a and b for a, b in zip(attained, ruled_out)), 'Bound excludes a verified witness')
        output.append(dict(tolerance_exact=str(tolerance), tolerance=float(tolerance),
                           excluded_by_holding_or_row_bound=sum(ruled_out),
                           unresolved_by_these_tests=len(rows) - sum(attained) - sum(ruled_out),
                           cases=len(rows), D0_at_or_below=sum(original),
                           D1_at_or_below=sum(attained),
                           newly_at_or_below=sum(b and not a for a, b in zip(original, attained))))
    return output


def nested_pairs(cases):
    groups = defaultdict(dict)
    for c in cases:
        key = c['source'], c['salt'], c['patch']
        require(c['size'] not in groups[key], 'Duplicate source/order/patch/size')
        groups[key][c['size']] = c
    paired, unpaired = [], []
    for (source, order, index), group in sorted(groups.items()):
        if 10 not in group or 18 not in group:
            unpaired.append(dict(source=source, order=order, patch=index, sizes=sorted(group)))
            continue
        small, large = group[10]['labels'], group[18]['labels']
        paired.append(dict(source=source, order=order, patch=index,
                           small_size=len(small), large_size=len(large),
                           same_anchor=small[0] == large[0],
                           small_subset_large=set(small) <= set(large),
                           shared_vertices=len(set(small) & set(large))))
    return dict(pairs=len(paired), same_anchor=sum(p['same_anchor'] for p in paired),
                nested=sum(p['small_subset_large'] for p in paired),
                both=sum(p['same_anchor'] and p['small_subset_large'] for p in paired),
                unmatched=unpaired, records=paired)


def check_extremal(delta):
    """Construct and verify two complete bipartite graphs joined on their H parts."""
    a, n = delta - 1, 4 * (delta - 1)
    adj = [set() for _ in range(n)]
    def edge(u, v):
        require(u != v and v not in adj[u], 'Construction is not simple')
        adj[u].add(v)
        adj[v].add(u)
    high, low = [], []
    for copy in range(2):
        h = [2 * a * copy + j for j in range(a)]
        l = [2 * a * copy + a + j for j in range(a)]
        high.append(h)
        low.append(l)
        for u in h:
            for v in l:
                edge(u, v)
    for u, v in zip(*high):
        edge(u, v)
    # Independent connectivity and bipartition check (no bridge enumeration needed).
    colors, queue = {0: 0}, [0]
    for u in queue:
        for v in adj[u]:
            if v not in colors:
                colors[v] = 1 - colors[u]
                queue.append(v)
            require(colors[v] != colors[u], 'Extremal support is not bipartite')
    require(len(colors) == n, 'Extremal support is disconnected')
    degree = list(map(len, adj))
    require(max(degree) == delta, 'Wrong maximum degree')
    require(all(degree[u] == delta for h in high for u in h)
            and all(degree[u] == a for l in low for u in l), 'Wrong degree classes')
    kernel = {(u, v): 1 for u in range(n) for v in adj[u]}
    kernel.update({(u, u): 0 for u in range(n)})
    for h, l in zip(high, low):
        for u, v in zip(h, l):
            kernel[v, u] += 1
    holding0, distortion0 = validate_kernel(adj, degree, kernel, delta, 'Extremal integer kernel')
    require(holding0 == 0, 'Unpadded construction has holding')
    width = bits(delta)
    denominator = 1 << width
    for u in range(n):
        kernel[u, u] += denominator - delta
    holding, distortion = validate_kernel(adj, degree, kernel, denominator, 'Extremal dyadic kernel')
    reversible_rows = [sum(degree[v] // gcd(degree[u], degree[v]) for v in adj[u]) for u in range(n)]
    require(all(reversible_rows[u] == a * a + 1 for h in high for u in h)
            and all(reversible_rows[u] == a * delta for l in low for u in l), 'Wrong reversible budgets')
    require(max(reversible_rows) == delta * (delta - 1), 'Extremal row budget not attained')
    rev_width = bits(max(reversible_rows))
    rev_denominator = 1 << rev_width
    reversible = {(u, v): degree[v] // gcd(degree[u], degree[v])
                  for u in range(n) for v in adj[u]}
    reversible.update({(u, u): rev_denominator - reversible_rows[u] for u in range(n)})
    validate_kernel(adj, degree, reversible, rev_denominator, 'Primitive reversible kernel')
    require(all(degree[u] * k == degree[v] * reversible[v, u]
                for (u, v), k in reversible.items()), 'Detailed balance failed')
    gap = rev_width - width
    require(gap == bits(delta * (delta - 1)) - bits(delta), 'Wrong fixed-degree gap')
    power_of_two = delta == denominator
    # This direct TV check is independent of the analytical closed form.
    formula = Fraction(delta - 2, delta * (2 * delta - 1))
    require(distortion0 == formula, 'Integer-denominator distortion formula failed')
    if power_of_two:
        require(holding == 0 and distortion == formula, 'Power-of-two distortion failed')
        if delta >= 4:
            require(gap == width, 'Power-of-two gap failed')
    return dict(Delta=delta, vertices=n, edges=sum(degree) // 2,
                integer_denominator=delta, dyadic_denominator=denominator,
                stationary_bits=width, reversible_bits=rev_width, gap_bits=gap,
                maximum_reversible_row=max(reversible_rows), H_exact=str(holding),
                D_integer_exact=str(distortion0), D_dyadic_exact=str(distortion),
                power_of_two=power_of_two,
                power_of_two_formula_exact=str(formula) if power_of_two else None,
                period=2 if power_of_two else 1, checks='passed')


def analyze(folder):
    mode = read(folder / 'summary.json')['mode']
    require(mode in ('check', 'replay'), 'summary.json must identify check or replay mode')
    suffix = 'replayed.json' if mode == 'replay' else 'results.json'
    files = {'primary': folder / 'primary/results.json',
             'sensitivity': folder / 'sensitivity' / suffix,
             'fidelity': folder / 'fidelity' / suffix}
    data = {name: read(path) for name, path in files.items()}
    primary_hash = digest(files['primary'])
    require(data['sensitivity']['primary_sha256'] == primary_hash,
            'Sensitivity results refer to a different primary baseline')
    require(data['fidelity']['input_sha256'] == primary_hash,
            'Fidelity results refer to a different primary baseline')
    require(set(data['primary']['datasets']) == set(data['fidelity']['datasets']),
            'Primary and fidelity sources do not match')
    primary_rows, sensitivity_rows = [], []
    for source, dataset in sorted(data['primary']['datasets'].items()):
        fidelity_rows = data['fidelity']['datasets'][source]
        require(len(dataset['cases']) == len(fidelity_rows), 'Paired case counts differ')
        for index, (case, fidelity) in enumerate(zip(dataset['cases'], fidelity_rows), 1):
            row, adj, kernel = analyze_case(case, source, index)
            require(fidelity['width'] == row['feasible_bits'], 'Fidelity width changed')
            require(Fraction(fidelity['holding']) == Fraction(row['H_exact'])
                    and Fraction(fidelity['original_D']) == Fraction(row['D_exact']),
                    'Fidelity baseline does not match the primary witness')
            arcs = list(map(tuple, case['arcs']))
            require(len(fidelity['numerators']) == len(arcs), 'Invalid fidelity vector length')
            refined = dict(zip(arcs, fidelity['numerators']))
            h1, d1 = validate_kernel(adj, case['degrees'], refined, 1 << row['feasible_bits'],
                                     f'{source}, fidelity patch {index}')
            require(h1 == Fraction(row['H_exact']) and d1 == Fraction(fidelity['attained_D'])
                    and d1 <= Fraction(row['D_exact']), 'Invalid attained fidelity comparison')
            obstruction = row_quantization(adj, 1 << row['feasible_bits'])
            require(d1 >= Fraction(obstruction['D_row_exact']), 'D1 is below the rowwise TV optimum')
            if obstruction['impossible_for_every_tie_breaking']:
                require(d1 > Fraction(obstruction['D_row_exact']),
                        'A blocked rounding column contradicts attainment of the rowwise optimum')
            row.update(D1_exact=str(d1), fidelity_improved=d1 < Fraction(row['D_exact']),
                       solver_status=fidelity['solver_status'],
                       time_limit=fidelity['solver_status'] == 1 and 'time limit' in fidelity['solver_message'].lower(),
                       diagonal_support_changed=any((kernel[u, u] > 0) != (refined[u, u] > 0)
                                                    for u in range(len(adj))),
                       D_row_exact=obstruction['D_row_exact'],
                       D1_minus_D_row_exact=str(d1 - Fraction(obstruction['D_row_exact'])),
                       row_rounding_obstruction=obstruction)
            primary_rows.append(row)
    for case in data['sensitivity']['cases']:
        row, _, _ = analyze_case(case, case['source'], case['patch'], case['size'], case['salt'])
        sensitivity_rows.append(row)
    sensitivity_rows.sort(key=lambda r: (r['source'], r['size'], r['order'], r['patch']))
    strict = [r for r in primary_rows if r['saved_bits'] > 0]
    other = [r for r in primary_rows if r['saved_bits'] == 0]
    budget_four = [r for r in primary_rows if budget_class(r, 4) == 'stationary_only_certified']
    groups = {'all_primary': primary_rows, 'strict_width_savings': strict,
              'no_observed_width_saving': other, 'budget_4_stationary_only': budget_four}
    budgets = []
    for budget in range(3, 8):
        budgets.append({**budget_counts(primary_rows, budget), 'by_source': [
            {'source': source, **budget_counts([r for r in primary_rows if r['source'] == source], budget)}
            for source in sorted(data['primary']['datasets'])]})
    families = [check_extremal(delta) for delta in range(2, 66)]
    return dict(status='passed', mode=mode,
                inputs={path.relative_to(folder).as_posix(): digest(path) for path in files.values()},
                interpretation={
                    'statistics': 'All comparisons and medians use exact fractions; decimal medians are for display.',
                    'budgets': 'B=3,...,7 are descriptive post hoc integer budgets.',
                    'thresholds': 'Tolerances are post hoc attainable-distortion counts, not optimized frontiers.',
                    'equality': 'A bridge lower bound equal to the reversible optimum proves equality.',
                    'obstruction': 'A blocked relaxed column excludes all largest-remainder ties. If no column is blocked, this test is inconclusive.',
                    'replay': 'All observed counts are recomputed; replay fidelity uses its own primary baseline.',
                    'finite_theory_checks': 'Construction checks complement, and do not replace, general proofs.'},
                primary={'summary': summary(primary_rows), 'by_source': grouped_summaries(primary_rows),
                         'budgets': budgets, 'cases': primary_rows},
                sensitivity={'summary': summary(sensitivity_rows), 'by_source': grouped_summaries(sensitivity_rows),
                             'cases': sensitivity_rows, 'nested_pairs': nested_pairs(data['sensitivity']['cases'])},
                fidelity={'groups': {name: fidelity_summary(rows) for name, rows in groups.items()},
                          'cross_tabulation': [dict(width_outcome=name, improved=sum(r['fidelity_improved'] for r in rows),
                                                   unchanged=sum(not r['fidelity_improved'] for r in rows), cases=len(rows))
                                               for name, rows in [('strict_savings', strict), ('no_observed_saving', other)]],
                          'thresholds': {name: threshold_counts(groups[name])
                                         for name in ('strict_width_savings', 'budget_4_stationary_only')},
                          'strict_saving_without_improvement': [dict(source=r['source'], patch=r['patch'],
                                                                   status=r['solver_status'], time_limit=r['time_limit'])
                                                               for r in strict if not r['fidelity_improved']]},
                row_quantization={'definition': 'D_row = sum_u rho_u*(d_u-rho_u)/(Z*M), rho_u = M mod d_u.',
                                  'scope': 'Minimum weighted one-step TV with independent integer rows; stationarity is not imposed.',
                                  'cases': len(primary_rows),
                                  'impossible_for_all_ties': sum(r['row_rounding_obstruction']['impossible_for_every_tie_breaking']
                                                               for r in primary_rows),
                                  'D1_strictly_above_D_row': sum(Fraction(r['D1_minus_D_row_exact']) > 0 for r in primary_rows),
                                  'median_D_row': exact_median(r['D_row_exact'] for r in primary_rows),
                                  'median_D1_minus_D_row': exact_median(r['D1_minus_D_row_exact'] for r in primary_rows)},
                extremal_construction={'Delta_min': 2, 'Delta_max': 65, 'cases': len(families),
                                      'records': families, 'power_of_two_records': [r for r in families if r['power_of_two']]})


def write_csv(folder, name, rows):
    if not rows:
        return
    with (folder / ('analysis_' + name + '.csv')).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, required=True, help='Completed reproduce.py output directory')
    parser.add_argument('--csv', action='store_true', help='Also write analysis_*.csv tables in the same directory')
    args = parser.parse_args()
    folder = args.results.resolve()
    require(folder.is_dir(), 'The supplied result directory does not exist')
    report = analyze(folder)
    (folder / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    if args.csv:
        for name in ('primary', 'sensitivity'):
            write_csv(folder, name, [{k: v for k, v in r.items() if not isinstance(v, dict)}
                                    for r in report[name]['cases']])
        write_csv(folder, 'budgets', [{k: v for k, v in r.items() if k != 'by_source'}
                                      for r in report['primary']['budgets']])
        write_csv(folder, 'thresholds', [dict(group=group, **r) for group, rows in report['fidelity']['thresholds'].items()
                                          for r in rows])
        write_csv(folder, 'nested_pairs', report['sensitivity']['nested_pairs']['records'])
        write_csv(folder, 'extremal', report['extremal_construction']['records'])
    print(json.dumps({'status': report['status'], 'mode': report['mode'],
                      'primary': report['primary']['summary'],
                      'sensitivity': report['sensitivity']['summary'],
                      'fidelity': report['fidelity']['groups']['all_primary'],
                      'row_quantization': report['row_quantization'],
                      'extremal_checks': report['extremal_construction']['cases']}, indent=2))


if __name__ == '__main__':
    main()
