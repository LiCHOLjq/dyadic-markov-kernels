"""Verify the independent replay sample against the checked primary and sensitivity data."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from fidelity_check import matrix_and_diagnostics


def read(path):
    return json.loads(path.read_bytes())


def fingerprint(rows):
    return sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest()


def compare(folder):
    """Check exact objectives and paired outcomes for the supplemental replay."""
    if read(folder / 'summary.json')['mode'] != 'check':
        raise ValueError('Supply an archived check directory, not an optimizer replay.')
    sample = read(Path(__file__).resolve().parents[1] / 'data/replay_sample.json')
    primary = read(folder / 'primary/results.json')['datasets']
    extra = read(folder / 'sensitivity/results.json')['cases']
    reference = read(folder / 'fidelity/results.json')['datasets']
    primary_vectors = [c['numerators'] for name in sorted(primary) for c in primary[name]['cases']]
    by_case = sorted(extra, key=lambda c: (c['source'], c['size'], c['salt'], c['patch']))
    assert fingerprint(primary_vectors) == sample['primary_vectors_sha256']
    assert fingerprint([c['numerators'] for c in by_case]) == sample['sensitivity_vectors_sha256']
    assert set(primary) == set(reference) == set(sample['datasets'])
    totals = dict(pairs=0, strict_improvements=0, improved_with_savings=0,
                  optimal_status=0, time_limit_status=0, changed_matrices=0, changed_D=0)
    for name, group in primary.items():
        for case, old, new in zip(group['cases'], reference[name], sample['datasets'][name], strict=True):
            width = case['stationary_bits']
            assert width == new['width'] == old['width']
            H0, D0, *_ = matrix_and_diagnostics(case, case['numerators'], 1 << width)
            H1, D1, *_ = matrix_and_diagnostics(case, new['numerators'], 1 << width)
            assert H0 == H1 == Fraction(new['holding']) == Fraction(old['holding'])
            assert D0 == Fraction(new['original_D']) == Fraction(old['original_D'])
            assert D1 == Fraction(new['attained_D']) and D1 <= D0
            assert new['solver_status'] in (0, 1)
            totals['pairs'] += 1
            totals['strict_improvements'] += D1 < D0
            totals['improved_with_savings'] += D1 < D0 and width < case['reversible_bits']
            totals['optimal_status'] += new['solver_status'] == 0
            totals['time_limit_status'] += new['solver_status'] == 1
            totals['changed_matrices'] += new['numerators'] != old['numerators']
            totals['changed_D'] += D1 != Fraction(old['attained_D'])
    return totals


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without Python optimization so all checks are active.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, required=True, help='Directory created by reproduce.py --mode check')
    print(json.dumps(compare(parser.parse_args().results), indent=2))
