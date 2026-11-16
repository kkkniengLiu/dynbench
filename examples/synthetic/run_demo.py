"""Generate synthetic inputs and run the unchanged v1.1.0 CA37 scorer on CPU."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def trajectory(seed):
    """An analytical eight-point oscillating geometry, not a molecular simulation."""
    rng = np.random.default_rng(seed)
    residue = np.arange(8)
    base = np.column_stack((2.3 * np.cos(residue * 1.75),
                            2.3 * np.sin(residue * 1.75), 1.5 * residue))
    phase = rng.uniform(-0.3, 0.3)
    t = np.arange(50)
    scale = 1 + 0.25 * np.sin(2 * np.pi * t / 25 + phase)
    return base[None] * scale[:, None, None] + rng.normal(0, 0.035, (50, 8, 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--software', type=Path, default=Path('demo-software/DynBench_Code'))
    parser.add_argument('--out', type=Path, default=Path('demo-output'))
    args = parser.parse_args()
    software = args.software.resolve()
    scorer = software / 'DynBench_Software/coordinate_ca37/score_coordinates.py'
    if not scorer.is_file():
        parser.error('Missing release software; run prepare.py first')
    if args.out.exists():
        parser.error('Output already exists; choose a fresh --out directory')
    import scipy
    if sys.version_info[:2] != (3, 10) or (np.__version__, scipy.__version__) != ('1.26.4', '1.15.3'):
        parser.error('Use Python 3.10, NumPy 1.26.4 and SciPy 1.15.3')
    subprocess.run([sys.executable, '-I', str(software / 'verify_software.py')], check=True)
    out = args.out.resolve()
    out.mkdir(parents=True)
    original = trajectory(101)
    permutation = np.random.default_rng(20261116).permutation(50)
    references = np.stack([trajectory(seed) for seed in (201, 202, 203)])
    # Fixed before evaluating either candidate; includes all non-neighbour pairs.
    pairs = np.array([(i, j) for i in range(8) for j in range(i + 3, 8)], dtype=np.int64)
    ids = [f'SYN:{i + 1}' for i in range(8)]
    time_ns = np.arange(50, dtype=np.float64) * 2
    results = {}
    for name, candidate in [('ordered', original), ('shuffled', original[permutation])]:
        folder = out / name
        folder.mkdir()
        arrays = folder / 'arrays.npz'
        np.savez_compressed(arrays, candidate=candidate, reference=references,
                            time_ns=time_ns, reference_time_ns=np.tile(time_ns, (3, 1)),
                            **{f'{role}_pairs': pairs for role in range(3)})
        manifest = dict(schema='dynbench.coordinate.ca37.v1', protein='SYNTHETIC_8_POINTS',
                        model=name, arrays=arrays.name,
                        arrays_sha256=hashlib.sha256(arrays.read_bytes()).hexdigest(),
                        representation='CA', units='angstrom', ordered=True,
                        clock='physical_2ns',
                        clock_evidence='SYNTHETIC SOFTWARE FIXTURE: assigned 2 ns labels only; '
                        'no measured physical clock. Shuffled arm is an intentional order-destruction control.',
                        purpose='synthetic_software_demo_not_scientific_evidence',
                        residue_ids=ids, reference_residue_ids=[ids, ids, ids])
        write_json(folder / 'input.json', manifest)
        for operation in ('validate', 'evaluate'):
            command = [sys.executable, '-I', str(scorer), operation, '--input', str(folder / 'input.json')]
            if operation == 'evaluate':
                command += ['--out', str(folder / 'scores')]
            subprocess.run(command, check=True)
        results[name] = json.loads((folder / 'scores/result.json').read_text(encoding='utf-8'))
    rows = {}
    for name, result in results.items():
        rows[name] = {
            'pair_distance_w1_angstrom': float(np.mean([
                r['panel']['per_pair_distance_w1']['mean_A'] for r in result['roles']])),
            'endpoint_brier': result['event_means']['endpoint'][name],
            'persistence_brier': result['event_means']['persistence'][name],
            'missing_fields_per_role': [len(r['panel']['reasons']) for r in result['roles']],
            'primitive_exceptions_per_role': [len(r['panel']['exceptions']) for r in result['roles']],
        }
    same_frames = np.array_equal(original, original[permutation][np.argsort(permutation)])
    gap = abs(rows['ordered']['pair_distance_w1_angstrom'] - rows['shuffled']['pair_distance_w1_angstrom'])
    changed = abs(rows['ordered']['persistence_brier'] - rows['shuffled']['persistence_brier']) > 1e-8
    checks = dict(exact_same_frames=same_frames, ensemble_w1_invariant=gap < 1e-12,
                  temporal_score_changes=changed,
                  no_primitive_exceptions=all(not any(r['primitive_exceptions_per_role']) for r in rows.values()))
    summary = dict(purpose='Synthetic software demonstration; no protein benchmark claims',
                   release='v1.1.0', protocol='dynbench.coordinate.ca37.v1',
                   seed=20261116, synthetic_clock_only=True, calibrated_verdicts=False,
                   rows=rows, checks=checks)
    write_json(out / 'summary.json', summary)
    print('\nSynthetic demonstration (lower scores are better):')
    print('arm        pair W1 (A)    endpoint Brier    persistence Brier')
    for name, row in rows.items():
        print(f"{name:10} {row['pair_distance_w1_angstrom']:12.6f} {row['endpoint_brier']:17.6f} {row['persistence_brier']:20.6f}")
    print('Checks:', 'PASS' if all(checks.values()) else 'FAIL')
    print('Summary:', out / 'summary.json')
    if not all(checks.values()):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
