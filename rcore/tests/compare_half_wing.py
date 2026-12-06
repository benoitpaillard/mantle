#!/usr/bin/env python3
"""Byte-for-byte regression of the half-domain options.

  compare_half_wing.py FORK_MANTLE UPSTREAM_MANTLE HARNESS_MANTLE HALF_WING.stl

UPSTREAM_MANTLE is built from the unmodified base commit. HARNESS_MANTLE is the earlier build-time rewrite
(it always holds y = 0.5 and drops cells beyond 2, which the fork does only with --root-plane / --box-max).
HALF_WING.stl is a half wing for the box [-1,2] x [0.5,2] x [-1,2].
"""
import filecmp
import subprocess
import sys
import tempfile
from pathlib import Path

# --x-root-fans merge: the harness predates the root rim fix, so the fork is compared with its previous treatment of the rim
# (rim fans merged, open root edge sharp for Phong); the fixed default is covered by `cargo test` (halfplane::tests)
HALF = ['--root-plane', '0.5', '--box-max', '2,2,2', '--x-root-fans', 'merge']
WING = ['--dy0', '0.001', '--layers', '10', '--growth', '1.2', '--delta', repr(sum(.001 * 1.2 ** i for i in range(10))),
        '--h-surf', repr(3 / 2 ** 6), '--level', '6', '--domain-origin', '-1,0.5,-1', '--domain-size', '3',
        '--grade', '1000', '--h-max', '0.24', '--repair-sj', '0.05', '--fillet', '0', '--foam-only', '--force']
STUDY = ['--x-snap', '0.2', '--x-hg-k', '6', '--x-relax-step', '2', '--x-relax-max', '100', '--x-relax-rounds', '4',
         '--x-merge', 'on', '--x-merge-cap', '4', '--x-merge-passes', '2', '--x-untangle-rings', '1',
         '--x-opt-sweeps', '10', '--x-gamma', '0.35', '--x-core-move', '0.1']
ZONES = ['--x-feature-h', '0.012', '--x-feature-r', '0.02', '--x-tip-h', '0.012', '--x-tip-y', '1.4',
         '--x-extra-levels', '2']
TIP = ['--x-tip-h', '0.024', '--x-tip-y', '0.9', '--x-extra-levels', '1']


def mesh(binary, stl, out, args):
    run = subprocess.run([str(binary), str(stl), '-o', str(out), *args], capture_output=True, text=True)
    # exit code 1 with outputs written means 'mesh has defects': compared like any other result
    assert (out / 'constant/polyMesh/owner').exists(), f'{binary.name}: {run.stderr[-2000:]}'
    return out, run.returncode


def same(a, b, extra=()):
    names = ['constant/polyMesh/' + n for n in ('points', 'faces', 'owner', 'neighbour', 'boundary')] + list(extra)
    different = [n for n in names if not filecmp.cmp(a / n, b / n, shallow=False)]
    return different


def main():
    fork, upstream, harness, wing = (Path(p).resolve() for p in sys.argv[1:5])
    failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        sphere = Path(__file__).resolve().parents[2] / 'examples/sphere.stl'
        cases = [('defaults, sphere', upstream, sphere, ['--foam-only'], ['--foam-only'], ()),
                 ('wing, plain', harness, wing, WING + ['--relax-first', 'off'], WING + ['--relax-first', 'off'] + HALF, ('root-hold.json',)),
                 ('wing, relax first', harness, wing, WING + ['--relax-first', 'on'], WING + ['--relax-first', 'on'] + HALF, ('root-hold.json',)),
                 ('wing, study settings', harness, wing, WING + STUDY + ['--layer-untangle', 'on'], WING + STUDY + ['--layer-untangle', 'on'] + HALF, ('root-hold.json',)),
                 ('wing, refinement zones', harness, wing, WING + ZONES, WING + ZONES + HALF, ('root-hold.json',)),
                 ('wing, tip zone only', harness, wing, WING + TIP, WING + TIP + HALF, ('root-hold.json',))]
        for index, (label, reference, stl, ref_args, fork_args, extra) in enumerate(cases):
            a, code_a = mesh(reference, stl, tmp / f'{index}ref', ref_args)
            b, code_b = mesh(fork, stl, tmp / f'{index}fork', fork_args)
            different = same(a, b, extra) + ([f'exit code ({code_a} / {code_b})'] if code_a != code_b else [])
            failed += bool(different)
            cells = (b / 'constant/polyMesh/owner').stat().st_size
            print(f"{'FAIL' if different else 'ok  '} {label}: {'differs in ' + ', '.join(different) if different else 'identical'} (owner {cells} bytes, exit {code_b})")
            if (b / 'root-hold.json').exists():
                print('     ' + (b / 'root-hold.json').read_text().strip())
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
