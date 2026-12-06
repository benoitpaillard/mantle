#!/usr/bin/env python3
"""Root rim fans of a half-domain mesh, before and after the fix (std lib only).

  compare_root_fans.py MANTLE [STL] [--out DIR]     (pin with taskset to bound the threads)

Meshes the same half wing twice with MANTLE: `--x-root-fans merge` (the previous treatment of the root rim) and the default
(`split`). It compares:

- the rim columns sharing a wall node (layer stats `root_rim_merged_cols`);
- the wall nodes in the root plane within 1.2 mm of the trailing edge;
- the non-positive cells, the bad cells and the checkMesh verdict (when `checkMesh` is on the PATH).

The default STL is `examples/foil_half_rounded_te.stl`: a hydrofoil front-wing half, open at y = 0, with a trailing edge rounded
to a radius of about 0.28 mm. That is much smaller than the 1 mm surface cells, so the old merge collapses the rim fan around it
into one wall node and the root profile ends in a point. The settings below take about 10 min per mesh on 16 threads (866k cells).

Fails if the fixed mesh still has merged rim columns, has fewer root trailing-edge nodes than the previous one, or adds
non-positive cells.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve()
DY0, LAYERS, GROWTH = 1e-4, 6, 1.2
ARGS = ['--foam-only', '--json', '--force', '--h-surf', '0.001', '--level', '11', '--dy0', repr(DY0), '--layers', str(LAYERS),
        '--growth', repr(GROWTH), '--delta', repr(sum(DY0 * GROWTH ** i for i in range(LAYERS))), '--h-max', '0.032',
        '--domain-origin', '-0.45,0,-0.55', '--domain-size', '1.6', '--box-max', '1.15,0.8,0.55',
        '--root-plane', '0', '--root-tol', '0.001']


def foam_list(path):
    text = path.read_text()
    body = text[text.index('}', text.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', body)
    return body[m.end(): body.rindex(')')]


def root_te_nodes(case, radius=1.2e-3):
    poly = case / 'constant' / 'polyMesh'
    nums = foam_list(poly / 'points').replace('(', ' ').replace(')', ' ').split()
    pts = [tuple(map(float, nums[i: i + 3])) for i in range(0, len(nums), 3)]
    b = re.search(r'wall\s*\{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);', (poly / 'boundary').read_text())
    n, start = int(b.group(1)), int(b.group(2))
    wall = set()
    for line in foam_list(poly / 'faces').strip().split('\n')[start: start + n]:
        wall.update(int(v) for v in line[line.index('(') + 1: line.rindex(')')].split())
    root = [pts[i] for i in wall if abs(pts[i][1]) < 1e-9]
    x_te = max(p[0] for p in root)
    return sum(1 for p in root if p[0] > x_te - radius)


def mesh(mantle, stl, out, mode):
    cmd = [str(mantle), str(stl), '-o', str(out), *ARGS, '--x-root-fans', mode]
    run = subprocess.run(cmd, capture_output=True, text=True)
    if not (out / 'constant/polyMesh/owner').exists():
        sys.exit(f'{mode}: no mesh written\n{run.stderr[-2000:]}')
    s = json.loads(run.stdout[run.stdout.index('{'): run.stdout.rindex('}') + 1])
    layers, quality = s['pipeline']['layers'], s['quality']
    row = {'cells': s['cells'], 'non-positive cells': s['nonpositive_cells'], 'layer sj min': round(layers['layer_sj_min'], 4),
           'rim columns': layers['root_rim_cols'], 'rim columns sharing a wall node': layers['root_rim_merged_cols'],
           'root TE wall nodes (1.2 mm)': root_te_nodes(out), 'mantle bad cells': quality['n_bad_cells'],
           'max non-orthogonality': round(quality['non_orthogonality_max'], 2), 'seconds': round(s['t']['total'])}
    if shutil.which('checkMesh'):
        log = subprocess.run(['checkMesh', '-case', str(out), '-allGeometry', '-allTopology'], capture_output=True, text=True).stdout
        row['checkMesh'] = [l.strip() for l in log.splitlines() if l.strip().startswith('***')] or ['Mesh OK']
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('mantle')
    ap.add_argument('stl', nargs='?', default=str(HERE.parents[2] / 'examples' / 'foil_half_rounded_te.stl'))
    ap.add_argument('--out', help='keep the two cases here (default: temporary directory)')
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(a.out or tmp)
        rows = {m: mesh(Path(a.mantle).resolve(), Path(a.stl).resolve(), base / m, m) for m in ('merge', 'split')}
    for key in rows['merge']:
        if key == 'checkMesh':
            for m in rows:
                print(f'checkMesh ({m}):')
                for l in rows[m][key]:
                    print(f'    {l}')
        else:
            print(f'{key:34s} {str(rows["merge"][key]):>10s}  ->  {rows["split"][key]}')
    old, new = rows['merge'], rows['split']
    failures = [msg for bad, msg in (
        (new['rim columns sharing a wall node'] != 0, 'merged rim columns remain'),
        (new['root TE wall nodes (1.2 mm)'] <= old['root TE wall nodes (1.2 mm)'], 'no more root trailing-edge nodes'),
        (new['non-positive cells'] > old['non-positive cells'], 'more non-positive cells')) if bad]
    print('FAIL: ' + '; '.join(failures) if failures else 'ok')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
