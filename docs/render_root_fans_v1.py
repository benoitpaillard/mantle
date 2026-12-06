"""Root-plane mesh at the trailing edge of a half-domain case, before / after the root rim fix (numpy + matplotlib).

usage: python3 docs/render_root_fans_v1.py BEFORE_CASE AFTER_CASE OUT.png [--window MM] [--zoom MM]

The cases come from `rcore/tests/compare_root_fans.py --out DIR` (DIR/merge and DIR/split). The faces lying in the root plane
y = 0 are drawn exactly (no slicing): mesh edges in grey, the wall profile in black with its nodes in red. Top row: a WINDOW x
WINDOW mm view around the trailing edge; bottom row: a ZOOM mm view of the rounded trailing edge.
"""
import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection


def foam_list(path):
    text = Path(path).read_text()
    body = text[text.index('}', text.index('FoamFile')) + 1:]
    m = re.search(r'(\d+)\s*\(', body)
    return body[m.end(): body.rindex(')')]


def root_plane(case):
    poly = Path(case) / 'constant' / 'polyMesh'
    pts = np.array(foam_list(poly / 'points').replace('(', ' ').replace(')', ' ').split(), float).reshape(-1, 3)
    faces = [[int(v) for v in l[l.index('(') + 1: l.rindex(')')].split()] for l in foam_list(poly / 'faces').strip().split('\n')]
    bnd = (poly / 'boundary').read_text()
    patches = {m.group(1): (int(m.group(3)), int(m.group(2))) for m in re.finditer(r'(\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);', bnd)}
    s, n = patches['wall']
    wall = {v for f in faces[s: s + n] for v in f}
    on = np.abs(pts[:, 1]) < 1e-9
    plane = [f for f in faces[min(p[0] for p in patches.values()):] if on[f].all()]
    edges = {tuple(sorted((f[k], f[(k + 1) % len(f)]))) for f in plane for k in range(len(f))}
    return pts, edges, wall


def panel(ax, pts, edges, wall, x_te, z_te, half, title):
    lo, hi = (x_te - 1.6 * half, z_te - half), (x_te + 0.4 * half, z_te + half)
    seg, prof = [], []
    for a, b in edges:
        pa, pb = pts[a][[0, 2]] * 1e3, pts[b][[0, 2]] * 1e3
        if max(pa[0], pb[0]) < lo[0] or min(pa[0], pb[0]) > hi[0] or max(pa[1], pb[1]) < lo[1] or min(pa[1], pb[1]) > hi[1]:
            continue
        (prof if a in wall and b in wall else seg).append([pa, pb])
    ax.add_collection(LineCollection(seg, colors='0.55', linewidths=0.5))
    ax.add_collection(LineCollection(prof, colors='k', linewidths=1.6))
    w = np.array([pts[v][[0, 2]] * 1e3 for v in wall if abs(pts[v][1]) < 1e-9])
    w = w[(w[:, 0] >= lo[0]) & (w[:, 0] <= hi[0]) & (w[:, 1] >= lo[1]) & (w[:, 1] <= hi[1])]
    ax.plot(w[:, 0], w[:, 1], 'o', color='#d62728', ms=3.5, zorder=3)
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_aspect('equal')
    ax.set_xlabel('x [mm]'); ax.set_ylabel('z [mm]'); ax.set_title(title, fontsize=10)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('before'); ap.add_argument('after'); ap.add_argument('out')
    ap.add_argument('--window', type=float, default=4.0); ap.add_argument('--zoom', type=float, default=1.0)
    a = ap.parse_args()
    cases = [('before (--x-root-fans merge)', root_plane(a.before)), ('after (default)', root_plane(a.after))]
    # trailing edge: aftmost wall node of the root plane in the 'after' case
    pts, _, wall = cases[1][1]
    w = np.array([pts[v] for v in wall if abs(pts[v][1]) < 1e-9])
    x_te, z_te = w[w[:, 0].argmax()][[0, 2]] * 1e3
    z_te = float(np.mean(w[w[:, 0] > x_te / 1e3 - 6e-4][:, 2])) * 1e3
    x_te -= 0.25
    fig, axes = plt.subplots(2, 2, figsize=(11, 10), constrained_layout=True)
    for col, (label, (p, e, wl)) in enumerate(cases):
        n = sum(1 for v in wl if abs(p[v][1]) < 1e-9 and p[v][0] * 1e3 > x_te + 0.25 - 1.2)
        panel(axes[0, col], p, e, wl, x_te, z_te, a.window / 2, f'{label}: {n} wall nodes within 1.2 mm of the TE')
        panel(axes[1, col], p, e, wl, x_te + 0.15, z_te, a.zoom / 2, f'{label}, zoom')
    fig.suptitle('Root plane (y = 0) at the rounded trailing edge, r ~0.28 mm, 1 mm surface cells', fontsize=12)
    fig.savefig(a.out, dpi=110)


if __name__ == '__main__':
    main()
