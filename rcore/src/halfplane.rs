//! Half-domain meshing: hold the open rim of the shell in the plane `y = y0` (a wing root on a plain wall) and drop the
//! cells of the octree cube that start on or beyond the box corner `max` (each limit must be an octree face plane).
use crate::cutmesh::{CutMesh, FARFIELD, INTERNAL, NONE, ORPHAN};
use crate::hexcore::HexCore;
use std::collections::{HashMap, HashSet};
/// nodes of lateral faces (no neighbour, not wall) near the plane, with their faces tagged as outer boundary
fn rim(m: &mut CutMesh, y0: f64, tol: f64) -> (HashSet<u32>, usize) {
    let (mut s, mut n) = (HashSet::new(), 0);
    for i in 0..m.faces.len() {
        let f = &m.faces[i];
        if f.neigh != NONE || !(f.patch == FARFIELD || f.patch == ORPHAN || f.patch == INTERNAL) { continue; }
        let near = f.verts.iter().all(|&v| (m.points[v as usize][1] - y0).abs() < tol);
        // outer faces of the side walls also touch the plane: keep those whose vertices are all near it
        if !near { continue; }
        s.extend(f.verts.iter().copied());
        if f.patch != FARFIELD { m.faces[i].patch = FARFIELD; n += 1; }
    }
    (s, n)
}
/// returns (nodes held, largest move)
pub fn hold_core(hc: &mut HexCore, y0: f64, tol: f64) -> (usize, f64) {
    let mut cnt: HashMap<(u32, u32), usize> = HashMap::new();
    for q in &hc.shell.quads { for k in 0..4 { let (a, b) = (q[k], q[(k + 1) % 4]); *cnt.entry((a.min(b), a.max(b))).or_default() += 1; } }
    let open: HashSet<u32> = cnt.iter().filter(|(_, n)| **n == 1).flat_map(|(e, _)| [e.0, e.1]).collect();
    let mut mv = 0.0f64;
    for &i in &open { mv = mv.max((hc.shell.pts[i as usize][1] - y0).abs()); hc.shell.pts[i as usize][1] = y0; hc.shell.wall[i as usize][1] = y0; let p = hc.shell.mesh_pid[i as usize]; hc.mesh.points[p as usize][1] = y0; }
    let (s, _) = rim(&mut hc.mesh, y0, tol);
    for &v in &s { mv = mv.max((hc.mesh.points[v as usize][1] - y0).abs()); hc.mesh.points[v as usize][1] = y0; }
    (open.len() + s.len(), mv)
}
/// returns (nodes held, faces retagged as outer boundary, largest move)
pub fn hold_mesh(m: &mut CutMesh, y0: f64, tol: f64) -> (usize, usize, f64) {
    let (s, n) = rim(m, y0, tol);
    let mut mv = 0.0f64;
    for &v in &s { mv = mv.max((m.points[v as usize][1] - y0).abs()); m.points[v as usize][1] = y0; }
    m.stats.orphan_faces = m.faces.iter().filter(|f| f.patch == ORPHAN).count();
    m.update_volume_stats();
    (s.len(), n, mv)
}
/// returns the number of cells dropped (uncut)
pub fn drop_outside(m: &mut CutMesh, max: [f64; 3]) -> usize {
    let nc = m.cells.len();
    let mut lo = vec![[f64::INFINITY; 3]; nc];
    for f in &m.faces { for &v in &f.verts { let q = m.points[v as usize]; for c in [f.owner, f.neigh] { if c != NONE { for d in 0..3 { lo[c as usize][d] = lo[c as usize][d].min(q[d]); } } } } }
    let keep: Vec<bool> = lo.iter().map(|l| (0..3).all(|d| l[d] < max[d] - 1e-9)).collect();
    let mut id = vec![NONE; nc];
    let mut k = 0u32;
    for c in 0..nc { if keep[c] { id[c] = k; k += 1; } }
    let dropped = nc - k as usize;
    let mut fid = vec![NONE; m.faces.len()];
    let mut nf = Vec::new();
    for (i, f) in m.faces.iter().enumerate() {
        let (o, n) = (keep[f.owner as usize], f.neigh != NONE && keep[f.neigh as usize]);
        if !o && !n { continue; }
        let mut g = f.clone();
        if o && f.neigh != NONE && !n { g.neigh = NONE; g.patch = FARFIELD; g.owner = id[f.owner as usize]; }
        else if !o { g.verts.reverse(); g.owner = id[f.neigh as usize]; g.neigh = NONE; g.patch = FARFIELD; }
        else { g.owner = id[f.owner as usize]; if n { g.neigh = id[f.neigh as usize]; } }
        fid[i] = nf.len() as u32;
        nf.push(g);
    }
    m.faces = nf;
    let old = std::mem::take(&mut m.cells);
    for (c, mut cell) in old.into_iter().enumerate() { if keep[c] { for x in cell.faces.iter_mut() { *x = fid[*x as usize]; } m.cells.push(cell); } }
    m.native = Default::default();
    // drop unused points
    let mut pid = vec![NONE; m.points.len()];
    let mut pts = Vec::new();
    for f in m.faces.iter_mut() { for v in f.verts.iter_mut() { if pid[*v as usize] == NONE { pid[*v as usize] = pts.len() as u32; pts.push(m.points[*v as usize]); } *v = pid[*v as usize]; } }
    m.points = pts;
    for c in m.cells.iter_mut() { if let Some(h) = c.hex.as_mut() { for v in h.iter_mut() { *v = pid[*v as usize]; } } }
    m.update_volume_stats();
    dropped
}

#[cfg(test)]
mod tests {
    use crate::dexel::Tri;
    use crate::pipeline::{run, MeshSpec};

    /// Elliptic cylinder x = a cos t, z = b sin t for y in [0, l], capped at y = l and open at y = 0 (a half-domain body). The ends of the
    /// ellipse have a radius b^2 / a, much smaller than the shell offset: a thin section with a rounded trailing edge.
    fn half_ellipse(a: f64, b: f64, l: f64, m: usize, k: usize) -> Vec<Tri> {
        let p = |i: usize, j: usize| {
            let t = 2.0 * std::f64::consts::PI * (i % m) as f64 / m as f64;
            [a * t.cos(), l * j as f64 / k as f64, b * t.sin()]
        };
        let mut tris = Vec::new();
        for i in 0..m {
            for j in 0..k {
                // outward normals
                tris.push([p(i, j), p(i, j + 1), p(i + 1, j + 1)]);
                tris.push([p(i, j), p(i + 1, j + 1), p(i + 1, j)]);
            }
            tris.push([p(i, k), [0.0, l, 0.0], p(i + 1, k)]);
        }
        tris
    }

    fn stat(json: &str, key: &str) -> f64 {
        let at = json.find(&format!("\"{key}\": ")).unwrap_or_else(|| panic!("{key} missing")) + key.len() + 4;
        json[at..].split(|c: char| c == ',' || c == '}').next().unwrap().trim().parse().unwrap()
    }

    #[test]
    fn root_rim_fans_keep_their_wall_nodes() {
        // end radius 0.1^2 / 1 = 0.01, shell spacing ~0.1: the rim feet around each end are ~0.01 apart (< snap 0.4 x 0.1)
        let tris = half_ellipse(1.0, 0.1, 1.2, 128, 12);
        let base = MeshSpec {
            origin: [-1.6, 0.0, -1.6],
            size: 3.2,
            lmax: 5,
            h_surf: 0.1,
            delta: 0.08,
            nlayers: 4,
            dy0: 0.008,
            growth: 1.2,
            feature_angle: 60.0,
            edge_nodes: true,
            phong: true,
            relax_first: true,
            root_plane: Some(0.0),
            root_tol: 0.01,
            box_max: Some([1.6, 1.6, 1.6]),
            write_foam: false,
            write_su2: false,
            ..MeshSpec::default()
        };
        let dir = std::env::temp_dir().join(format!("mantle_root_fans_{}", std::process::id()));
        let old = run(&tris, &MeshSpec { root_fans_merge: true, ..base.clone() }, &dir.join("merge")).unwrap();
        let new = run(&tris, &base, &dir.join("split")).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let rim = stat(&new.json, "root_rim_cols");
        let (m_old, m_new) = (stat(&old.json, "root_rim_merged_cols"), stat(&new.json, "root_rim_merged_cols"));
        assert!(rim > 0.0 && stat(&old.json, "root_rim_cols") == rim);
        // the old merge collapses the rim fans around both ends into single wall nodes; with the fix the rim columns keep their own
        assert!(m_old >= 4.0, "rim columns sharing a wall node before the fix: {m_old} of {rim}");
        assert_eq!(m_new, 0.0, "rim columns sharing a wall node: {m_new} (before the fix {m_old}) of {rim}");
        assert_eq!(new.nonpositive_cells, 0, "{}", new.json);
    }
}
