//! Local surface sizes near sharp edges and beyond a span station.
use crate::dexel::Tri;
use crate::features::{FeatureOptions, Features};

/// `feature_h` applies within `feature_r` of a sharp edge, `tip_h` to triangles with centroid y above `tip_y`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Zones {
    pub feature_h: Option<f64>,
    pub feature_r: f64,
    pub tip_h: Option<f64>,
    pub tip_y: Option<f64>,
}

/// Refine the per-triangle sizes `th` (base size `h`); returns the finest size asked, `None` when no zone is set.
pub fn apply(z: &Zones, tris: &[Tri], h: f64, angle: f64, th: &mut Option<Vec<f64>>) -> Option<f64> {
    if z.feature_h.is_none() && z.tip_h.is_none() {
        return None;
    }
    let (fh, hh, ty) = (z.feature_h.unwrap_or(h), z.tip_h.unwrap_or(h), z.tip_y.unwrap_or(f64::INFINITY));
    let feat = if z.feature_h.is_some() { Features::detect(tris, &FeatureOptions { angle_deg: angle }) } else { Features::empty() };
    let mut v = th.take().unwrap_or_else(|| vec![h; tris.len()]);
    let mut n = 0usize;
    for (t, x) in tris.iter().zip(v.iter_mut()) {
        let c = [0, 1, 2].map(|d| (t[0][d] + t[1][d] + t[2][d]) / 3.0);
        let old = *x;
        if z.feature_h.is_some() && feat.nearest_curve(c, z.feature_r).is_some() { *x = x.min(fh); }
        if c[1] > ty { *x = x.min(hh); }
        if *x < old { n += 1; }
    }
    let m = v.iter().cloned().fold(f64::INFINITY, f64::min);
    eprintln!("study zones: {n} of {} triangles refined, finest size {m:.4e}", tris.len());
    *th = Some(v);
    Some(m)
}
