// Written for solidcorex. Apache-2.0.
//! How the viewer shows a body's bending (PF5922): the display modes both views share, the
//! curvature read from each face's exact surface at the mesh's vertices (never from the mesh),
//! the colour map and its shared symmetric scale, the faces' iso-parametric lines, and the
//! normals.
//!
//! # Sign convention
//!
//! A face's curvature is read about the face's outward normal (the one the mesh draws, the
//! side the viewer looks from), and **convex is positive**: a sphere of radius `r` seen from
//! outside has both principal curvatures `+1 / r`, mean `+1 / r` and Gaussian `+1 / r^2`; the
//! inside of a hollow (a bore, a fillet's concave side) has negative mean curvature; a saddle
//! has negative Gaussian curvature; a plane or the flat direction of a cylinder reads zero.
//! `k_max >= k_min`. Units: 1/mm for mean and principal, 1/mm^2 for Gaussian.

use std::collections::HashMap;

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::section::Setting;

/// What the faces are coloured or drawn by.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DisplayMode {
    /// The surface's kind (plane, cylinder, ...): the viewer's colouring before PF5922.
    #[default]
    Kind,
    /// Mean curvature `(k_max + k_min) / 2`.
    Mean,
    /// Gaussian curvature `k_max * k_min`.
    Gauss,
    /// The larger principal curvature.
    Max,
    /// The smaller principal curvature.
    Min,
    /// Zebra stripes: a striped environment reflected in the faces; a stripe that runs on
    /// across an edge is tangent-continuous there, and one that also bends smoothly is
    /// curvature-continuous.
    Zebra,
    /// Each face's iso-parametric `u` and `v` lines.
    Iso,
}

impl DisplayMode {
    /// Every mode, in the menu's order.
    pub const ALL: [Self; 7] = [
        Self::Kind,
        Self::Mean,
        Self::Gauss,
        Self::Max,
        Self::Min,
        Self::Zebra,
        Self::Iso,
    ];

    /// The mode's name in the page's address.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Kind => "kind",
            Self::Mean => "mean",
            Self::Gauss => "gauss",
            Self::Max => "kmax",
            Self::Min => "kmin",
            Self::Zebra => "zebra",
            Self::Iso => "iso",
        }
    }

    /// The mode a name (as [`DisplayMode::name`]) is.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|m| m.name() == name)
    }

    /// The label the menu shows.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Kind => "surface kind",
            Self::Mean => "mean curvature",
            Self::Gauss => "Gaussian curvature",
            Self::Max => "max principal curvature",
            Self::Min => "min principal curvature",
            Self::Zebra => "zebra stripes",
            Self::Iso => "iso lines (u, v)",
        }
    }

    /// The unit of the curvature this mode maps, if it maps one.
    #[must_use]
    pub const fn unit(self) -> Option<&'static str> {
        match self {
            Self::Mean | Self::Max | Self::Min => Some("1/mm"),
            Self::Gauss => Some("1/mm^2"),
            _ => None,
        }
    }

    /// The value this mode maps at a corner whose principal curvatures are `k`
    /// (`[k_max, k_min]`); `None` for a mode that maps none.
    #[must_use]
    pub fn value(self, k: [f64; 2]) -> Option<f64> {
        match self {
            Self::Mean => Some(0.5 * (k[0] + k[1])),
            Self::Gauss => Some(k[0] * k[1]),
            Self::Max => Some(k[0]),
            Self::Min => Some(k[1]),
            _ => None,
        }
    }

    /// [`DisplayMode::value`] of a corner that may have none.
    #[must_use]
    pub fn value_at(self, k: Option<[f64; 2]>) -> Option<f64> {
        k.and_then(|k| self.value(k))
    }

    /// How the shader draws the faces: 0 lit by the head light, 1 zebra, 2 the colour nearly
    /// as given (a colour map is data, not shading).
    #[must_use]
    pub const fn shade(self) -> f32 {
        match self {
            Self::Zebra => 1.0,
            Self::Mean | Self::Gauss | Self::Max | Self::Min => 2.0,
            _ => 0.0,
        }
    }
}

/// What the viewer shows, shared by both views and carried in the page's address
/// (`view=kmax&normals=1`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct View {
    /// The faces' colouring or drawing.
    pub mode: DisplayMode,
    /// Whether each mesh vertex's normal is drawn as a short stroke.
    pub normals: bool,
    /// The plane the body is cut open by (PF10127).
    pub section: Setting,
}

impl View {
    /// The address fragment's pairs for this view (`&view=..`, `&normals=1` and the section's
    /// [`Setting::fragment`], nothing for the default), to append to a fragment.
    #[must_use]
    pub fn fragment(self) -> String {
        let mut s = String::new();
        if self.mode != DisplayMode::Kind {
            s.push_str("&view=");
            s.push_str(self.mode.name());
        }
        if self.normals {
            s.push_str("&normals=1");
        }
        s.push_str(&self.section.fragment());
        s
    }

    /// The view an address fragment names (the default where it names none).
    #[must_use]
    pub fn of_fragment(fragment: &str) -> Self {
        let mut v = Self::default();
        for pair in fragment.trim_start_matches('#').split('&') {
            match pair.split_once('=') {
                Some(("view", m)) => v.mode = DisplayMode::named(m).unwrap_or_default(),
                Some(("normals", n)) => v.normals = n == "1",
                Some((k, x)) => v.section.read(k, x),
                None => {}
            }
        }
        v
    }

    /// Whether `key` is one of this view's keys in an address (not a case parameter).
    #[must_use]
    pub fn is_key(key: &str) -> bool {
        matches!(key, "view" | "normals") || Setting::is_key(key)
    }
}

/// One triangle corner as the display modes read it, from its face's exact surface.
#[derive(Debug, Clone, Copy)]
pub struct Corner {
    /// The surface parameters, a periodic direction turned to lie within half a period of the
    /// triangle's first corner (NaN where the surface has no foot within the mesh's reach).
    pub uv: [f64; 2],
    /// The principal curvatures `[k_max, k_min]` by this module's sign convention (NaN where
    /// the surface has no normal or the partials are degenerate: a cone's apex).
    pub k: [f64; 2],
}

/// Equal as bits: a corner with no value (NaN) is the same as itself, so a scene read back from
/// a message compares equal to the one sent.
impl PartialEq for Corner {
    fn eq(&self, o: &Self) -> bool {
        self.uv
            .iter()
            .zip(&o.uv)
            .all(|(a, b)| a.to_bits() == b.to_bits())
            && self
                .k
                .iter()
                .zip(&o.k)
                .all(|(a, b)| a.to_bits() == b.to_bits())
    }
}

/// The exact-surface data the display modes need, parallel to a [`crate::scene::Scene`]'s
/// triangles and faces. Empty (no corners) where it was not read: the modes then draw grey.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Bend {
    /// Each triangle's corners, as the mesh lists them.
    pub corners: Vec<[Corner; 3]>,
    /// Each face's iso lines: for `u` then `v`, the origin and step of lines at
    /// `origin + m * step` (step 0: none).
    pub iso: Vec<[[f64; 2]; 2]>,
}

/// Interior iso lines across a face's parameter range, and per period of a periodic one.
const ISO_BANDS: f64 = 8.0;
const ISO_BANDS_PERIODIC: f64 = 12.0;

/// The principal curvatures of `surface` at `uv`, `[k_max, k_min]`, about `outward` (the face's
/// outward direction at that point; only its side of the surface's own normal is read), convex
/// positive (see the module).
#[must_use]
pub fn principal_display(surface: &Surface, uv: Point2, outward: [f64; 3]) -> Option<[f64; 2]> {
    let n = surface.normal(uv, [Approach::Above; 2])?.as_vec();
    let along = n.x * outward[0] + n.y * outward[1] + n.z * outward[2];
    if along == 0.0 || !along.is_finite() {
        return None;
    }
    let s = along.signum();
    let k = surface.principal_curvatures(uv, [Approach::Above; 2])?;
    let (a, b) = (-s * k[0], -s * k[1]);
    Some(if a >= b { [a, b] } else { [b, a] })
}

impl Bend {
    /// Reads `body`'s faces at the mesh's vertices: `triangles` index `positions`, each
    /// triangle `t` is on face slot `face_of[t]` (the body's face order) and has corner
    /// normals `normals[t]` (the outward side).
    #[must_use]
    pub fn of(
        body: &Brep,
        positions: &[[f64; 3]],
        triangles: &[[u32; 3]],
        normals: &[[[f64; 3]; 3]],
        face_of: &[usize],
    ) -> Self {
        let surfaces: Vec<&Surface> = body.faces().map(scx_brep::Face::surface).collect();
        let periods: Vec<[Option<f64>; 2]> = surfaces
            .iter()
            .map(|s| {
                let d = s.domain();
                [d.u.period(), d.v.period()]
            })
            .collect();
        // each (face, point) read once: its raw parameters and curvatures
        let mut cache: HashMap<(usize, u32), Option<Foot>> = HashMap::new();
        let mut corners = Vec::with_capacity(triangles.len());
        let mut range: Vec<[Span; 2]> = vec![[Span::NONE; 2]; surfaces.len()];
        for (t, tri) in triangles.iter().enumerate() {
            let (Some(&f), Some(n)) = (face_of.get(t), normals.get(t)) else {
                corners.push([nan_corner(); 3]);
                continue;
            };
            let mut c = [nan_corner(); 3];
            let mut first: Option<[f64; 2]> = None;
            for ((slot, &k), nj) in c.iter_mut().zip(tri).zip(n) {
                let (Some(surface), Some(p)) = (surfaces.get(f), positions.get(k as usize)) else {
                    continue;
                };
                let read = *cache.entry((f, k)).or_insert_with(|| {
                    let at = surface
                        .chart_parameters(
                            Point3::new(p[0], p[1], p[2]),
                            None,
                            f64::INFINITY,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .ok()
                        .flatten()?;
                    let kk = principal_display(surface, at, *nj).unwrap_or([f64::NAN; 2]);
                    Some((at, kk))
                });
                let Some((mut at, mut kk)) = read else {
                    continue;
                };
                if kk[0].is_nan() {
                    // no value at this very point (a pole, an apex: the partials are
                    // degenerate): read the surface a hair toward the triangle's middle
                    if let Some((a2, k2)) = nudged(surface, p, tri, positions, *nj) {
                        (at, kk) = (a2, k2);
                    }
                }
                let [qu, qv] = periods.get(f).copied().unwrap_or([None, None]);
                // a periodic direction turned to lie within half a period of the first corner
                let uv = match first {
                    Some([u0, v0]) => [turn(at.x, u0, qu), turn(at.y, v0, qv)],
                    None => [at.x, at.y],
                };
                first = first.or(Some(uv));
                if let Some([ru, rv]) = range.get_mut(f) {
                    if qu.is_none() {
                        ru.take(uv[0]);
                    }
                    if qv.is_none() {
                        rv.take(uv[1]);
                    }
                }
                *slot = Corner { uv, k: kk };
            }
            corners.push(c);
        }
        let iso = range
            .iter()
            .zip(&periods)
            .map(|([ru, rv], [qu, qv])| [iso_of(*ru, *qu), iso_of(*rv, *qv)])
            .collect();
        Self { corners, iso }
    }
}

/// How far toward the triangle's middle a degenerate corner is read (a share of the way).
const NUDGE: f64 = 1e-4;

/// The parameters and curvatures of `surface` at the foot of a point `NUDGE` of the way from
/// `p` to the middle of the triangle `tri`.
fn nudged(
    surface: &Surface,
    p: &[f64; 3],
    tri: &[u32; 3],
    positions: &[[f64; 3]],
    outward: [f64; 3],
) -> Option<Foot> {
    let mut mid = [0.0; 3];
    for k in tri {
        let q = positions.get(*k as usize)?;
        mid = [
            mid[0] + q[0] / 3.0,
            mid[1] + q[1] / 3.0,
            mid[2] + q[2] / 3.0,
        ];
    }
    let [x, y, z] = lerp(*p, mid, NUDGE);
    let at = surface
        .chart_parameters(
            Point3::new(x, y, z),
            None,
            f64::INFINITY,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .ok()
        .flatten()?;
    Some((at, principal_display(surface, at, outward)?))
}

/// A face's principal curvatures and parameters at a mesh point.
type Foot = (Point2, [f64; 2]);

/// The range of the parameters read in one direction.
#[derive(Clone, Copy)]
struct Span {
    lo: f64,
    hi: f64,
}

impl Span {
    const NONE: Self = Self {
        lo: f64::INFINITY,
        hi: f64::NEG_INFINITY,
    };

    fn take(&mut self, x: f64) {
        self.lo = self.lo.min(x);
        self.hi = self.hi.max(x);
    }
}

/// `x` turned by whole periods to lie nearest `near`.
fn turn(x: f64, near: f64, period: Option<f64>) -> f64 {
    match period {
        Some(q) if q > 0.0 => x - ((x - near) / q).round() * q,
        _ => x,
    }
}

/// The iso lines of one direction: a periodic one's every `period / ISO_BANDS_PERIODIC`, else
/// `ISO_BANDS` between the range's ends.
fn iso_of(r: Span, period: Option<f64>) -> [f64; 2] {
    match period {
        Some(q) if q > 0.0 => [0.0, q / ISO_BANDS_PERIODIC],
        _ if r.hi > r.lo => [r.lo, (r.hi - r.lo) / (ISO_BANDS + 1.0)],
        _ => [0.0, 0.0],
    }
}

const fn nan_corner() -> Corner {
    Corner {
        uv: [f64::NAN; 2],
        k: [f64::NAN; 2],
    }
}

/// The colour of a corner's value `v` on a diverging map over `[-scale, scale]`: blue for
/// negative, white at zero, red for positive, clamped at the ends; grey where there is none.
#[must_use]
pub fn map_colour(v: f64, scale: f64) -> [u8; 3] {
    if !v.is_finite() || scale.is_nan() || scale <= 0.0 {
        return [140, 140, 140];
    }
    let t = (v / scale).clamp(-1.0, 1.0);
    let (end, a) = if t < 0.0 {
        ([33.0, 80.0, 190.0], -t)
    } else {
        ([205.0, 35.0, 35.0], t)
    };
    let mix = |e: f64| (255.0 + (e - 255.0) * a).round().clamp(0.0, 255.0) as u8;
    [mix(end[0]), mix(end[1]), mix(end[2])]
}

/// The shared symmetric scale for `mode`: the largest, over `bends`, of the 98th percentile of
/// the nonzero `|value|` (values under a millionth of the largest count as zero, so a body of
/// mostly flat faces still shows its curved ones). Zero where nothing bends.
#[must_use]
pub fn shared_scale(mode: DisplayMode, bends: &[&Bend]) -> f64 {
    let mut best = 0.0_f64;
    for b in bends {
        let mut v: Vec<f64> = b
            .corners
            .iter()
            .flatten()
            .filter_map(|c| mode.value(c.k))
            .filter(|x| x.is_finite())
            .map(f64::abs)
            .collect();
        let max = v.iter().copied().fold(0.0, f64::max);
        v.retain(|x| *x > 1e-6 * max);
        if v.is_empty() {
            continue;
        }
        v.sort_by(f64::total_cmp);
        let i = ((v.len() - 1) * 98).div_ceil(100);
        best = best.max(v.get(i).copied().unwrap_or(max));
    }
    best
}

/// The iso-line segments of the triangle with corner parameters `uv` and positions `p`: for
/// `u` then `v`, each line of the face's `iso` it crosses, as two points on the triangle.
#[must_use]
pub fn iso_segments(
    uv: [[f64; 2]; 3],
    p: [[f64; 3]; 3],
    iso: [[f64; 2]; 2],
) -> Vec<(usize, [[f64; 3]; 2])> {
    let mut out = Vec::new();
    let (u, v) = (uv.map(|c| c[0]), uv.map(|c| c[1]));
    for (d, (vals, [origin, step])) in [u, v].into_iter().zip(iso).enumerate() {
        if step.is_nan() || step <= 0.0 || vals.iter().any(|x| !x.is_finite()) {
            continue;
        }
        let lo = vals.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let (m0, m1) = (
            ((lo - origin) / step).ceil(),
            ((hi - origin) / step).floor(),
        );
        // a periodic face's range could span many lines only by a failed unwrap: skip
        if m1 - m0 >= 64.0 {
            continue;
        }
        let [x, y, z] = vals;
        let [pa, pb, pc] = p;
        let mut m = m0;
        while m <= m1 {
            let c = origin + m * step;
            let hits: Vec<[f64; 3]> = [(x, pa, y, pb), (y, pb, z, pc), (z, pc, x, pa)]
                .into_iter()
                .filter(|(a, _, b, _)| (a - c) * (b - c) < 0.0)
                .map(|(a, pa, b, pb)| lerp(pa, pb, (c - a) / (b - a)))
                .collect();
            if let [a, b] = hits.as_slice() {
                out.push((d, [*a, *b]));
            }
            m += 1.0;
        }
    }
    out
}

/// The point `t` of the way from `a` to `b`.
#[must_use]
pub fn lerp(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    [ax + t * (bx - ax), ay + t * (by - ay), az + t * (bz - az)]
}

/// The text of a legend's end labels for `scale`: `-s`, `0`, `+s`.
#[must_use]
pub fn scale_label(v: f64) -> String {
    if v == 0.0 {
        "0".to_string()
    } else {
        format!("{v:+.3e}")
    }
}

/// The colour of iso lines of `u` and of `v` (sRGB).
pub const ISO_COLOURS: [[u8; 3]; 2] = [[170, 30, 30], [30, 60, 170]];

/// The colour of the normals' strokes (sRGB).
pub const NORMAL_COLOUR: [u8; 3] = [20, 130, 40];

/// A normal's stroke's length as a share of the scene's radius.
pub const NORMAL_LENGTH: f64 = 0.05;

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Plane, Sphere, Torus};

    const R: f64 = 2.5;

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-9 * (1.0 + b.abs()), "{a} vs {b}");
    }

    fn at(s: &Surface, uv: (f64, f64)) -> ([f64; 3], Point2) {
        let uv = Point2::new(uv.0, uv.1);
        let p = s.point(uv);
        ([p.x, p.y, p.z], uv)
    }

    /// The outward direction of a sphere/cylinder/torus at a point, as a vector away from
    /// its axis or centre.
    fn away(p: [f64; 3], c: [f64; 3]) -> [f64; 3] {
        [p[0] - c[0], p[1] - c[1], p[2] - c[2]]
    }

    #[test]
    fn a_plane_is_flat_on_either_side() {
        let s = Surface::from(Plane::new(Frame::WORLD));
        let (_, uv) = at(&s, (1.0, -2.0));
        for o in [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]] {
            let k = principal_display(&s, uv, o).unwrap();
            close(k[0], 0.0);
            close(k[1], 0.0);
        }
    }

    #[test]
    fn a_sphere_seen_from_outside_is_convex_positive_and_from_inside_negative() {
        for sense in [Sense::Forward, Sense::Reversed] {
            let s = Surface::from(Sphere::new(Frame::WORLD, Length::from_mm(R), sense).unwrap());
            let (p, uv) = at(&s, (0.7, 0.4));
            let out = away(p, [0.0; 3]);
            let k = principal_display(&s, uv, out).unwrap();
            close(k[0], 1.0 / R);
            close(k[1], 1.0 / R);
            let k = principal_display(&s, uv, out.map(|x| -x)).unwrap();
            close(k[0], -1.0 / R);
            close(k[1], -1.0 / R);
            // mean 1/R and Gaussian 1/R^2 outside; Gaussian stays positive inside
            let k = principal_display(&s, uv, out).unwrap();
            close(DisplayMode::Mean.value(k).unwrap(), 1.0 / R);
            close(DisplayMode::Gauss.value(k).unwrap(), 1.0 / (R * R));
        }
    }

    #[test]
    fn a_cylinder_bends_one_way_only() {
        let s =
            Surface::from(Cylinder::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap());
        let (p, uv) = at(&s, (1.1, 3.0));
        let out = away([p[0], p[1], 0.0], [0.0; 3]);
        let k = principal_display(&s, uv, out).unwrap();
        close(k[0], 1.0 / R);
        close(k[1], 0.0);
        close(DisplayMode::Mean.value(k).unwrap(), 0.5 / R);
        close(DisplayMode::Gauss.value(k).unwrap(), 0.0);
        // from inside (a bore): the bending is concave
        let k = principal_display(&s, uv, out.map(|x| -x)).unwrap();
        close(k[0], 0.0);
        close(k[1], -1.0 / R);
    }

    #[test]
    fn a_torus_is_convex_outside_and_saddle_inside() {
        let (major, minor) = (6.0, 1.5);
        let s = Surface::from(
            Torus::new(
                Frame::WORLD,
                Length::from_mm(major),
                Length::from_mm(minor),
                Sense::Forward,
            )
            .unwrap(),
        );
        // (the torus's u and v are in turns) the outer equator (v = 0): both ways convex, the around-the-axis bend 1/(major+minor)
        let (p, uv) = at(&s, (0.15, 0.0));
        let out = away(p, [0.0; 3]);
        let k = principal_display(&s, uv, out).unwrap();
        close(k[0], 1.0 / minor);
        close(k[1], 1.0 / (major + minor));
        close(
            DisplayMode::Gauss.value(k).unwrap(),
            1.0 / (minor * (major + minor)),
        );
        // the inner equator (v = 1/2): the hole's side, where the surface is a saddle
        let (p, uv) = at(&s, (0.15, 0.5));
        let phi = 0.15 * std::f64::consts::TAU;
        let cx = [
            major * scx_num::fmath::cos(phi),
            major * scx_num::fmath::sin(phi),
            0.0,
        ];
        let out = away(p, cx);
        let k = principal_display(&s, uv, out).unwrap();
        close(k[0], 1.0 / minor);
        close(k[1], -1.0 / (major - minor));
        assert!(DisplayMode::Gauss.value(k).unwrap() < 0.0);
        close(
            DisplayMode::Gauss.value(k).unwrap(),
            -1.0 / (minor * (major - minor)),
        );
    }

    #[test]
    fn the_map_is_symmetric_white_at_zero_and_clamped() {
        assert_eq!(map_colour(0.0, 2.0), [255, 255, 255]);
        assert_eq!(map_colour(5.0, 2.0), map_colour(2.0, 2.0));
        let (pos, neg) = (map_colour(1.0, 2.0), map_colour(-1.0, 2.0));
        assert!(
            pos[0] > pos[2] && neg[2] > neg[0],
            "red for positive, blue for negative"
        );
        assert_eq!(map_colour(f64::NAN, 2.0), [140, 140, 140]);
    }

    #[test]
    fn the_shared_scale_is_the_larger_of_the_two_bodies() {
        let one = |k: f64| Bend {
            corners: vec![
                [Corner {
                    uv: [0.0; 2],
                    k: [k, k],
                }; 3],
            ],
            iso: Vec::new(),
        };
        let (a, b) = (one(1.0), one(4.0));
        close(shared_scale(DisplayMode::Mean, &[&a, &b]), 4.0);
        close(shared_scale(DisplayMode::Gauss, &[&a, &b]), 16.0);
        close(shared_scale(DisplayMode::Mean, &[&Bend::default()]), 0.0);
    }

    #[test]
    fn an_iso_line_crosses_a_triangle_where_its_parameter_does() {
        let uv = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]];
        let p = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        let seg = iso_segments(uv, p, [[0.0, 1.0], [0.0, 0.0]]);
        assert_eq!(seg.len(), 1); // u = 1 only (u = 0 and 2 touch corners, not cross)
        let (d, [a, b]) = seg[0];
        assert_eq!(d, 0);
        close(a[0], 1.0);
        close(b[0], 1.0);
    }

    #[test]
    fn the_view_round_trips_in_the_address() {
        for mode in DisplayMode::ALL {
            for normals in [false, true] {
                let v = View {
                    mode,
                    normals,
                    ..View::default()
                };
                let f = format!("#case=c&a=1&mode=sample{}", v.fragment());
                assert_eq!(View::of_fragment(&f), v, "{f}");
            }
        }
        assert_eq!(View::of_fragment("#case=c&view=nonsense"), View::default());
    }
}
