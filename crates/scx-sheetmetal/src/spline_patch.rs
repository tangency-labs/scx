// Written for solidcorex. Apache-2.0.
//! A developed patch of a certified-flat surface (ported from the pin's `develop/patch.rs`): the
//! bounds of the neutral surface over a parameter box.
//!
//! The neutral surface is the flat's B-spline offset by `depth` along its normal. Over a box it
//! has a proved stretch (`|D w| <= stretch |w|`), shrink (`|D w| >= shrink |w|`) and bend
//! (normal curvature at most `bend`), from the first form's eigenvalues and the shape
//! operator's. The box's cells are the flat's certified cells only.
//!
//! | pin (`develop/patch.rs`) | here |
//! |---|---|
//! | `patch(&Flat, depth, box) -> Result<Result<Patch, Unproved>>` | [`patch`]`(&SplineFlat, depth, box) -> Result<Result<Patch, Unproved>, NurbsSurfaceError>` |
//! | `tangents` (Weingarten in doubles) | [`tangents`] |
//! | `parts_of`, `certified_parts`, `cell_patch`, `comb` | the same, `parts_of` over a [`KnotVector`] |
//! | `nurbs_partials_over_piece(.., 2)` | [`NurbsSurface::partials_over_piece`]`::<2>` about the origin |
//! | `Unproved { Singular, Focal, Off }` | [`Unproved`] |
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §3-2,
//! §3-3 (the shape operator, Weingarten's equations); H. Pottmann and J. Wallner,
//! *Computational Line Geometry* (2001), §6.1 (parallel surfaces); R. E. Moore, *Interval
//! Analysis* (1966), for the enclosures.
//!
//! No recursion. The knot spans a box needs are the flat's knot spans, at most the knot count of
//! each direction.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{About, NurbsSurface, NurbsSurfaceError, ParamAxis};

use crate::spline_flat::SplineFlat;

/// Bounds over a parameter box of the neutral surface `S + depth n` and its parameters:
/// `|D(w)| <= stretch |w|` and `|D(w)| >= shrink |w|` for its differential `D`, and no normal
/// curvature above `bend`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Patch {
    /// The largest stretch of the differential over the box.
    pub(crate) stretch: f64,
    /// The least shrink of the differential over the box.
    pub(crate) shrink: f64,
    /// The largest magnitude of the normal curvature over the box.
    pub(crate) bend: f64,
}

/// Why a box has no bounds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unproved {
    /// The normal `S_u x S_v` is not proved non-zero.
    Singular,
    /// The depth is not proved short of a centre of curvature.
    Focal,
    /// The box is not inside the certified cells (or not inside the knots).
    Off,
}

impl core::fmt::Display for Unproved {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Singular => "the surface normal is not proved non-zero",
            Self::Focal => "the depth is not proved short of the centres of curvature",
            Self::Off => "the box is not inside the certified cells",
        })
    }
}

/// The neutral surface's partials at a point, in doubles (a solver's step, no proof).
pub(crate) struct Tangents {
    /// The neutral surface's `d/du`.
    pub(crate) du: Vec3,
    /// The neutral surface's `d/dv`.
    pub(crate) dv: Vec3,
    /// The unit normal (read by the tests of the Weingarten step).
    #[cfg(test)]
    pub(crate) normal: Vec3,
}

/// One knot span of a direction with the part of a box in it.
type Part = (usize, [f64; 2]);

/// The knot spans of one direction a box needs, each with the part of the box in it, as
/// alternatives: one, the spans the box overlaps inside; or, for a box that is a single knot,
/// each span that knot bounds on its own (either closed span holds it), the lowest first. A span
/// the box only touches at its end is not needed. `None` for a box not inside the knots.
fn parts_of(kv: &KnotVector, b: Ivl) -> Option<Vec<Vec<Part>>> {
    let knots = kv.knots();
    let (p, n) = (kv.degree(), kv.point_count());
    let (Some(&first), Some(&last)) = (knots.get(p), knots.get(n)) else {
        return None;
    };
    let (lo, hi) = (b.lo, b.hi);
    if !(first <= lo && lo <= hi && hi <= last) {
        return None;
    }
    let span = |k: usize| match (knots.get(k), knots.get(k + 1)) {
        (Some(&a), Some(&c)) if a < c => Some((k, [a.max(lo), c.min(hi)], a, c)),
        _ => None,
    };
    let inside: Vec<Part> = (p..n)
        .filter_map(span)
        .filter(|&(_, _, a, c)| a < hi && lo < c)
        .map(|(k, part, _, _)| (k, part))
        .collect();
    if !inside.is_empty() {
        return Some(vec![inside]);
    }
    let bounded: Vec<Vec<Part>> = (p..n)
        .filter_map(span)
        .filter(|&(_, _, a, c)| a <= lo && hi <= c)
        .map(|(k, part, _, _)| vec![(k, part)])
        .collect();
    (!bounded.is_empty()).then_some(bounded)
}

/// The parts of the box `bx` in each direction whose cells are all certified: the first such
/// choice among [`parts_of`]'s alternatives; `None` when no choice is.
fn certified_parts(flat: &SplineFlat<'_>, bx: [Ivl; 2]) -> Option<(Vec<Part>, Vec<Part>)> {
    let s = flat.surface();
    let us = parts_of(s.knot_vector(ParamAxis::U), bx[0])?;
    let vs = parts_of(s.knot_vector(ParamAxis::V), bx[1])?;
    us.iter()
        .flat_map(|u| vs.iter().map(move |v| (u, v)))
        .find(|(u, v)| {
            u.iter()
                .all(|&(ku, _)| v.iter().all(|&(kv, _)| flat.covers([ku, kv])))
        })
        .map(|(u, v)| (u.clone(), v.clone()))
}

/// The partials of order 2 of one cell's piece over its part of the box.
fn partials(
    surface: &NurbsSurface<3>,
    (ku, [ua, ub]): Part,
    (kv, [va, vb]): Part,
) -> Result<[Vec3<Ivl>; 6], NurbsSurfaceError> {
    let pd = surface.partials_over_piece::<2>(
        [ku, kv],
        [Ivl::new(ua, ub), Ivl::new(va, vb)],
        About::Origin,
    )?;
    let at = |a: usize, b: usize| {
        let [x, y, z] = pd.get(a, b).unwrap_or([Ivl::whole(); 3]);
        Vec3::new(x, y, z)
    };
    Ok([at(1, 0), at(0, 1), at(2, 0), at(1, 1), at(0, 2), at(0, 0)])
}

/// The bounds of one cell's piece from its partials of order 2.
fn cell_patch(pd: &[Vec3<Ivl>; 6], depth: f64) -> Result<Patch, Unproved> {
    let [su, sv, suu, suv, svv, _] = *pd;
    let e = su.dot(su);
    let f = su.dot(sv);
    let g = sv.dot(sv);
    let nv = su.cross(sv);
    let w2 = nv.dot(nv);
    if w2.lo.is_nan() || w2.lo <= 0.0 {
        return Err(Unproved::Singular);
    }
    let len = w2.sqrt();
    let nh = nv.map(|x| x / len);
    let l = suu.dot(nh);
    let m = suv.dot(nh);
    let n = svv.dot(nh);
    let two = Ivl::from(2.0);
    let kappa = (e * n - two * f * m + g * l) / w2;
    let focus = Ivl::from(1.0) - Ivl::from(depth) * kappa;
    if focus.lo.is_nan() || focus.lo <= 0.0 {
        return Err(Unproved::Focal);
    }
    let diff = e - g;
    let lmax = (e + g + (diff * diff + Ivl::from(4.0) * f * f).sqrt()) / two;
    let lmin = w2 / lmax;
    let stretch = (lmax.sqrt() * Ivl::from(focus.hi.max(1.0))).hi;
    let shrink = (lmin.sqrt() * Ivl::from(focus.lo.min(1.0))).lo;
    let bend = (kappa / focus).mag();
    if !(stretch.is_finite() && bend.is_finite() && shrink.is_finite() && shrink > 0.0) {
        return Err(Unproved::Singular);
    }
    Ok(Patch {
        stretch,
        shrink,
        bend,
    })
}

/// The bounds of the neutral surface of `flat` at `depth` over the parameter box `bx`, taken
/// over the cells the box needs ([`parts_of`]); a box not inside the knots, or needing a cell
/// that is not certified, is `Off`.
///
/// # Errors
/// The surface's enclosure refusing a cell's piece; `Ok(Err(_))` names an unproved box.
pub(crate) fn patch(
    flat: &SplineFlat<'_>,
    depth: f64,
    bx: [Ivl; 2],
) -> Result<Result<Patch, Unproved>, NurbsSurfaceError> {
    let Some((us, vs)) = certified_parts(flat, bx) else {
        return Ok(Err(Unproved::Off));
    };
    let mut acc: Option<Patch> = None;
    for &u in &us {
        for &v in &vs {
            let pd = partials(flat.surface(), u, v)?;
            let cell = match cell_patch(&pd, depth) {
                Ok(p) => p,
                Err(why) => return Ok(Err(why)),
            };
            acc = Some(match acc {
                None => cell,
                Some(a) => Patch {
                    stretch: a.stretch.max(cell.stretch),
                    shrink: a.shrink.min(cell.shrink),
                    bend: a.bend.max(cell.bend),
                },
            });
        }
    }
    Ok(acc.ok_or(Unproved::Off))
}

/// The neutral surface's `d/du`, `d/dv` (and, for the tests, unit normal) at `uv`, in doubles,
/// from the first touched cell (the middles of the enclosures; no proof).
///
/// # Errors
/// The surface's enclosure refusing the cell's piece; `Ok(Err(_))` names an unproved point.
pub(crate) fn tangents(
    flat: &SplineFlat<'_>,
    depth: f64,
    uv: [f64; 2],
) -> Result<Result<Tangents, Unproved>, NurbsSurfaceError> {
    let Some((us, vs)) = certified_parts(flat, [Ivl::from(uv[0]), Ivl::from(uv[1])]) else {
        return Ok(Err(Unproved::Off));
    };
    let (Some(&u), Some(&v)) = (us.first(), vs.first()) else {
        return Ok(Err(Unproved::Off));
    };
    let pd = partials(flat.surface(), u, v)?;
    let [su_i, sv_i, suu_i, suv_i, svv_i, _] = pd;
    let nv = su_i.cross(sv_i);
    let w2 = nv.dot(nv);
    if w2.lo.is_nan() || w2.lo <= 0.0 {
        return Ok(Err(Unproved::Singular));
    }
    let len = w2.sqrt();
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
    let (su, sv) = (mid(su_i), mid(sv_i));
    let (suu, suv, svv) = (mid(suu_i), mid(suv_i), mid(svv_i));
    let normal = mid(nv.map(|x| x / len));
    let e = su.dot(su);
    let f = su.dot(sv);
    let g = sv.dot(sv);
    let l = suu.dot(normal);
    let m = suv.dot(normal);
    let n = svv.dot(normal);
    let d = e * g - f * f;
    if d.is_nan() || d <= 0.0 {
        return Ok(Err(Unproved::Singular));
    }
    let nu = comb((f * m - g * l) / d, su, (f * l - e * m) / d, sv);
    let nvec = comb((f * n - g * m) / d, su, (f * m - e * n) / d, sv);
    Ok(Ok(Tangents {
        du: comb(1.0, su, depth, nu),
        dv: comb(1.0, sv, depth, nvec),
        #[cfg(test)]
        normal,
    }))
}

/// `a p + b q`, componentwise.
fn comb(a: f64, p: Vec3, b: f64, q: Vec3) -> Vec3 {
    Vec3 {
        x: a * p.x + b * q.x,
        y: a * p.y + b * q.y,
        z: a * p.z + b * q.z,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spline_flat::certify_flat;
    use crate::test_surfaces::{AL, double_cone_cover, half_cone, right_cone};
    use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
    use scx_num::certified::gamma;
    use scx_num::fmath::{cos, sin, tan};

    const TIGHT: f64 = 1e-9;

    fn unit() -> [[f64; 2]; 2] {
        [[0.0, 1.0], [0.0, 1.0]]
    }

    fn point_box(u: f64, v: f64) -> [Ivl; 2] {
        [Ivl::from(u), Ivl::from(v)]
    }

    fn proved(flat: &SplineFlat<'_>, depth: f64, bx: [Ivl; 2]) -> Patch {
        patch(flat, depth, bx).unwrap().unwrap()
    }

    /// A cone's patch at (0.5, 0.5) is its closed form: `|S_u| = r q`, `|S_v| = 2 / cos AL` and
    /// `kappa = -cos AL / r`, with `r = 1 + tan AL` and `q = 4 (sqrt 2 - 1)`.
    #[test]
    fn a_cones_patch_at_a_point_is_its_closed_form() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let r = 1.0 + tan(AL);
        let q = 4.0 * (SQRT_2 - 1.0);
        let c = cos(AL);
        let g = gamma(64);
        let p = proved(&flat, 0.0, point_box(0.5, 0.5));
        assert!(p.stretch >= r * q * (1.0 - g) && p.stretch <= r * q * (1.0 + TIGHT));
        assert!(p.shrink >= 2.0 / c * (1.0 - TIGHT) && p.shrink <= 2.0 / c * (1.0 + g));
        assert!(p.bend >= c / r * (1.0 - g) && p.bend <= c / r * (1.0 + TIGHT));
        let rd = r + 0.25 * c;
        let p = proved(&flat, 0.25, point_box(0.5, 0.5));
        assert!(p.stretch >= rd * q * (1.0 - g) && p.stretch <= rd * q * (1.0 + TIGHT));
        assert!(p.shrink >= 2.0 / c * (1.0 - TIGHT) && p.shrink <= 2.0 / c * (1.0 + g));
        assert!(p.bend >= c / rd * (1.0 - g) && p.bend <= c / rd * (1.0 + TIGHT));
    }

    /// A wider box is never tighter, and holds the closed forms' extremes over it.
    #[test]
    fn a_wider_box_is_never_tighter() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let point = proved(&flat, 0.0, point_box(0.5, 0.5));
        let wide = proved(&flat, 0.0, [Ivl::new(0.4, 0.6), Ivl::new(0.4, 0.6)]);
        assert!(wide.stretch >= point.stretch);
        assert!(wide.shrink <= point.shrink);
        assert!(wide.bend >= point.bend);
        let q = 4.0 * (SQRT_2 - 1.0);
        let c = cos(AL);
        let g = gamma(64);
        assert!(wide.stretch >= (1.0 + 1.2 * tan(AL)) * q * (1.0 - g));
        assert!(wide.shrink <= 2.0 / c * (1.0 + g));
        assert!(wide.bend >= c / (1.0 + 0.8 * tan(AL)) * (1.0 - g));
    }

    /// A box across a knot line takes both cells, and the cone's curvature is the same on both.
    #[test]
    fn a_box_across_a_knot_line_takes_both_cells() {
        let s = half_cone();
        let flat = certify_flat(&s, [[0.0, 2.0], [0.0, 1.0]]).unwrap();
        let p = proved(&flat, 0.0, [Ivl::new(0.9, 1.1), Ivl::from(0.5)]);
        let r = 1.0 + tan(AL);
        assert!(p.bend >= cos(AL) / r * (1.0 - gamma(64)));
    }

    /// What is not proved is named: a focal depth, a singular point, a box off the cells.
    #[test]
    fn what_is_not_proved_is_named() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        assert_eq!(
            patch(&flat, -5.0, point_box(0.5, 0.5)).unwrap(),
            Err(Unproved::Focal)
        );
        assert_eq!(
            patch(&flat, 0.0, [Ivl::new(1.5, 1.6), Ivl::from(0.5)]).unwrap(),
            Err(Unproved::Off)
        );
        let c = double_cone_cover();
        let cover = certify_flat(&c, [[-1.0, 1.0], [-1.0, 1.0]]).unwrap();
        assert_eq!(
            patch(&cover, 0.0, point_box(0.0, 0.0)).unwrap(),
            Err(Unproved::Singular)
        );
    }

    /// The neutral partials at (0.5, 0.5) at depth 0.25 follow Weingarten's equations.
    #[test]
    fn the_neutral_partials_follow_weingarten() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let t = tangents(&flat, 0.25, [0.5, 0.5]).unwrap().unwrap();
        let r = 1.0 + tan(AL);
        let rd = r + 0.25 * cos(AL);
        let q = 4.0 * (SQRT_2 - 1.0);
        let c = cos(AL);
        let g = gamma(64) * 8.0;
        let near = |x: f64, e: f64| (x - e).abs() <= g * e.abs().max(1.0);
        assert!(near(t.du.length(), rd * q));
        assert!(near(t.dv.length(), 2.0 / c));
        assert!(t.du.dot(t.dv).abs() <= g);
        let n = [c * FRAC_1_SQRT_2, c * FRAC_1_SQRT_2, -sin(AL)];
        assert!(near(t.normal.x, n[0]) && near(t.normal.y, n[1]) && near(t.normal.z, n[2]));
    }

    /// A box reaching past the knots is not certified by its part inside them.
    #[test]
    fn a_box_past_the_knots_is_off() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        assert_eq!(
            patch(&flat, 0.0, [Ivl::new(0.9, 1.1), Ivl::from(0.5)]).unwrap(),
            Err(Unproved::Off)
        );
    }

    /// A box on a certified cell's closed boundary needs no cell it only touches there.
    #[test]
    fn a_box_on_a_certified_cells_boundary_is_proved() {
        let s = half_cone();
        let flat = certify_flat(&s, [[1.0, 2.0], [0.0, 1.0]]).unwrap();
        assert!(patch(&flat, 0.0, point_box(1.0, 0.5)).unwrap().is_ok());
        let edge = patch(&flat, 0.0, [Ivl::new(1.0, 1.1), Ivl::from(0.5)]).unwrap();
        assert!(edge.is_ok(), "{edge:?}");
        assert_eq!(
            patch(&flat, 0.0, [Ivl::new(0.9, 1.1), Ivl::from(0.5)]).unwrap(),
            Err(Unproved::Off)
        );
    }
}
