// Written for solidcorex. Apache-2.0.
//! A part of no width: the coincidence `tol` read in a NURBS surface's parameters over a box,
//! by the bounds of its first partials there ([`slack`]). A uv point within that slack of a
//! side of the box is within `tol` of the side in space, so it is on the side, not past it:
//! the surface-surface trace takes it so for a piece's extent (`scx-ssi`'s field and
//! coincidence tests), and the curve-surface search for the extent's edge (`nurbs_hits`, row
//! PF2008).

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{About, EnclosureCause, NurbsSurface, NurbsSurfaceError};

/// How many times [`partial_bounds`] halves a box whose weights are not proved positive.
pub const WEIGHT_SPLITS: u32 = 6;

/// `|S_u|`, `|S_v|` and the largest second partial of `n` over `uv`, upper bounds.
///
/// A rational surface whose weights the enclosure cannot prove positive over the whole box
/// (a wide box of a high-degree net) is bisected, [`WEIGHT_SPLITS`] times at most, and the
/// halves' bounds joined: each half's bounds hold over it, so their larger holds over both.
#[must_use]
pub fn partial_bounds(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<([f64; 2], f64)> {
    let whole = [
        Ivl::new(uv.x_min(), uv.x_max()),
        Ivl::new(uv.y_min(), uv.y_max()),
    ];
    let ([ju, jv], d2) = jet_bounds(n, whole, whole, WEIGHT_SPLITS)?;
    (ju.is_finite() && jv.is_finite() && d2.is_finite()).then_some(([up(ju), up(jv)], up(d2)))
}

/// The coincidence `tol` in the uv of `n` over `e`, by the bound of its first partials: the
/// slack of a part of no width (0 where there is no bound, so nothing is taken as on a side).
/// One slack for both directions, the smaller of [`slack_uv`]'s.
#[must_use]
pub fn slack(n: &NurbsSurface<3>, e: &Extent2d, tol: f64) -> f64 {
    let [su, sv] = slack_uv(n, e, tol);
    su.min(sv)
}

/// The coincidence `tol` in the uv of `n` over `e` in each direction: `tol / |S_u|` across a
/// u side and `tol / |S_v|` across a v side, by the bounds of the first partials over `e`
/// (`[0, 0]` where there is no bound). A point moved off a u side by at most the u slack, v
/// fixed, along a segment where `|S_u|` is so bounded, moves within `tol` in space; on a
/// patch whose speeds differ a lot, the larger speed's slack would hold the slower direction
/// to a fraction of `tol` (row PF2739).
#[must_use]
pub fn slack_uv(n: &NurbsSurface<3>, e: &Extent2d, tol: f64) -> [f64; 2] {
    partial_bounds(n, e).map_or([0.0; 2], |(j, _)| j.map(|j| slack_of(j, tol)))
}

/// `tol / j` rounded down: the uv slack of a part of no width where `j` bounds the lengths of
/// the first partials (0 where `j` is not positive).
#[must_use]
pub fn slack_of(j: f64, tol: f64) -> f64 {
    if j > 0.0 {
        (Ivl::from(tol) / Ivl::from(j)).lo
    } else {
        0.0
    }
}

/// `x` rounded up past the rounding of a short sum of products.
fn up(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// [`partial_bounds`]' norms over `b`, before rounding up, halving `b` across its wider
/// side (relative to `whole`) where the weights are not proved positive, `depth` times at
/// most.
fn jet_bounds(
    n: &NurbsSurface<3>,
    b: [Ivl; 2],
    whole: [Ivl; 2],
    depth: u32,
) -> Option<([f64; 2], f64)> {
    match n.partials_over::<2>(b, 0, About::Middle) {
        Ok(jet) => {
            let norm = |v: Option<[Ivl; 3]>| v.map(|[x, y, z]| Vec3::new(x, y, z).norm().hi);
            let ju = norm(jet.get(1, 0))?;
            let jv = norm(jet.get(0, 1))?;
            let d2 = norm(jet.get(2, 0))?
                .max(norm(jet.get(1, 1))?)
                .max(norm(jet.get(0, 2))?);
            // Not finite (NaN included) is no bound: refused here, so the joins below
            // never drop one.
            (ju.is_finite() && jv.is_finite() && d2.is_finite()).then_some(([ju, jv], d2))
        }
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let halves = weight_halves(b, whole);
            let ([au, av], ad) = jet_bounds(n, halves[0], whole, depth - 1)?;
            let ([bu, bv], bd) = jet_bounds(n, halves[1], whole, depth - 1)?;
            Some(([au.max(bu), av.max(bv)], ad.max(bd)))
        }
        Err(_) => None,
    }
}

/// `b` halved across its wider side, relative to `whole`: the split of a box whose weights
/// the enclosure cannot prove positive.
#[must_use]
pub fn weight_halves(b: [Ivl; 2], whole: [Ivl; 2]) -> [[Ivl; 2]; 2] {
    let [u, v] = b;
    let rel = |x: Ivl, w: Ivl| (x.hi - x.lo) / (w.hi - w.lo).max(f64::MIN_POSITIVE);
    if rel(u, whole[0]) >= rel(v, whole[1]) {
        let m = u.mid();
        [[Ivl::new(u.lo, m), v], [Ivl::new(m, u.hi), v]]
    } else {
        let m = v.mid();
        [[u, Ivl::new(v.lo, m)], [u, Ivl::new(m, v.hi)]]
    }
}
