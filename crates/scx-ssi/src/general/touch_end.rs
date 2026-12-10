// Written for solidcorex. Apache-2.0.
//! A candidate node where the field path or the survey leaves the intersection unresolved
//! because the two surfaces touch there, classified before the march runs (row PF1102,
//! #21215).
//!
//! The offsets of two rounds that are both tangent to one plane (a tube's round and a
//! flare's, each tangent to the side the tube and the flare share) cross along curves that
//! pass where both touch the plane's offset: the surfaces are tangent there. The field path
//! cannot resolve the square around it, the survey's critical solve cannot isolate it, and
//! the march, which steps along `n_A x n_B`, cannot step onto it. The pin marches from its
//! transverse seeds (it skips a seed whose normals lie within 5 degrees, per seed) and ends
//! the trace where it stops. Here the point is first proved a common tangency, then
//! classified by the relative second fundamental form (the difference of the two surfaces'
//! shape operators in the common tangent plane), certified by interval enclosure
//! ([`Contact`], 12-05 ruling):
//!
//! - indefinite ([`Contact::Crossing`]): two branches cross there. The march traces the
//!   branches into it from both sides and joins them at a crossing node; it never ends a
//!   branch there;
//! - definite ([`Contact::Point`]): an isolated point contact, no curve passes;
//! - anything else ([`Contact::Undecided`]): a semi-definite form has a zero eigenvalue,
//!   which no enclosure proves, so it is never decided here, and the refusal stands.
//!
//! The point is found by Newton from the feet of the unresolved square's middle on each
//! surface: the feet's difference and the unit normals' difference have no part across the
//! common normal (four equations in the four parameters; a simple root wherever the two
//! surfaces' curvatures differ there, as they do where two tangent lines cross). Alternating
//! projection does not find it: where the two surfaces stay within the coincidence of each
//! other over a wide patch, it stops wherever it starts. The proof, at the point `P`
//! between the feet found (each inside its extent):
//!
//! - the surfaces are in contact: the gap's enclosure (the feet's distance, widened by the
//!   rounding of the points, the march's own allowance of `1024 eps` of their size) lies
//!   within the resolution (12-05 ruling: #21215's gaps of 4e-10 at a resolution of 1e-5
//!   are contact). An enclosure above the resolution is no contact and one straddling it is
//!   not decided: either way no touch is made, and the caller's refusal stands, as on main;
//! - the node's reach `r` covers the whole square: `P`'s distance from the square's middle
//!   plus the square's size, at least the resolution (the tangency need not lie inside the
//!   square: where the surfaces part only quadratically about it, the field path leaves a
//!   square anywhere in the patch within the coincidence of both), and at most the reach of
//!   a touch, the square root of the resolution times the points' size (the march's own
//!   bound beside a node);
//! - the normals at the feet are parallel to within the resolution over `r`:
//!   `|n_A x n_B| r` plus the rounding of the cross product is within the resolution, so
//!   the two tangent planes part by no more than it anywhere within the reach.
//!
//! The node's distance to the intersection is then `r`.

use scx_algo::krawczyk::{Invert, krawczyk_region, solve4};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::SurfaceError;

use crate::error::SsiError;

use super::sampled::turn;

mod corner;

pub(crate) use corner::{Arm, Clear, Corner, Hairpin};

/// The most Newton steps the finder takes: it stops earlier once a step moves the feet no
/// less than the one before (it has reached the rounding).
const STEPS: usize = 8;

/// A proved common tangency of the two surfaces, a crossing node the march's branches
/// arrive at.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct TouchEnd {
    /// The point, between the feet on the two surfaces.
    pub(crate) point: Point3,
    /// The feet's parameters on each surface, in the march's order.
    pub(crate) uv: [Point2; 2],
    /// The node's distance to the intersection: its reach.
    pub(crate) err: f64,
}

impl TouchEnd {
    /// The same end for the surfaces the other way round.
    pub(crate) const fn swapped(self) -> Self {
        Self {
            uv: [self.uv[1], self.uv[0]],
            ..self
        }
    }
}

/// The common tangency at the unresolved square of middle `at` and size `size`, and how the
/// surfaces meet there, at resolution `res` (module docs); `None` where no contact is proved.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`] from the feet's inversions: the answer
/// never depends on the budget, so they are passed up, not read as "no contact".
pub(crate) fn touch_end(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(TouchEnd, Contact)>, SsiError> {
    if !(size.is_finite() && res > 0.0) {
        return Ok(None);
    }
    // A touch on a crease corner of both nets is that corner pair, decided from the knots
    // before any Newton step (row PF2542, [`corner`]).
    // perf: a scan of both nets' crease knots per call (501 calls over the scx-ssi,
    // scx-boolean and scx-offset suites, 3 corner pairs), counted, not timed.
    if let Some(c) = corner::corner_pair([a, b], [ae, be], at, size, res)
        && let Some(t) = corner_at([a, b], at, size, res, c)
    {
        return Ok(Some(t));
    }
    let mut foot = |s: &Surface, e: &Extent2d| match s.invert(at, None, Some(e), budget, stop) {
        Ok(f) => Ok(Some(f.into_foot().at)),
        Err(SurfaceError::Exhausted(x)) => Err(SsiError::Budget(x)),
        Err(SurfaceError::Stopped) => Err(SsiError::Stopped),
        // No foot: no contact is proved there (a decided answer, not the budget's).
        Err(_) => Ok(None),
    };
    let (Some(fa), Some(fb)) = (foot(a, ae)?, foot(b, be)?) else {
        return Ok(None);
    };
    let found = contact_at([a, b], [ae, be], at, size, res, [fa, fb]);
    // A touch whose reach holds a crease corner pair of both nets is that corner, proved at
    // the corner itself as above (row PF2568): which square of the survey meets it first
    // does not change the end.
    // perf: a scan of both nets' crease knots per touch found from the feet.
    if let Some((t, _)) = &found
        && let Some(c) = corner::corner_pair([a, b], [ae, be], t.point, t.err, res)
        && let Some(k) = Corner::new([a, b], c)
        && let Some(end) = corner_at([a, b], k.point, res, res, c)
    {
        return Ok(Some(end));
    }
    Ok(found)
}

/// [`touch_end`] from the feet of `at` on the two surfaces.
fn contact_at(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
    feet: [Point2; 2],
) -> Option<(TouchEnd, Contact)> {
    let (ua, ub) = tangency([a, b], feet)?;
    // A tangency on a periodic side's seam is found on either side of it by Newton's
    // rounding (row PF2510: a tube round's cylinder touching a flare's offset on its seam,
    // found a rounding below `u = 0`); it is the same point a period on, in the extent. One
    // a rounding past a plain side is read on the side (row PF2513, [`on_extent`]).
    let ua = on_extent(a, ae, ua, res)?;
    let ub = on_extent(b, be, ub, res)?;
    let (pa, pb) = (a.point(ua), b.point(ub));
    let p = pa + (pb - pa) * 0.5;
    let scale = [pa, pb]
        .iter()
        .map(|q| q.x.abs().max(q.y.abs()).max(q.z.abs()))
        .fold(0.0_f64, f64::max);
    let rounding = 1024.0 * f64::EPSILON * scale;
    // Contact only where the gap's enclosure lies within the resolution.
    let gap_hi = (pa - pb).length() + rounding;
    // The node covers the whole square, wherever in it the tangency lies.
    let reach = res.max((p - at).length() + size);
    if gap_hi > res || reach > (res * scale).sqrt() {
        return None;
    }
    let na = a.normal(ua, [Approach::Above; 2])?;
    let nb = b.normal(ub, [Approach::Above; 2])?;
    let turn = na.as_vec().cross(nb.as_vec()).length() + 16.0 * f64::EPSILON;
    if turn * reach > res {
        return None;
    }
    let end = TouchEnd {
        point: p,
        uv: [ua, ub],
        err: reach,
    };
    Some((end, contact([a, b], [ua, ub])))
}

/// [`touch_end`] at the corner pair `c` of both nets ([`corner`]): the node covers the
/// square where the one-sided jets prove the nets within the resolution of each other over
/// it, or else, as at a smooth tangency, where the reach is within the cap and the tangent
/// planes (each quadrant's) part by no more than the resolution over it. `None` where
/// neither holds; the caller then tries the Newton path.
fn corner_at(
    [a, b]: [&Surface; 2],
    at: Point3,
    size: f64,
    res: f64,
    c: [Point2; 2],
) -> Option<(TouchEnd, Contact)> {
    let k = Corner::new([a, b], c)?;
    let p = k.point;
    let reach = res.max((p - at).length() + size);
    if !(k.covers(at, size, res) || k.planes_within(reach, res)) {
        return None;
    }
    let end = TouchEnd {
        point: p,
        uv: c,
        err: reach,
    };
    Some((end, k.contact(reach)))
}

/// The square of middle `at` and size `size` lies where a proved corner end `end` covers
/// it ([`Corner::covers`]): the judge's test for a refusal beside such an end,
/// which no touch of its own resolves (the surfaces within the resolution of each other
/// along a near-tangent arm past the end's reach).
pub(crate) fn covered(
    [a, b]: [&Surface; 2],
    end: &TouchEnd,
    at: Point3,
    size: f64,
    res: f64,
) -> bool {
    if !(corner::is_corner(a, end.uv[0]) && corner::is_corner(b, end.uv[1])) {
        return false;
    }
    Corner::new([a, b], end.uv).is_some_and(|k| k.covers(at, size, res))
}

/// The crossing corner end that covers the square of middle `at` and size `size`
/// ([`covered`]) wherever it lies, found from the knots: the crease corner pair of both nets
/// nearest `at`, proved a crossing at the corner itself as the judge proves it there (row
/// PF2567). `None` where there is no such pair, it is no crossing, or it does not cover the
/// square.
// perf: a scan of both nets' crease knots, and a corner's form where they meet, per survey
// refusal that neither a touch nor a found end resolves.
pub(crate) fn covering_corner(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
) -> Option<TouchEnd> {
    let c = corner::corner_pair([a, b], [ae, be], at, f64::INFINITY, res)?;
    let p = Corner::new([a, b], c)?.point;
    let (end, contact) = corner_at([a, b], p, res, res, c)?;
    (contact == Contact::Crossing && covered([a, b], &end, at, size, res)).then_some(end)
}

/// The arms a crossing corner end `end` (a corner pair of both nets) has, the directions
/// its branches run out of it along ([`corner`]'s, row PF2546); empty for any other end.
pub(crate) fn arms([a, b]: [&Surface; 2], end: &TouchEnd) -> Vec<Arm> {
    if !(corner::is_corner(a, end.uv[0]) && corner::is_corner(b, end.uv[1])) {
        return Vec::new();
    }
    Corner::new([a, b], end.uv).map_or_else(Vec::new, |k| k.arms())
}

/// The wedges about a crossing corner end `end` proved clear of the curve within `reach`
/// ([`corner`]'s, row PF2533); empty for any other end.
#[cfg(test)]
pub(crate) fn clear([a, b]: [&Surface; 2], end: &TouchEnd, reach: f64, res: f64) -> Vec<Clear> {
    corner_of([a, b], end).map_or_else(Vec::new, |k| k.clear(reach, res))
}

/// The corner pair a crossing-corner end `end` is ([`corner`]'s, row PF2533), for the
/// brackets of the spans beside it; `None` for any other end.
pub(crate) fn corner_of<'s>([a, b]: [&'s Surface; 2], end: &TouchEnd) -> Option<Corner<'s>> {
    if !(corner::is_corner(a, end.uv[0]) && corner::is_corner(b, end.uv[1])) {
        return None;
    }
    Corner::new([a, b], end.uv)
}

/// `uv` on `s` inside the extent `e`: as it is, or moved by whole periods along a periodic
/// direction of `s` to where it lies in `e` (the same point of the surface); `None` where no
/// such move puts it there.
fn in_extent(s: &Surface, e: &Extent2d, uv: Point2) -> Option<Point2> {
    let d = s.domain();
    let along = |x: f64, lo: f64, hi: f64, axis: ParamDomain| -> Option<f64> {
        if lo <= x && x <= hi {
            return Some(x);
        }
        let p = axis.period()?;
        // The whole periods that may carry `x` into `[lo, hi]`: either rounding of the step.
        let k = (lo - x) / p;
        [k.floor(), k.ceil()]
            .into_iter()
            .map(|k| x + k * p)
            .find(|y| lo <= *y && *y <= hi)
    };
    Some(Point2::new(
        along(uv.x, e.x_min(), e.x_max(), d.u)?,
        along(uv.y, e.y_min(), e.y_max(), d.v)?,
    ))
}

/// The tangency's parameters `uv` on `s` as a point of the extent `e`: `uv` itself inside
/// it or moved there by whole periods ([`in_extent`]), else `uv` clamped onto it where it lies past a side by no more than the resolution in
/// `s`'s uv there (the slack of a part of no width, [`super::field::slack`], as an extent
/// side is read elsewhere, row PF2008); `None` past that. A crossing node on the rim of an
/// extent (row PF2513: 26766's outer round and fillet, tangent at their shared corner on the
/// fillet's `v = 5` side, where the face's box ends `1.1e-10` short of the side) is found
/// there to the rounding of the Newton steps, either side of the rim. The clamped feet are
/// what the caller measures: their gap and the reach are read at them.
fn on_extent(s: &Surface, e: &Extent2d, uv: Point2, res: f64) -> Option<Point2> {
    if let Some(uv) = in_extent(s, e, uv) {
        return Some(uv);
    }
    let slack = super::field::slack(s, e, res);
    (slack > 0.0 && e.contains_point(uv, slack)).then(|| e.clamp_point(uv))
}

/// How the two surfaces meet at a common tangency, by their relative second fundamental
/// form (the difference of their shape operators in the common tangent plane).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Contact {
    /// Definite: an isolated point contact, no curve passes.
    Point,
    /// Indefinite: two branches cross there.
    Crossing,
    /// Neither sign is proved at the tangency (a semi-definite form among them).
    Undecided,
}

/// The relative second fundamental form's kind at the feet `uv`, certified at the proved
/// common tangency (module docs). The tangency is first proved in a small box about the
/// feet ([`proved_tangency`]): the one root there of the tangency system. Over that box on
/// each surface, the height of the surface over the common tangent plane at the feet
/// (frame `e1, e2, n` there) has its Hessian in the plane's coordinates enclosed from the
/// surface's certified partials ([`Surface::jet_over`]); at the true common tangency, which
/// lies in both boxes, that Hessian is the surface's second fundamental form. The
/// difference's determinant is then proved positive (definite: [`Contact::Point`]), proved
/// negative (indefinite: [`Contact::Crossing`]), or neither ([`Contact::Undecided`]). A
/// semi-definite form has a zero eigenvalue, which no enclosure proves (its tangency
/// system is singular there too, so no box is proved), so it is undecided.
///
/// The box is the tangency's own, not the node's reach (row PF1894): the reach covers the
/// unresolved square, which may lie far along a quadratic parting from the tangency, and
/// over a box that wide the enclosure of a surface near its focal distance (an offset
/// within its radius of curvature, #21215 at 6) is not proved a chart.
fn contact([a, b]: [&Surface; 2], uv: [Point2; 2]) -> Contact {
    let Some(ta) = turn(a, uv[0]) else {
        return Contact::Undecided;
    };
    let Some(e1) = ta.su.normalized().map(Vec3::from) else {
        return Contact::Undecided;
    };
    let (n, e2) = (ta.n, ta.n.cross(e1));
    let Some([ba, bb]) = proved_tangency([a, b], uv) else {
        return Contact::Undecided;
    };
    let (Some(ha), Some(hb)) = (
        height_hessian_over(a, ba, [e1, e2, n]),
        height_hessian_over(b, bb, [e1, e2, n]),
    ) else {
        return Contact::Undecided;
    };
    let m = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
    let det = m[0] * m[2] - m[1] * m[1];
    if det.lo > 0.0 {
        Contact::Point
    } else if det.hi < 0.0 {
        Contact::Crossing
    } else {
        Contact::Undecided
    }
}

/// The uv boxes on `a` and `b` of the one common tangency near the feet `uv`, proved by
/// Krawczyk's test ([`krawczyk_region`]) on the tangency system in the four parameters:
/// with `d = A - B` and `N = A_u x A_v`,
///
/// `d . A_u = d . A_v = 0` (the feet's difference across `A`'s tangent plane) and
/// `N . B_u = N . B_v = 0` (`B`'s tangent plane square to `A`'s normal),
///
/// polynomial in the surfaces' partials, its Jacobian enclosed from their certified jets
/// ([`Surface::jet_over`]) over each box. Its root is the pair of feet [`tangency`] finds:
/// the feet's difference along the common normal (the gap) and the normals parallel. The
/// system is regular there exactly where the relative second fundamental form is (a crossing
/// or a point contact); `None` where the test proves no box (a semi-definite contact, or a
/// jet that cannot be enclosed).
fn proved_tangency([a, b]: [&Surface; 2], uv: [Point2; 2]) -> Option<[Extent2d; 2]> {
    let boxes = |y: &[Ivl; 4]| {
        Some([
            Extent2d::from_bounds(y[0].lo, y[1].lo, y[0].hi, y[1].hi)?,
            Extent2d::from_bounds(y[2].lo, y[3].lo, y[2].hi, y[3].hi)?,
        ])
    };
    let jets = |y: [Ivl; 4]| {
        let [ba, bb] = boxes(&y)?;
        Some((a.jet_over(ba)?, b.jet_over(bb)?))
    };
    let system = |y: [Ivl; 4]| {
        let (ja, jb) = jets(y)?;
        let d = ja.p - jb.p;
        let nrm = ja.su.cross(ja.sv);
        Some([d.dot(ja.su), d.dot(ja.sv), nrm.dot(jb.su), nrm.dot(jb.sv)])
    };
    // Columns: the partials of the four equations in `u_a, v_a, u_b, v_b`.
    let columns = |y: [Ivl; 4]| {
        let (ja, jb) = jets(y)?;
        let d = ja.p - jb.p;
        let nrm = ja.su.cross(ja.sv);
        let nu = ja.suu.cross(ja.sv) + ja.su.cross(ja.suv);
        let nv = ja.suv.cross(ja.sv) + ja.su.cross(ja.svv);
        let zero = Ivl::from(0.0);
        Some([
            [
                ja.su.dot(ja.su) + d.dot(ja.suu),
                ja.su.dot(ja.sv) + d.dot(ja.suv),
                nu.dot(jb.su),
                nu.dot(jb.sv),
            ],
            [
                ja.sv.dot(ja.su) + d.dot(ja.suv),
                ja.sv.dot(ja.sv) + d.dot(ja.svv),
                nv.dot(jb.su),
                nv.dot(jb.sv),
            ],
            [
                zero - jb.su.dot(ja.su),
                zero - jb.su.dot(ja.sv),
                nrm.dot(jb.suu),
                nrm.dot(jb.suv),
            ],
            [
                zero - jb.sv.dot(ja.su),
                zero - jb.sv.dot(ja.sv),
                nrm.dot(jb.suv),
                nrm.dot(jb.svv),
            ],
        ])
    };
    let mid = [uv[0].x, uv[0].y, uv[1].x, uv[1].y];
    let c = columns(mid.map(Ivl::from))?
        .map(|col| col.map(Ivl::mid))
        .inverse_of_columns()?;
    let value = |y: [Ivl; 4]| -> Result<_, ()> { Ok(system(y)) };
    let jacobian = |y: [Ivl; 4]| -> Result<_, ()> { Ok(columns(y)) };
    let proved = krawczyk_region(mid, c, value, jacobian).ok()??;
    boxes(&proved.root)
}

/// A uv box about `uv` on `s` that holds every point of the surface within `reach` of
/// `s(uv)`, from the first form `G` of the parameters there: to first order the steps that
/// move the point by at most `reach` are the ellipse `dᵀ G d <= reach²`, whose box has the
/// half sides `reach sqrt(g22 / det G)` along `u` and `reach sqrt(g11 / det G)` along `v`;
/// twice those for the second order over the box. `None` where `s` has no normal at `uv`.
///
/// Each half side is at most `reach / least`, `least` the parameters' least stretch (the
/// ellipse's longest half axis), which an earlier square box took along both: on a surface
/// stretched far more one way than the other (a cone's `u`, radius times angle, against
/// its slant `v`) that square spanned most of a turn in `u`, no chart over the tangent
/// plane, where the ellipse's box spans `2 reach / radius` (row `PF2297`).
#[must_use]
pub fn ball_box(s: &Surface, uv: Point2, reach: f64) -> Option<Extent2d> {
    let t = turn(s, uv)?;
    let (g11, g12, g22) = (t.su.dot(t.su), t.su.dot(t.sv), t.sv.dot(t.sv));
    let det = g11 * g22 - g12 * g12;
    // NaN partials fail this too, so this also refuses them.
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (wu, wv) = (
        2.0 * reach * (g22 / det).sqrt(),
        2.0 * reach * (g11 / det).sqrt(),
    );
    if !(wu.is_finite() && wv.is_finite()) {
        return None;
    }
    Extent2d::from_bounds(uv.x - wu, uv.y - wv, uv.x + wu, uv.y + wv)
}

/// The Hessian `[h_11, h_12, h_22]` of `s`'s height along `n` over the plane of `e1, e2`,
/// in that plane's coordinates, enclosed over a uv box about `uv` that holds every point of
/// the surface within `reach` of `s(uv)` ([`ball_box`]); `None` where the box or its
/// partials cannot be had, or the plane's coordinates are not proved a chart of the surface
/// over it.
///
/// With `x_k = S . e_k` and `h = S . n` over `(u, v)`, `A = [dx_k/du_i]`: the gradient
/// `y = A^-1 (S_i . n)` and the Hessian `A^-1 (S_ij . n - y_k S_ij . e_k) A^-T`.
#[must_use]
pub fn height_hessian(s: &Surface, uv: Point2, reach: f64, frame: [Vec3; 3]) -> Option<[Ivl; 3]> {
    height_hessian_over(s, ball_box(s, uv, reach)?, frame)
}

/// [`height_hessian`] over the uv box `bx` as given: the Hessian `[h_11, h_12, h_22]` of
/// `s`'s height along `n` over the plane of `e1, e2`, enclosed over every `(u, v)` in `bx`;
/// `None` where the partials cannot be enclosed there or the plane's coordinates are not
/// proved a chart of the surface over it. A caller that needs only some of the surface's
/// points (a face's, whose parameters all lie in its own uv box) passes [`ball_box`] cut to
/// where those parameters lie: the box stays convex, so a chart proved over it holds for
/// them, and it keeps the enclosure off parameters outside a patch's domain.
#[must_use]
pub fn height_hessian_over(s: &Surface, bx: Extent2d, frame: [Vec3; 3]) -> Option<[Ivl; 3]> {
    height_hessian_of(&s.jet_over(bx)?, frame)
}

/// [`height_hessian_over`] from the enclosed jet `j` of a surface over a box (one piece's
/// polynomial continued past it, [`scx_surface::patch::Patch::jet`], as well as the
/// surface's own).
pub(crate) fn height_hessian_of(
    j: &scx_surface::patch::Jet,
    [e1, e2, n]: [Vec3; 3],
) -> Option<[Ivl; 3]> {
    let iv = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let (e1, e2, n) = (iv(e1), iv(e2), iv(n));
    // A = [[Su.e1, Su.e2], [Sv.e1, Sv.e2]] and its inverse.
    let (a11, a12, a21, a22) = (j.su.dot(e1), j.su.dot(e2), j.sv.dot(e1), j.sv.dot(e2));
    let det = a11 * a22 - a12 * a21;
    if !(det.lo > 0.0 || det.hi < 0.0) {
        return None;
    }
    let inv = [
        a22 / det,
        Ivl::from(0.0) - a12 / det,
        Ivl::from(0.0) - a21 / det,
        a11 / det,
    ];
    let (gu, gv) = (j.su.dot(n), j.sv.dot(n));
    let y1 = inv[0] * gu + inv[1] * gv;
    let y2 = inv[2] * gu + inv[3] * gv;
    let sec = |d: Vec3<Ivl>| d.dot(n) - y1 * d.dot(e1) - y2 * d.dot(e2);
    let (q11, q12, q22) = (sec(j.suu), sec(j.suv), sec(j.svv));
    // H = B Q B^T with B = A^-1.
    let (b11, b12, b21, b22) = (inv[0], inv[1], inv[2], inv[3]);
    let row = |p: Ivl, q: Ivl| [p * q11 + q * q12, p * q12 + q * q22];
    let (r1, r2) = (row(b11, b12), row(b21, b22));
    Some([
        r1[0] * b11 + r1[1] * b12,
        r1[0] * b21 + r1[1] * b22,
        r2[0] * b21 + r2[1] * b22,
    ])
}

/// The feet of the common tangency nearest `uv` by Newton (module docs), or `None` where a
/// surface has no normal.
#[must_use]
pub fn tangency([a, b]: [&Surface; 2], mut uv: [Point2; 2]) -> Option<(Point2, Point2)> {
    let mut frame: Option<(Vec3, Vec3, f64)> = None;
    let mut last = f64::INFINITY;
    for _ in 0..STEPS {
        let [ta, tb] = [turn(a, uv[0])?, turn(b, uv[1])?];
        let (e1, e2, same) = if let Some(f) = frame {
            f
        } else {
            let e1 = Vec3::from(ta.su.normalized()?);
            let f = (
                e1,
                ta.n.cross(e1),
                if ta.n.dot(tb.n) < 0.0 { -1.0 } else { 1.0 },
            );
            *frame.insert(f)
        };
        let d = ta.p - tb.p;
        let off = ta.n - tb.n * same;
        let row = |e: Vec3| [ta.su.dot(e), ta.sv.dot(e), -tb.su.dot(e), -tb.sv.dot(e)];
        let bend = |e: Vec3| {
            [
                ta.nu.dot(e),
                ta.nv.dot(e),
                -same * tb.nu.dot(e),
                -same * tb.nv.dot(e),
            ]
        };
        let j = [row(e1), row(e2), bend(e1), bend(e2)];
        let r = [-d.dot(e1), -d.dot(e2), -off.dot(e1), -off.dot(e2)];
        // Singular where the surfaces touch along a line (the curvatures agree across it):
        // every foot pair on the line is a tangency, and the feet stay where they are.
        let Ok([du, dv, ds, dt]) = solve4(&j, &r) else {
            break;
        };
        let moved = (ta.su * du + ta.sv * dv)
            .length()
            .max((tb.su * ds + tb.sv * dt).length());
        if moved.is_nan() || moved >= last {
            break;
        }
        last = moved;
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
    }
    Some((uv[0], uv[1]))
}

#[cfg(test)]
mod tests {
    //! The proof and the classes against closed forms: a cylinder resting on a plane touches
    //! it along a line (semi-definite: undecided), a sphere resting on it at a point
    //! (definite), and the saddle `z = xy` crosses it along two lines through the origin
    //! (indefinite), each off the origin (the reach is capped by the points' size). A cylinder lifted by three resolutions and a plane crossing at 10
    //! degrees are no contact.
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cone, Cylinder, Plane, Sphere};

    const RES: f64 = 1e-6;

    fn ground() -> Surface {
        Surface::Plane(Plane::new(Frame::WORLD))
    }

    fn plane_extent() -> Extent2d {
        Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap()
    }

    /// The cylinder of radius 1 along x, its axis at height `h`.
    fn roller(h: f64) -> Surface {
        let f = Frame::new(
            Point3::new(0.0, 0.0, h),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    fn on_ground(b: &Surface, be: &Extent2d, at: Point3) -> Option<(TouchEnd, Contact)> {
        touch_end(
            [&ground(), b],
            [&plane_extent(), be],
            at,
            1e-5,
            RES,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn turn_extent() -> Extent2d {
        Extent2d::from_bounds(0.0, -5.0, core::f64::consts::TAU, 5.0).unwrap()
    }

    #[test]
    fn a_cylinder_resting_on_a_plane_touches_it_along_an_undecided_line() {
        let at = Point3::new(0.3, 2e-6, 1e-7);
        let (t, c) = on_ground(&roller(1.0), &turn_extent(), at).unwrap();
        // Within the reach of the line of contact (y = 0, z = 0), on the plane.
        assert!(t.point.y.abs() < 1e-5 && t.point.z.abs() < 1e-9, "{t:?}");
        assert!((t.point.x - 0.3).abs() < 1e-5);
        // The reach covers the square: its size past the point's distance from its middle.
        assert!((t.err - 1e-5 - (t.point - at).length()).abs() < 1e-18);
        assert_eq!(t.swapped().swapped(), t);
        // Semi-definite: one curvature is zero, which no enclosure proves.
        assert_eq!(c, Contact::Undecided);
    }

    #[test]
    fn a_sphere_resting_on_a_plane_is_a_point_contact() {
        // Radius 1 about (3, 2, 1), its axis along x so that the contact is off its poles.
        let f = Frame::new(
            Point3::new(3.0, 2.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
        let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let (t, c) = on_ground(&ball, &e, Point3::new(3.0 + 2e-6, 2.0 - 1e-6, 0.0)).unwrap();
        assert!(
            (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
            "{t:?}"
        );
        assert_eq!(c, Contact::Point);
    }

    /// A sphere resting on the plane at its seam (its `u = 0` meridian through the contact):
    /// the tangency Newton finds lies on the seam within its rounding, on either side of it.
    /// One a period on is the same point; it is kept in the extent and the contact proved
    /// (row PF2510: a cylinder's seam tangency found at `u = -6e-14` was refused outside its
    /// extent `[0, 2 pi r]`). Main refused some of these squares.
    #[test]
    fn a_contact_on_a_sphere_s_seam_is_found_on_either_side_of_it() {
        // Radius 1 about (3, 2, 1), its axis along y and its seam (x axis) pointing down.
        let f = Frame::new(
            Point3::new(3.0, 2.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
        let e = Extent2d::from_bounds(0.0, -1.0, core::f64::consts::TAU, 1.0).unwrap();
        for k in -20..=20 {
            let at = Point3::new(3.0 + f64::from(k) * 1e-7, 2.0 + 3e-7, 0.0);
            let (t, c) = on_ground(&ball, &e, at).unwrap_or_else(|| panic!("{k}: no contact"));
            assert!(e.contains_point(t.uv[1], 0.0), "{t:?}");
            assert!(
                (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
                "{t:?}"
            );
            assert_eq!(c, Contact::Point);
        }
    }

    #[test]
    fn a_saddle_crosses_its_tangent_plane() {
        // z = (x - 3)(y - 2) over [2, 4] x [1, 3]: a bilinear patch is an exact saddle.
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [2.0, 1.0, 1.0],
                [2.0, 3.0, -1.0],
                [4.0, 1.0, -1.0],
                [4.0, 3.0, 1.0],
            ],
        )
        .unwrap();
        let saddle = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
        let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (t, c) = on_ground(&saddle, &e, Point3::new(3.0 + 3e-6, 2.0 + 1e-6, 0.0)).unwrap();
        assert!(
            (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
            "{t:?}"
        );
        assert_eq!(c, Contact::Crossing);
    }

    /// The contact is classified at the proved tangency, not over the node's reach (row
    /// PF1894, #21215 at 6). The patch `(3 + x(u), 2 + v, u v)`, `x(u) = u + 1000 u^2`, is
    /// the saddle `z = (x - 3)(y - 2)` to first order at its tangency with the ground (the
    /// origin of `u, v`), and folds at `u = -1/2000`: the square refused 1e-3 off the
    /// tangency gives a reach whose ball box crosses the fold, over which no chart is
    /// proved. The tangency's own box is far inside it: the saddle crosses.
    #[test]
    fn a_saddle_beside_a_fold_crosses_at_its_proved_tangency() {
        // u over [-1e-4, 1] as t over [0, 1]; v over [-1, 1] as s over [0, 1].
        let (u0, h, c) = (-1e-4, 1.0 + 1e-4, 1000.0);
        let x = |u: f64| u + c * u * u;
        let dx = |u: f64| 1.0 + 2.0 * c * u;
        // Quadratic Bézier controls in t of x(u(t)) and of u(t).
        let xs = [x(u0), x(u0) + 0.5 * h * dx(u0), x(u0 + h)];
        let us = [u0, u0 + 0.5 * h, u0 + h];
        let mut pts = Vec::new();
        for i in 0..3 {
            for v in [-1.0, 1.0] {
                pts.push([3.0 + xs[i], 2.0 + v, us[i] * v]);
            }
        }
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, pts).unwrap();
        let patch = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let at = Point3::new(3.0, 2.0 + 1e-3, 0.0);
        let (t, c) = touch_end(
            [&ground(), &patch],
            [&plane_extent(), &e],
            at,
            1e-5,
            RES,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        assert!(
            (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
            "{t:?}"
        );
        // The reach's ball box crosses the fold: no chart there.
        let frame = [Vec3::X, Vec3::Y, Vec3::Z];
        assert_eq!(height_hessian(&patch, t.uv[1], t.err, frame), None);
        assert_eq!(c, Contact::Crossing);
    }

    /// At a patch's domain corner the ball's box lies mostly past the domain, where the
    /// patch's extension folds: `x(u) = u + u^2` read past `u = 0` turns back at
    /// `u = -1/2`, so the xy plane is no chart over the whole box. Cut to the domain (as a
    /// face's uv box cuts it), the chart is proved and the Hessian holds the closed form:
    /// the patch is the plane `z = y`, height Hessian `[0, 0, 0]`.
    #[test]
    fn a_ball_box_cut_to_the_domain_charts_a_patch_at_its_corner() {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // x(u) = 2 (0.5 (1 - u) u) + 2 u^2 = u + u^2, x'(u) = 1 + 2u.
        let mut pts = Vec::new();
        for x in [0.0, 0.5, 2.0] {
            for y in [0.0, 1.0] {
                pts.push([x, y, y]);
            }
        }
        let net = Net::new(3, 2, pts).unwrap();
        let patch = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        let corner = Point2::new(0.0, 0.0);
        let frame = [Vec3::X, Vec3::Y, Vec3::Z];
        let domain = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let bx = ball_box(&patch, corner, 0.5).unwrap();
        assert!(bx.min().x < -0.5, "{bx:?}");
        assert_eq!(height_hessian(&patch, corner, 0.5, frame), None);
        let h = height_hessian_over(&patch, bx.intersect(domain).unwrap(), frame).unwrap();
        for got in h {
            assert!(
                got.lo <= 0.0 && 0.0 <= got.hi && got.hi - got.lo < 1e-9,
                "{h:?}"
            );
        }
    }

    #[test]
    fn a_lifted_cylinder_and_a_crossing_plane_are_no_contact() {
        let at = Point3::new(0.3, 0.0, 0.0);
        assert_eq!(
            on_ground(&roller(1.0 + 3.0 * RES), &turn_extent(), at),
            None
        );
        let (s, c) = scx_num::fmath::sin_cos(10f64.to_radians());
        let tilted = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, -s, c),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        assert_eq!(on_ground(&tilted, &plane_extent(), at), None);
    }

    /// On a cone of radius about 50 with `u` in turns and `v` its height, the parameters are
    /// square and `u` is stretched about 280 times more than `v`. The box holding the points
    /// within 2 mm spans `2 x 2 x 2` over each stretch, the first order ellipse's box twice
    /// over (row `PF2297`): an eighth of a radian round the axis, over which the tangent plane
    /// is a chart and the height's Hessian is enclosed. A square of the least stretch's side
    /// spanned more than a turn in `u`, where no plane is a chart.
    #[test]
    fn a_cone_s_ball_box_is_as_narrow_in_its_angle_as_its_radius_makes_it() {
        let cone = Surface::Cone(
            Cone::new(
                Frame::WORLD,
                Length::from_mm(50.0),
                scx_num::fmath::atan(0.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let at = Point2::new(0.3, 0.0);
        let t = turn(&cone, at).unwrap();
        let (su, sv) = (t.su.length(), t.sv.length());
        assert!(t.su.dot(t.sv).abs() < 1e-9 && su > 250.0 * sv, "{su} {sv}");
        let bx = ball_box(&cone, at, 2.0).unwrap();
        let (wu, wv) = (bx.x_length(), bx.y_length());
        assert!((wu - 8.0 / su).abs() < 1e-12, "{bx:?}");
        assert!((wv - 8.0 / sv).abs() < 1e-12, "{bx:?}");
        assert!(8.0 / sv > 1.0);
        let e1 = Vec3::from(t.su.normalized().unwrap());
        let frame = [e1, t.n.cross(e1), t.n];
        assert!(height_hessian(&cone, at, 2.0, frame).is_some());
    }
}
