// Written for solidcorex. Apache-2.0.
//! The nearest point of a NURBS surface to a point: a certified branch and bound over the
//! surface's Bezier patches, walked through the surface's [`PatchTree`] so that a query
//! reaches only the patches near it (63 §4.2, research 65 row 7, research 66, research 88
//! PF33; the pin's cell index of #22945 does the same for its own search).
//!
//! - **Patches.** Each knot span pair is one Bezier patch, its homogeneous points
//!   `(w P, w)` read off the B-spline by blossoming (each Bezier point is the blossom
//!   `f(a^(p - k), b^k)` of the span `[a, b]`, by de Boor's levels), in `u` and then in `v`.
//!   Unclamped knots need nothing more. Every coefficient carries its own bound of its
//!   distance from the exact one, through the blossoming, the shift to `q` and each halving:
//!   a step at a knot is exact, and a step is taken from its nearer end, so a tiny weight's
//!   coefficient keeps a tiny error beside a large one.
//! - **Bounds.** On a piece, `w (S - q)` is a polynomial `D` with Bernstein coefficients
//!   `D_k`, `w` has `w_k`, all positive. Two lower bounds of the squared distance; the piece
//!   takes the larger:
//!   - `|S - q|^2 = N / W` with `N = D . D` and `W = w^2`, of degrees `(2p, 2q)`
//!     ([`scx_algo::bernstein`]), and `N / W >= min_k N_k / W_k`, made certain by the
//!     [`Bounded`] running error (each form seeded with its coefficients' largest error).
//!     It is exact where the distance is constant (a query at a sphere's centre bounds every
//!     patch by the radius at once) and tightens as `h^2` under subdivision elsewhere.
//!   - `(S - q) . n` for the unit `n` toward the corners: a mean of the `(D_k . n) / w_k`
//!     with the positive weights `w_k B_k`, so no less than their least, each taken at the
//!     low side of its own error. It takes no product of the forms, so it stays sharp where
//!     tiny weights make `N`'s coefficients tiny against `N`'s largest.
//!
//!   The corner coefficients are surface points (to rounding, far under `eps`), so their
//!   distances are free upper bounds.
//! - **Index.** The surface's [`PatchTree`] (built once per surface, shared by its clones)
//!   boxes the control points of each patch and of runs of patches. The box bounds the
//!   distance from below ([`box_sq`], each gap taken short by more than a corner's
//!   rounding), so a patch is read and its bound built only where the search reaches it: a
//!   query near one part of a surface of 16384 patches builds a handful. The patch itself
//!   is the surface's kept one ([`NurbsSurface::kept_patch`]): blossomed ([`patch_at`](scx_nurbs_surface::bezier::patch_at)) the
//!   first time any query reaches it and shared by every later query on the surface, as a
//!   face check asks thousands of feet of one face (row PF1931: a 460 by 30 span offset net
//!   blossomed its patches anew for every foot). Only its shift to the query is per query.
//! - **Search.** The incumbent starts at the best corner of the patches of the first leaf
//!   reached by walking the tree nearer box first (the least, the first patch in order and
//!   then its first corner among equals); then polished by Newton from it and from `near`.
//!   Any incumbent will do, the search certifying the foot whatever it starts from; a good
//!   one keeps the search small, and a walk for the best corner of every patch reached
//!   hundreds of thin patches a query whose boxes crowd about the foot (row PF1931). The search walks the tree again, nearer box first, and
//!   drops a node whose box is not below the incumbent less the gap `eps`; at a leaf of the
//!   tree each patch still open is bounded and the patches are refined in order of their
//!   bounds, each best first (a heap keyed by the bound, then a
//!   sequence number: a total order), each piece halved by de Casteljau at its
//!   midpoint, the floating point value itself (a net halved at 1/2 is not the surface over the
//!   part's `uv` where the midpoint was rounded: row PF7831), in the
//!   parameter along which its control polygon is more than twice as long, else in both
//!   (a tiny weight crowds the surface into a thin strip, which quartering would need about
//!   `1 / width` pieces to cover), until the least bound left is not below the incumbent
//!   less `eps`. A part whose hull bound alone already reaches the target is dropped before
//!   the quotient's products are taken ([`Piece::below`]). A corner that beats the incumbent
//!   by more than `eps` starts a Newton run
//!   there. A parameter whose interval holds no floating point value inside (a knot span
//!   of one ulp, whose patch can still be long) is not halved: the piece becomes its two
//!   edges there, the only `uv`s that exist; what lies between them is at none, and widens the
//!   gap certified where it may be nearer ([`invert_gapped`]). Every other region dropped is no
//!   nearer than the answer less `eps`, so the foot is the global nearest over the floating point `uv`s to
//!   `eps`: [`GAP_REL`] of the control net's diagonal (the box of every control point)
//!   plus the first incumbent's distance.
//! - **Rounding.** A piece's coefficients carry their blossoming's, shift's and halvings'
//!   rounding ([`Piece::rounding`]), which no halving takes off, so a piece's bound sits up
//!   to about that far below its true least distance however small the piece. A piece still
//!   open whose bound lies within `eps` plus twice its rounding of the incumbent is not
//!   halved: it is closed, and how far its bound lies below the incumbent widens the gap the
//!   search certifies ([`invert_gapped`]). Halving such a piece would keep every piece around
//!   the foot open down to the ulp (row PF1836: a bicubic net 356 mm from the origin, a gap
//!   of 3.1e-12 under a rounding of 3.4e-12, and pieces kept by the million). The twice is
//!   for the spread of the piece's coefficients, which halves with each halving: once it is
//!   under the rounding the piece closes. The certified gap is exact whatever closes a piece.
//! - **Newton** on `|S - q|^2 / 2`, projected onto the domain, with a Gauss-Newton step
//!   where the Hessian is not positive and a gradient step where that is singular; a step
//!   is kept only when it lowers the distance (halved up to [`HALVINGS`] times), so it never
//!   loses the incumbent. It sets the foot's `uv` to rounding: the search alone fixes the
//!   distance to `eps`, but the place only to about `sqrt(eps)`.
//!
//! The work is charged to the [`Budget`]: one unit for each tree node tested, each patch
//! blossomed and each patch's piece bounded for the query, each piece refined and each
//! surface evaluation of Newton. The [`Stop`] is polled at the same points. Both end the
//! search with an error, never a partial answer; a search that finishes returns the same
//! bits whatever the budget's limit and whatever the flag did not do.
//!
//! The foot is the surface's own point at its `uv` ([`NurbsSurface::point`], above), its
//! distance from the query, and its `uv` is placed against the domain as the analytic kinds'
//! are, with no period.

use core::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Licence;
use scx_num::certified::gamma;
use scx_num::eft::two_sum;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::About;
use scx_nurbs_surface::patch_tree::{PatchBox, PatchTree};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::invert::{self, Closest, Inversion, Periods};

/// The certified gap, relative to the size of the problem: the foot is within
/// `GAP_REL * (diagonal + distance)` of the true nearest distance.
pub(crate) const GAP_REL: f64 = 1e-12;

/// The most steps of one Newton run.
const NEWTON_STEPS: u32 = 40;

/// The most times a Newton step is halved before the run stops.
const HALVINGS: u32 = 30;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

// The certified Bézier extraction is the NURBS surface's own (it keeps the hulls made from
// it); the inversion, the certificates and the hulls here read it.
pub(crate) use scx_nurbs_surface::bezier::{
    Hb, Patch, SMALL_SHARE, at, lerp, mid, patches, spans, up,
};

/// Why a search stopped.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Halt {
    Exhausted(Exhausted),
    Stopped,
    Defect(&'static str),
}

impl From<Halt> for SurfaceError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => Self::Exhausted(e),
            Halt::Stopped => Self::Stopped,
            Halt::Defect(reason) => Self::Defect { reason },
        }
    }
}

/// The nearest point of `n` to `p`, placed against `domain` (`None`: the surface's own).
pub(crate) fn invert(
    n: &NurbsSurface<3>,
    p: Point3,
    near: Option<Point2>,
    domain: Option<&Extent2d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Inversion<Point2>, SurfaceError> {
    invert_gapped(n, p, near, domain, 0.0, budget, stop).map(|(inv, _)| inv)
}

/// [`invert`], and the gap the search certified: no point of `n` is nearer to `p` than the
/// search's foot less it (infinite where `p` is not finite). It is `eps` but where a piece
/// was closed at its rounding ([`Piece::rounding`]) or had no floating point parameter to halve
/// it at ([`Piece::collapses`]).
///
/// `near` starts a Newton run, so it may settle which of several feet as near to within the gap
/// is found. What is certified is the foot's distance; the gap does not bound how far the feet
/// are from one another.
///
/// `wide` is a gap the caller has use for (finite, not negative): the search certifies the
/// larger of it and its own relative `eps`, and so ends as soon as no region may beat the
/// incumbent by more than that. A caller that reads the distance only to within some width
/// (a gap bracket searched to a width) asks for a fraction of it, and is not held to the
/// relative `eps` a millionth of it (row SD157).
pub(crate) fn invert_gapped(
    n: &NurbsSurface<3>,
    p: Point3,
    near: Option<Point2>,
    domain: Option<&Extent2d>,
    wide: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Inversion<Point2>, f64), SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        let nan = Point2::new(f64::NAN, f64::NAN);
        let point = Point3::new(f64::NAN, f64::NAN, f64::NAN);
        return Ok((
            Inversion::Outside(invert::foot(p, nan, point)),
            f64::INFINITY,
        ));
    }
    let Nearest { uv, gap, eps } = nearest(n, p, near, wide, budget, stop)?;
    let point_at = |uv: Point2| {
        let s = n.point(uv.to_array(), ABOVE).unwrap_or([f64::NAN; 3]);
        invert::foot(p, uv, Point3::new(s[0], s[1], s[2]))
    };
    let foot = point_at(uv);
    let inv = held_in_domain(
        invert::invert(Closest::One(foot), Periods::NONE, domain, point_at),
        n,
        domain,
        eps,
        point_at,
    );
    // A foot held in the domain may be farther than the search's by up to `eps`, or by the
    // rounding of the two: the gap stated is the held foot's own (row PF7015).
    let over = inv.into_foot().distance - foot.distance;
    Ok((inv, if over > 0.0 { up(gap + up(over)) } else { gap }))
}

/// `inv`, but a foot outside `domain` whose place clamped into the domain (and the surface's
/// own) is as near to the query is that clamped foot, inside: the domain holds a nearest
/// point. It is as near where one of two things holds (row PF7831):
///
/// - its distance is the foot's to within `eps`, the width the search was run to;
/// - it is the foot's own point ([`same_point`]), whatever the two evaluations round to.
///
/// Neither the gap the search certified nor a bound of the evaluations' rounding widens the
/// first: the one says how near a point may be that the search could not exclude, the other
/// how far off an evaluation may be at the net's largest coordinate, and neither that these
/// two points are as near. Any other foot outside is left as it is.
///
/// A collapsed side of the surface is one point for every parameter along it, so a foot
/// found there at a parameter past a face's domain is the same point as one within it (the
/// pin's near-singularity step kept in the caller's domain, `SurfPtSolveStepper::step`,
/// #25890, by its clamp; the pin's local re-solve within the overlap is not needed, the foot
/// being the certified global nearest already).
fn held_in_domain(
    inv: Inversion<Point2>,
    n: &NurbsSurface<3>,
    domain: Option<&Extent2d>,
    eps: f64,
    point_at: impl Fn(Point2) -> invert::Foot<Point2>,
) -> Inversion<Point2> {
    let (Inversion::Outside(f), Some(d)) = (&inv, domain) else {
        return inv;
    };
    let Some(within) = (*d).intersect(n.domain()) else {
        return inv;
    };
    let held = point_at(within.clamp_point(f.at));
    if held.distance <= f.distance + eps || same_point(n, f.at, held.at) {
        Inversion::Inside(held)
    } else {
        inv
    }
}

/// Whether the points of `n` at `a` and at `b` are proved one point: the two lie on one
/// iso-line that is one point as numbers ([`NurbsSurface::one_point_exactly`]). `false`
/// proves nothing.
#[allow(clippy::float_cmp)] // one iso-line is one value of the parameter across it
fn same_point(n: &NurbsSurface<3>, a: Point2, b: Point2) -> bool {
    (a.x == b.x && n.one_point_exactly(ParamAxis::V, a.x))
        || (a.y == b.y && n.one_point_exactly(ParamAxis::U, a.y))
}

/// A foot of `p` on `n` as the pin's global point solve finds it, sampled: its guesses and
/// Newton, with no bound on any region left out (`Surface::global_point_solve`, its
/// `SurfPtGlobalSolver::solve`), in the pin's order ([`seed`], row PF3677):
///
/// - the rough guess from the control net's nearest triangle, or for a net that may lie
///   far from its surface the nearer of that, the nearest control point's and a grid
///   search's; refined by tangent-plane steps; Newton from it, and from `near`;
/// - where that foot is not a stationary point or is a local maximum, a grid about the
///   guess's control point and Newton again;
/// - where the foot lies off the surface by more than `tol`, Newton from up to
///   [`seed::MAX_NET_STARTS`] further starts, in the local minima of the net's distance
///   nearest first (#22991). A foot on the surface takes none.
///
/// The nearest point any run reaches is the foot. No region is bounded, so it may be a
/// local nearest only: the caller's decision is sampled, and the caller is a decision
/// site's sampled arm, whose `licence` it takes (research 105 §3.1, R4: no Prove code can
/// call it). Its `uv` is placed against `domain` as [`invert`] places it. Charged to
/// `budget` and polled against `stop` as [`invert`] is.
#[allow(clippy::too_many_arguments)]
pub(crate) fn sampled_invert(
    _licence: &Licence<'_>,
    n: &NurbsSurface<3>,
    p: Point3,
    near: Option<Point2>,
    domain: Option<&Extent2d>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Inversion<Point2>, SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        let nan = Point2::new(f64::NAN, f64::NAN);
        let point = Point3::new(f64::NAN, f64::NAN, f64::NAN);
        return Ok(Inversion::Outside(invert::foot(p, nan, point)));
    }
    let uv = sampled_nearest(n, p, near, tol, budget, stop)?;
    let point_at = |uv: Point2| {
        let s = n.point(uv.to_array(), ABOVE).unwrap_or([f64::NAN; 3]);
        invert::foot(p, uv, Point3::new(s[0], s[1], s[2]))
    };
    let foot = point_at(uv);
    let inv = invert::invert(Closest::One(foot), Periods::NONE, domain, point_at);
    Ok(held_in_domain(inv, n, domain, 0.0, point_at))
}

/// The `uv` of [`sampled_invert`]'s foot (`p` finite).
fn sampled_nearest(
    n: &NurbsSurface<3>,
    p: Point3,
    near: Option<Point2>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point2, Halt> {
    let tol = tol.max(0.0);
    let mut search = Search {
        surface: n,
        domain: n.domain(),
        q: p,
        best_sq: f64::INFINITY,
        best_uv: n.domain().min(),
        eps: 0.0,
        slack: 0.0,
        between_sq: f64::INFINITY,
        enough_sq: 0.0,
        stop,
        seq: 0,
        held: false,
    };
    let net = seed::Net::new(n);
    if n.patch_tree().nodes().is_empty() {
        return Err(Halt::Defect("the surface has no patch"));
    }
    let (rough, idx) = seed::rough_guess(&net, &search, tol, budget)?;
    let guess = seed::refine_guess(&search, rough, budget)?;
    search.newton(guess, budget)?;
    if let Some(near) = near.filter(|uv| uv.x.is_finite() && uv.y.is_finite()) {
        search.newton(near, budget)?;
    }
    if seed::retry(&search, search.best_uv, tol, budget)? {
        let again = seed::refine_by_grid(&net, &search, guess, idx, budget)?;
        // The pin's `EFF_ZERO_SQRT`: a grid guess where the first was solves nothing new.
        if !again.closer_than(1e-6, guess) {
            search.newton(again, budget)?;
        }
    }
    let found = search.best_sq.sqrt();
    if found > tol {
        let within = found - tol;
        let starts = seed::net_minima(&net, &search, within, budget)?;
        for start in starts
            .into_iter()
            .filter(|&s| s != rough)
            .take(seed::MAX_NET_STARTS)
        {
            let start = seed::refine_guess(&search, start, budget)?;
            search.newton(start, budget)?;
        }
    }
    Ok(search.best_uv)
}

/// A point of `n` near `p`, found by Newton from `start` alone (no search): its `uv` and
/// its distance from `p`, an upper bound of the nearest distance (none where `p` is not
/// finite).
pub(crate) fn local_foot(
    n: &NurbsSurface<3>,
    p: Point3,
    start: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, f64)>, SurfaceError> {
    foot_within(n, p, start, 0.0, budget, stop)
}

/// [`local_foot`], but the descent does not go on over the line a net repeats at: the point found
/// is on `start`'s side of it (row `PF10413`).
pub(crate) fn foot_on_this_side(
    n: &NurbsSurface<3>,
    p: Point3,
    start: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, f64)>, SurfaceError> {
    foot(n, p, start, (0.0, true), budget, stop)
}

/// [`local_foot`] stopped once the distance or Newton's last step is within `enough`: any point
/// that near, for a caller to whom the nearest is worth no more.
pub(crate) fn foot_within(
    n: &NurbsSurface<3>,
    p: Point3,
    start: Point2,
    enough: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, f64)>, SurfaceError> {
    foot(n, p, start, (enough, false), budget, stop)
}

/// [`foot_within`], or [`foot_on_this_side`] with `held`.
fn foot(
    n: &NurbsSurface<3>,
    p: Point3,
    start: Point2,
    (enough, held): (f64, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, f64)>, SurfaceError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return Ok(None);
    }
    let mut search = Search {
        surface: n,
        domain: n.domain(),
        q: p,
        best_sq: f64::INFINITY,
        best_uv: start,
        eps: 0.0,
        slack: 0.0,
        between_sq: f64::INFINITY,
        enough_sq: 0.0,
        stop,
        seq: 0,
        held,
    };
    search.newton_within(start, enough, budget)?;
    Ok(search
        .best_sq
        .is_finite()
        .then(|| (search.best_uv, search.best_sq.sqrt())))
}

/// The most pieces [`farther_than`] tests before it leaves the question open.
const DECIDE_PIECES: usize = 256;

/// Whether every point of the surface whose [`patches`] these are is farther than `d` from
/// `p`: `Some(true)` proved (each piece of the patches bounded below past `d`, the bounds of the search), `Some(false)` where a
/// corner of a piece, a point of the surface, is within `d`, `None` past [`DECIDE_PIECES`]
/// pieces, at a piece with no floating point parameter to halve it at, or where `p` is not finite. Each patch's first piece and each piece tested is one
/// unit of `budget`; each test polls `stop`.
pub(crate) fn farther_than(
    patches: &[Patch],
    p: Point3,
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, SurfaceError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite() && d.is_finite()) {
        return Ok(None);
    }
    // A bound proves "farther" only past `d^2` rounded up.
    let d_sq = up(d * d);
    // Each patch's piece is built for the query: one unit.
    budget
        .charge(patches.len() as u64)
        .map_err(SurfaceError::Exhausted)?;
    let mut work = Vec::new();
    for patch in patches {
        work.push(Piece::of_patch(patch, p)?);
    }
    let mut tested = 0_usize;
    while let Some(piece) = work.pop() {
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        tested += 1;
        if piece.lb_sq > d_sq {
            continue;
        }
        if piece.corners().iter().any(|(sq, _)| *sq <= d * d) {
            return Ok(Some(false));
        }
        // A piece that would collapse leaves out all it holds between its two edges.
        if tested >= DECIDE_PIECES || piece.collapses() {
            return Ok(None);
        }
        let parts = piece.split()?;
        if parts.is_empty() {
            return Ok(None);
        }
        work.extend(parts);
    }
    Ok(Some(true))
}

/// The foot [`invert`] finds for `p`, by Newton from `from` alone, where it is proved that
/// foot ([`sole_foot`]), to [`FOOT_OFF`]; `None` where it is not, or `p` or `from` is not
/// finite.
pub(crate) fn proved_foot(
    n: &NurbsSurface<3>,
    p: Point3,
    from: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, SurfaceError> {
    if !(from.x.is_finite() && from.y.is_finite()) {
        return Ok(None);
    }
    let Some((uv, _)) = local_foot(n, p, from, budget, stop)? else {
        return Ok(None);
    };
    Ok(sole_foot(n, p, uv, budget, stop)?.then_some(uv))
}

/// The parts of a knot span each way about a foot that [`sole_foot`] tries as the box the
/// foot is alone in, widest first: a wide one leaves less of the surface to prove far.
const ALONE: [f64; 3] = [0.125, 0.03125, 0.0078125];

/// The most pieces [`sole_foot`] tests before it gives up.
const SOLE_PIECES: usize = 64;

/// How far a foot [`sole_foot`] passes may be from the nearest point (a ten-thousandth of the
/// resolution), and the most the normal may turn between the two (its sine).
const FOOT_OFF: f64 = 1e-9;

/// Whether `uv` is proved the foot of `p`: the surface has one nearest point, and `uv` is at it
/// to [`FOOT_OFF`]. Three things are proved of a box about `uv` inside one knot span each way:
/// - half the squared distance from `p` is strictly convex over it (its second partials,
///   enclosed over the box, make a positive definite matrix), so it has one minimum there;
/// - `uv` is at that minimum ([`Convex::settled`]): where Newton stopped is not taken for it;
/// - every point of the surface outside the box is farther from `p` than the point at `uv` is,
///   its rounding included (the bounds of the search), so the minimum is the surface's. A part
///   of it that may be as near and has no floating point parameter to halve it at is not shown
///   farther.
///
/// `false` proves nothing: beside a pole, a fold, a seam or a crease one or the other fails.
fn sole_foot(
    n: &NurbsSurface<3>,
    p: Point3,
    uv: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let axes = [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)];
    let mut span = [0; 2];
    let mut cell = [(0.0, 0.0); 2];
    for ((axis, t), (i, c)) in axes.into_iter().zip(span.iter_mut().zip(&mut cell)) {
        let k = n.knot_vector(axis);
        let Ok(at) = k.span(t, Approach::Above) else {
            return Ok(false);
        };
        let (Some(&lo), Some(&hi)) = (n.knots(axis).get(at), n.knots(axis).get(at + 1)) else {
            return Ok(false);
        };
        (*i, *c) = (at, (lo, hi));
    }
    let about = |part: f64| {
        let side = |t: f64, (lo, hi): (f64, f64)| {
            let w = part * (hi - lo);
            Ivl::new((t - w).max(lo), (t + w).min(hi))
        };
        [side(uv.x, cell[0]), side(uv.y, cell[1])]
    };
    let mut alone = None;
    for part in ALONE {
        budget.charge(1).map_err(Halt::Exhausted)?;
        stop.check().map_err(|_| Halt::Stopped)?;
        let over = about(part);
        if over.iter().any(|t| t.lo > t.hi) {
            return Ok(false);
        }
        if let Some(convex) = Convex::over(n, p, span, over) {
            alone = Some(convex);
            break;
        }
    }
    let Some(convex) = alone else {
        return Ok(false);
    };
    let Some(d_sq) = convex.settled(n, p, span, uv) else {
        return Ok(false);
    };
    let [u, v] = convex.over;
    let inside = |b: &Piece| u.lo <= b.lo.x && b.hi.x <= u.hi && v.lo <= b.lo.y && b.hi.y <= v.hi;

    let tree = n.patch_tree();
    if tree.nodes().is_empty() {
        return Ok(false);
    }
    let index = Index::new(n, tree, p);
    let mut nodes = vec![0];
    let mut work = Vec::new();
    while let Some(node) = nodes.pop() {
        budget.charge(1).map_err(Halt::Exhausted)?;
        stop.check().map_err(|_| Halt::Stopped)?;
        if index.node_sq(node) > d_sq {
            continue;
        }
        if let Some(halves) = index.halves(node) {
            nodes.extend(halves.map(|(half, _)| half));
            continue;
        }
        let run = tree.nodes().get(node).map_or(0..0, |nd| nd.run.clone());
        for at in run {
            if index.patch_sq(at) > d_sq {
                continue;
            }
            let Some(patch) = n.kept_patch(at) else {
                return Ok(false);
            };
            if work.len() >= SOLE_PIECES {
                return Ok(false);
            }
            work.push(Piece::of_patch(&patch, p)?);
        }
    }
    let mut tested = 0_usize;
    while let Some(piece) = work.pop() {
        budget.charge(1).map_err(Halt::Exhausted)?;
        stop.check().map_err(|_| Halt::Stopped)?;
        if piece.lb_sq > d_sq || inside(&piece) {
            continue;
        }
        tested += 1;
        // A point of the surface as near, outside the box: another foot, or a box too small.
        let nearer = |&(sq, at): &(f64, Point2)| {
            sq <= d_sq && !(u.lo <= at.x && at.x <= u.hi && v.lo <= at.y && at.y <= v.hi)
        };
        // A piece that would collapse leaves out all it holds between its two edges.
        if tested > SOLE_PIECES || piece.collapses() || piece.corners().iter().any(nearer) {
            return Ok(false);
        }
        let parts = piece.split()?;
        if parts.is_empty() {
            return Ok(false);
        }
        work.extend(parts);
    }
    Ok(true)
}

/// A box over which half the squared distance from a point to a surface's piece is proved
/// strictly convex.
struct Convex {
    over: [Ivl; 2],
    /// The partials of the surface over the box, its points less the query.
    jet: SurfaceJet<[Ivl; 3], 2>,
    /// Over the box, the least second partial of the half square in u and in v (positive).
    least: [f64; 2],
    /// Over the box, the most of its mixed partial over the root of `least`'s product: under 1.
    skew: f64,
}

/// The inner product of the partials `(a, b)` and `(c, d)`.
fn jet_dot(
    j: &SurfaceJet<[Ivl; 3], 2>,
    (a, b): (usize, usize),
    (c, d): (usize, usize),
) -> Option<Ivl> {
    let (x, y) = (j.get(a, b)?, j.get(c, d)?);
    Some(x[0] * y[0] + x[1] * y[1] + x[2] * y[2])
}

impl Convex {
    /// `None` where the convexity from `p` of the piece of `n` on `span` over `over` is not
    /// proved.
    fn over(n: &NurbsSurface<3>, p: Point3, span: [usize; 2], over: [Ivl; 2]) -> Option<Self> {
        let jet = n
            .partials_over_piece::<2>(span, over, About::Point([p.x, p.y, p.z]))
            .ok()?;
        let second = |i, k, at| Some(jet_dot(&jet, i, k)? + jet_dot(&jet, (0, 0), at)?);
        let a = second((1, 0), (1, 0), (2, 0))?.lo;
        let b = second((1, 0), (0, 1), (1, 1))?.mag();
        let c = second((0, 1), (0, 1), (0, 2))?.lo;
        if !(a > 0.0 && c > 0.0) {
            return None;
        }
        // Past the roundings of the two roots, their product and the quotient.
        let skew = up(b / (a.sqrt() * c.sqrt()) * (1.0 + gamma(8)));
        (skew < 1.0).then_some(Self {
            over,
            jet,
            least: [a, c],
            skew,
        })
    }

    /// The squared distance from `p` of the point at `uv`, in the box, rounding included, where
    /// `uv` is proved within [`FOOT_OFF`] of the box's nearest point, along the surface and in
    /// the normal's turn; `None` where it is not.
    ///
    /// With `e` from the minimum to `uv` and `g` the partials at `uv` of the half square, less
    /// any that points out of the box at its bound, convexity gives
    /// `a e_u^2 - 2 b |e_u e_v| + c e_v^2 <= |g_u e_u| + |g_v e_v|` with `a`, `b`, `c` bounds of
    /// the second partials over the box. In `(sqrt a e_u, sqrt c e_v)`, each parameter on its
    /// own scale, that is `|e| <= |(g_u / sqrt a, g_v / sqrt c)| / (1 - skew)`.
    fn settled(&self, n: &NurbsSurface<3>, p: Point3, span: [usize; 2], uv: Point2) -> Option<f64> {
        let here = [Ivl::new(uv.x, uv.x), Ivl::new(uv.y, uv.y)];
        let at = n
            .partials_over_piece::<2>(span, here, About::Point([p.x, p.y, p.z]))
            .ok()?;
        // The descent out of the box at its bound is not one within it.
        let within = |g: Ivl, t: f64, over: Ivl| match (t <= over.lo, t >= over.hi) {
            (true, true) => 0.0,
            (true, false) => (-g.lo).max(0.0),
            (false, true) => g.hi.max(0.0),
            (false, false) => g.mag(),
        };
        let [u, v] = self.over;
        let gu = within(jet_dot(&at, (1, 0), (0, 0))?, uv.x, u);
        let gv = within(jet_dot(&at, (0, 1), (0, 0))?, uv.y, v);
        let [ra, rc] = self.least.map(f64::sqrt);
        let wide = 1.0 + gamma(32);
        let (gu, gv) = (gu / ra, gv / rc);
        let most = (gu * gu + gv * gv).sqrt() / (1.0 - self.skew) * wide;
        let (eu, ev) = (most / ra * wide, most / rc * wide);

        let size = |j: &SurfaceJet<[Ivl; 3], 2>, a, b| {
            let x = j.get(a, b)?;
            Some(norm3_upper([x[0].mag(), x[1].mag(), x[2].mag()]))
        };
        let part = |a, b| size(&self.jet, a, b);
        let (su, sv, suv) = (part(1, 0)?, part(0, 1)?, part(1, 1)?);
        let moved = (su * eu + sv * ev) * wide;
        // The cross of the first partials, and the most it differs by between the two points.
        let ([x0, x1, x2], [y0, y1, y2]) = (at.get(1, 0)?, at.get(0, 1)?);
        let cross = [x1 * y2 - x2 * y1, x2 * y0 - x0 * y2, x0 * y1 - x1 * y0];
        let least = (cross[0].square() + cross[1].square() + cross[2].square())
            .lo
            .max(0.0)
            .sqrt();
        let differs =
            ((part(2, 0)? * eu + suv * ev) * sv + su * (suv * eu + part(0, 2)? * ev)) * wide;
        // Written so that a NaN fails.
        (moved <= FOOT_OFF && least > 0.0 && differs <= FOOT_OFF * least).then_some(up(jet_dot(
            &at,
            (0, 0),
            (0, 0),
        )?
        .hi))
    }
}

/// Whether every point of `n` is proved farther than `d` from `p`: the search of [`invert`]
/// with `d` as its incumbent, so a region is opened only where its bound is within `d`, and none
/// any more once a point within `d` is found. `false` where one was found, a piece closed at its
/// rounding or had no floating point parameter to halve it at, or `p` or `d` is not finite.
pub(crate) fn all_farther_than(
    n: &NurbsSurface<3>,
    p: Point3,
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite() && d.is_finite() && d >= 0.0) {
        return Ok(false);
    }
    // Past the roundings of the square, its root and the target's square.
    let d_sq = up(d * d * (1.0 + gamma(8)));
    let tree = n.patch_tree();
    if tree.nodes().is_empty() {
        return Ok(false);
    }
    let mut search = Search {
        surface: n,
        domain: n.domain(),
        q: p,
        best_sq: d_sq,
        best_uv: n.domain().min(),
        eps: 0.0,
        slack: 0.0,
        between_sq: f64::INFINITY,
        enough_sq: d_sq,
        stop,
        seq: 0,
        held: false,
    };
    Index::new(n, tree, p).search(&mut search, 0, budget)?;
    Ok(search.best_sq >= d_sq && search.gap() <= 0.0)
}

/// What [`nearest`] found.
struct Nearest {
    /// The `uv` of the foot.
    uv: Point2,
    /// The gap the search certified ([`invert_gapped`]), at least `eps`.
    gap: f64,
    /// The width the search was run to: [`GAP_REL`] of the problem's size, or the caller's
    /// `wide` where that is more.
    eps: f64,
}

/// The nearest point of `n` to `p` (finite), to at least `wide` ([`invert_gapped`]).
fn nearest(
    n: &NurbsSurface<3>,
    p: Point3,
    near: Option<Point2>,
    wide: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Nearest, Halt> {
    stop.check().map_err(|_| Halt::Stopped)?;
    let tree = n.patch_tree();
    let mut index = Index::new(n, tree, p);
    let mut search = Search {
        surface: n,
        domain: n.domain(),
        q: p,
        best_sq: f64::INFINITY,
        best_uv: n.domain().min(),
        eps: 0.0,
        slack: 0.0,
        between_sq: f64::INFINITY,
        enough_sq: 0.0,
        stop,
        seq: 0,
        held: false,
    };
    // The first incumbent: the best corner of the first leaf the walk reaches, nearer box
    // first (the least squared distance, the first patch then the first corner among
    // equals); then Newton from it and from `near`. The search below certifies the foot
    // whatever the incumbent, and starts a Newton run from any corner that beats it, so the
    // incumbent need not be the best corner of every patch: on a net of thin patches whose
    // boxes crowd about a foot that walk took hundreds of patches a query, where the search
    // after a foot on the surface opens none (row PF1931: about 1244 patches a query on the
    // 460 by 30 span flare offset).
    if !tree.nodes().is_empty() {
        let mut first = None;
        index.seed(&mut search, 0, &mut first, budget)?;
    }
    let seed = search.best_uv;
    search.newton(seed, budget)?;
    if let Some(near) = near.filter(|uv| uv.x.is_finite() && uv.y.is_finite()) {
        search.newton(near, budget)?;
    }
    let Some(root) = tree.nodes().first() else {
        return Err(Halt::Defect("the surface has no patch"));
    };
    // The gap is relative to the problem's size; where the bounds' own rounding is larger
    // (a surface far from the origin), a piece closes at it and widens the gap (`slack`).
    let (lo, hi) = (root.bounds.bbox.lo, root.bounds.bbox.hi);
    let diagonal = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length();
    search.eps = (GAP_REL * (diagonal + search.best_sq.sqrt())).max(wide);
    index.search(&mut search, 0, budget)?;
    // Polish the place: the search fixed the distance, Newton fixes the `uv`.
    let best = search.best_uv;
    search.newton(best, budget)?;
    Ok(Nearest {
        uv: search.best_uv,
        gap: search.gap(),
        eps: search.eps,
    })
}

// ---------------------------------------------------------------- the Bezier patches

// ---------------------------------------------------------------- the bound

/// `D = w P - q w` of a patch's net, and `w`: each coordinate's error is its inputs' (`q`
/// exact) and the rounding of the product and the difference, under
/// `2 eps (|w P| + |q w|)`, rounded up.
pub(crate) fn shifted(patch: &Patch, q: Point3) -> Vec<Hb> {
    let qs = [q.x, q.y, q.z];
    patch
        .net
        .iter()
        .map(|(h, e)| {
            let (w, ew) = (at(h, 3), at(e, 3));
            let mut out = ([0.0; 4], [0.0; 4]);
            for (k, &qk) in qs.iter().enumerate() {
                let (pw, qw) = (at(h, k), qk * w);
                let err = at(e, k) + qk.abs() * ew + 2.0 * f64::EPSILON * (pw.abs() + qw.abs());
                if let (Some(slot), Some(se)) = (out.0.get_mut(k), out.1.get_mut(k)) {
                    *slot = pw - qw;
                    *se = up(err);
                }
            }
            if let (Some(slot), Some(se)) = (out.0.get_mut(3), out.1.get_mut(3)) {
                *slot = w;
                *se = ew;
            }
            out
        })
        .collect()
}

/// The squared distance at each corner of a net of `D` and `w` over `[lo, hi]`, and its
/// `uv`: the corner coefficients are surface points (to rounding, far under `eps`).
fn corners(lo: Point2, hi: Point2, (du, dv): (usize, usize), net: &[Hb]) -> [(f64, Point2); 4] {
    let sq = |i: usize, j: usize| {
        let h = net.get(i * (dv + 1) + j).map_or([f64::NAN; 4], |c| c.0);
        Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]).length_squared()
    };
    [
        (sq(0, 0), lo),
        (sq(du, 0), Point2::new(hi.x, lo.y)),
        (sq(0, dv), Point2::new(lo.x, hi.y)),
        (sq(du, dv), hi),
    ]
}

/// A piece of a patch: its uv rectangle, the Bernstein coefficients of `w (S - q)` and `w`
/// as `(D_x, D_y, D_z, w)` with a bound of each one's error (row `i` along `u`), and the
/// certified lower bound of `|S - q|^2` over it.
#[derive(Debug, Clone)]
struct Piece {
    lo: Point2,
    hi: Point2,
    degrees: (usize, usize),
    net: Vec<Hb>,
    lb_sq: f64,
    /// Whether the distance bound's coefficients are all equal along `u`, along `v`: the
    /// distance is constant there (a query on a cylinder's axis, at a sphere's centre), and
    /// halving that parameter tightens nothing. A hint to the split only.
    flat: (bool, bool),
}

const DEFECT_BERNSTEIN: &str = "a patch's Bernstein form could not be built";

impl Piece {
    /// `D = w P - q w`: each coordinate's error is its inputs' (`q` exact) and the rounding
    /// of the product and the difference, under `2 eps (|w P| + |q w|)`, rounded up.
    fn of_patch(patch: &Patch, q: Point3) -> Result<Self, Halt> {
        Self::new(patch.lo, patch.hi, patch.degrees, shifted(patch, q))
    }

    fn new(lo: Point2, hi: Point2, degrees: (usize, usize), net: Vec<Hb>) -> Result<Self, Halt> {
        let piece = Self::unbounded(lo, hi, degrees, net);
        let hull = piece.hull_bound_sq();
        piece.bounded(hull)
    }

    /// [`Self::new`] where its bound may be below `target_sq` (always where `None`): `None`
    /// where the hull bound ([`Self::hull_bound_sq`]) alone is not below it. The bound is
    /// the larger of the hull bound and the quotient's, so such a piece's bound would not be
    /// below `target_sq` either; it is dropped without the quotient's four products (row
    /// SD157: of the pieces a search halved off on the stealth body, more than half). A
    /// piece kept has the same bound, bit for bit, as [`Self::new`]'s.
    fn below(
        lo: Point2,
        hi: Point2,
        degrees: (usize, usize),
        net: Vec<Hb>,
        target_sq: Option<f64>,
    ) -> Result<Option<Self>, Halt> {
        let piece = Self::unbounded(lo, hi, degrees, net);
        let hull = piece.hull_bound_sq();
        if target_sq.is_some_and(|t| hull.partial_cmp(&t) != Some(Ordering::Less)) {
            return Ok(None);
        }
        piece.bounded(hull).map(Some)
    }

    /// The piece with no bound yet (0, no direction flat).
    const fn unbounded(lo: Point2, hi: Point2, degrees: (usize, usize), net: Vec<Hb>) -> Self {
        Self {
            lo,
            hi,
            degrees,
            net,
            lb_sq: 0.0,
            flat: (false, false),
        }
    }

    /// The piece with its bound: the larger of `hull`, its [`Self::hull_bound_sq`], and the
    /// quotient's ([`lower_bound_sq`]).
    fn bounded(mut self, hull: f64) -> Result<Self, Halt> {
        let (du, dv) = self.degrees;
        // Each coordinate's form: its coefficients and their largest error, the four read
        // in one pass over the net (row SD157: a pass each).
        let mut coefficients: [Vec<f64>; 4] =
            core::array::from_fn(|_| Vec::with_capacity(self.net.len()));
        let mut errs = [0.0_f64; 4];
        for (h, e) in &self.net {
            for (k, (c, m)) in coefficients.iter_mut().zip(&mut errs).enumerate() {
                c.push(at(h, k));
                *m = m.max(at(e, k));
            }
        }
        let form = |c: Vec<f64>, err: f64| -> Result<Bounded, Halt> {
            Bernstein2::new(du, dv, c)
                .map(|f| Bounded { f, err })
                .map_err(|_| Halt::Defect(DEFECT_BERNSTEIN))
        };
        let [cx, cy, cz, cw] = coefficients;
        let [ex, ey, ez, ew] = errs;
        let d = [form(cx, ex)?, form(cy, ey)?, form(cz, ez)?];
        let (quotient, flat) = lower_bound_sq(&d, &form(cw, ew)?, (du, dv))
            .map_err(|()| Halt::Defect(DEFECT_BERNSTEIN))?;
        self.lb_sq = quotient.max(hull);
        self.flat = flat;
        Ok(self)
    }

    /// The most a coefficient's rounding moves its Euclidean `S - q`: the largest
    /// `(|e_x| + |e_y| + |e_z| + 4 eps |D_k|) / (w_k - e_w)` over the coefficients (the
    /// coefficient errors and the hull bound's own rounding, over the least weight they
    /// allow), rounded up; infinite where a weight is not certainly positive. No halving takes
    /// it off: a piece's bound may sit this far under its true least distance however small.
    fn rounding(&self) -> f64 {
        let mut most = 0.0_f64;
        for (h, e) in &self.net {
            let size = h[0].abs() + h[1].abs() + h[2].abs();
            let num = up(e[0] + e[1] + e[2] + 4.0 * f64::EPSILON * size);
            let den = (h[3] - e[3]) * (1.0 - 2.0 * f64::EPSILON);
            if den.is_nan() || den <= 0.0 {
                return f64::INFINITY;
            }
            most = most.max(up(num / den));
        }
        most
    }

    /// The Euclidean `S - q` of coefficient `k`, `D_k / w_k`.
    fn rel(&self, k: usize) -> Vec3 {
        let h = self.net.get(k).map_or([f64::NAN; 4], |c| c.0);
        Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
    }

    /// The index of coefficient `(i, j)`.
    const fn index(&self, i: usize, j: usize) -> usize {
        i * (self.degrees.1 + 1) + j
    }

    /// The squared distance at each corner and its `uv`: the corner coefficients are surface
    /// points (to rounding, far under `eps`).
    fn corners(&self) -> [(f64, Point2); 4] {
        corners(self.lo, self.hi, self.degrees, &self.net)
    }

    /// The length of the control polygon along each parameter, longest over the other's
    /// rows, of the Euclidean points `D_k / w_k` (positive weights).
    fn extents(&self) -> (f64, f64) {
        let (du, dv) = self.degrees;
        let e = |i, j| self.rel(self.index(i, j));
        let along_u = (0..=dv)
            .map(|j| {
                (0..du)
                    .map(|i| (e(i + 1, j) - e(i, j)).length())
                    .sum::<f64>()
            })
            .fold(0.0, f64::max);
        let along_v = (0..=du)
            .map(|i| {
                (0..dv)
                    .map(|j| (e(i, j + 1) - e(i, j)).length())
                    .sum::<f64>()
            })
            .fold(0.0, f64::max);
        (along_u, along_v)
    }

    /// The square of `min_k (D_k . n) / w_k` for the unit `n` toward the mean of the
    /// corners' `S - q`, each term taken at the side of its error bound that lowers it,
    /// rounded down; 0 where a term is not positive (no bound).
    ///
    /// `S - q = sum_k D_k B_k / sum_k w_k B_k`, so `(S - q) . n` is a mean of the
    /// `(D_k . n) / w_k` with the positive weights `w_k B_k`, and `|S - q| >= (S - q) . n`.
    /// It takes no product of the forms and each coefficient carries its own error, so a
    /// tiny weight, whose coefficients are tiny against the largest, leaves it sharp.
    fn hull_bound_sq(&self) -> f64 {
        let (du, dv) = self.degrees;
        let sum = [(0, 0), (du, 0), (0, dv), (du, dv)]
            .into_iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, (i, j)| {
                s + self.rel(self.index(i, j))
            });
        let len = sum.length();
        if !(len > 0.0 && len.is_finite()) {
            return 0.0;
        }
        // `|n| <= 1` whatever the rounding of the length and the quotients.
        let n = sum * (1.0 / (len * (1.0 + 4.0 * f64::EPSILON)));
        let mut least = f64::INFINITY;
        for (h, e) in &self.net {
            let terms = [h[0] * n.x, h[1] * n.y, h[2] * n.z];
            let dot = terms[0] + terms[1] + terms[2];
            let size = terms[0].abs() + terms[1].abs() + terms[2].abs();
            // `|err . n| <= sum err` for `|n| <= 1`; the dot's rounding is under `4 eps size`.
            let slack = up(e[0] + e[1] + e[2] + 4.0 * f64::EPSILON * size);
            let num = (dot - slack) * (1.0 - 2.0 * f64::EPSILON);
            let den = up(h[3] + e[3]);
            if !(num > 0.0 && den > 0.0 && den.is_finite()) {
                return 0.0;
            }
            least = least.min(num / den);
        }
        if !least.is_finite() {
            return 0.0;
        }
        let lb = least * (1.0 - 2.0 * f64::EPSILON);
        lb * lb * (1.0 - 4.0 * f64::EPSILON)
    }

    /// The piece's two edges at its ends in `u` (`along_u`) or `v`, each of degree 0 there,
    /// those [`Self::below`] `target_sq`.
    fn edges(&self, along_u: bool, target_sq: Option<f64>) -> Result<Vec<Self>, Halt> {
        let (du, dv) = self.degrees;
        let line = |end: usize| -> Vec<Hb> {
            if along_u {
                (0..=dv)
                    .filter_map(|j| self.net.get(self.index(end, j)).copied())
                    .collect()
            } else {
                (0..=du)
                    .filter_map(|i| self.net.get(self.index(i, end)).copied())
                    .collect()
            }
        };
        let (deg, (lo, hi)) = if along_u {
            (
                (0, dv),
                (
                    Point2::new(self.hi.x, self.lo.y),
                    Point2::new(self.lo.x, self.hi.y),
                ),
            )
        } else {
            (
                (du, 0),
                (
                    Point2::new(self.lo.x, self.hi.y),
                    Point2::new(self.hi.x, self.lo.y),
                ),
            )
        };
        let end = if along_u { du } else { dv };
        Ok([
            Self::below(self.lo, hi, deg, line(0), target_sq)?,
            Self::below(lo, self.hi, deg, line(end), target_sq)?,
        ]
        .into_iter()
        .flatten()
        .collect())
    }

    /// The midpoint of the piece's `uv` rectangle, rounded, and whether it is inside it in `u`
    /// and in `v`: where it is not the parameter is not halved.
    fn middle(&self) -> (Point2, [bool; 2]) {
        let m = Point2::new(0.5 * (self.lo.x + self.hi.x), 0.5 * (self.lo.y + self.hi.y));
        let u = self.lo.x < m.x && m.x < self.hi.x;
        (m, [u, self.lo.y < m.y && m.y < self.hi.y])
    }

    /// Whether [`Self::split`] would leave only the piece's two edges in a parameter, and
    /// nothing of what the surface holds between them.
    fn collapses(&self) -> bool {
        let (_, [u, v]) = self.middle();
        (!u && self.lo.x < self.hi.x) || (!v && self.lo.y < self.hi.y)
    }

    /// The piece halved in the parameter along which its control polygon is more than twice
    /// as long as along the other, else quartered. A parameter whose interval holds no
    /// floating point value inside is not halved: the piece is its two edges in that
    /// parameter instead, the only `uv`s floating point holds there (a knot span of one
    /// ulp, whose patch can be long). A piece that is a point gives none.
    fn split(&self) -> Result<Vec<Self>, Halt> {
        self.split_below(None)
    }

    /// [`Self::split`]'s parts [`Self::below`] `target_sq`: a part dropped would not be.
    fn split_below(&self, target_sq: Option<f64>) -> Result<Vec<Self>, Halt> {
        let (m, [mut su, mut sv]) = self.middle();
        if !su && self.lo.x < self.hi.x {
            return self.edges(true, target_sq);
        }
        if !sv && self.lo.y < self.hi.y {
            return self.edges(false, target_sq);
        }
        let (lu, lv) = self.extents();
        if su && sv {
            if self.flat.0 && !self.flat.1 {
                // The distance is constant along `u`: only `v` tightens the bound.
                su = false;
            } else if (self.flat.1 && !self.flat.0) || lu > 2.0 * lv {
                sv = false;
            } else if lv > 2.0 * lu {
                su = false;
            }
        }
        if !(su || sv) {
            return Ok(Vec::new());
        }
        // Each part halved straight from its net (row SD157: the whole net was copied first).
        let halve_u = |lo: Point2, hi: Point2, net: &[Hb]| {
            let (a, b) = halved_at(net, self.degrees, true, off_half(self.lo.x, self.hi.x));
            [
                (lo, Point2::new(m.x, hi.y), a),
                (Point2::new(m.x, lo.y), hi, b),
            ]
        };
        let halve_v = |lo: Point2, hi: Point2, net: &[Hb]| {
            let (a, b) = halved_at(net, self.degrees, false, off_half(self.lo.y, self.hi.y));
            [
                (lo, Point2::new(hi.x, m.y), a),
                (Point2::new(lo.x, m.y), hi, b),
            ]
        };
        let parts: Vec<(Point2, Point2, Vec<Hb>)> = match (su, sv) {
            (true, false) => halve_u(self.lo, self.hi, &self.net).into(),
            (false, _) => halve_v(self.lo, self.hi, &self.net).into(),
            (true, true) => halve_u(self.lo, self.hi, &self.net)
                .into_iter()
                .flat_map(|(lo, hi, net)| halve_v(lo, hi, &net))
                .collect(),
        };
        let mut out = Vec::with_capacity(parts.len());
        for (lo, hi, net) in parts {
            out.extend(Self::below(lo, hi, self.degrees, net, target_sq)?);
        }
        Ok(out)
    }
}

/// How far past the middle of `[lo, hi]`, as a fraction of it, the midpoint computed for it
/// is: 0 where that is exact, else to a relative error under `2 eps`. Over an interval a few
/// floating point values long it is a good part of it. Over an interval longer than the largest
/// number the fraction is taken of its halves; one below the least normal number is given as
/// that number, which [`near_mid`] charges ([`SMALL_SHARE`]).
pub(crate) fn off_half(lo: f64, hi: f64) -> f64 {
    let (s, e) = two_sum(lo, hi);
    // What the sum lost, and its half (in the subnormals); one of them is 0.
    let lost = e + (s - 2.0 * (0.5 * s));
    if lost == 0.0 {
        0.0
    } else {
        let span = hi - lo;
        let off = if span.is_finite() {
            -0.5 * (lost / span)
        } else {
            -0.25 * (lost / (0.5 * hi - 0.5 * lo))
        };
        if off.abs() < f64::MIN_POSITIVE {
            f64::MIN_POSITIVE.copysign(-lost)
        } else {
            off
        }
    }
}

/// The point `1/2 + off` of the way from `a` to `b` and its error, `off` ([`off_half`], at
/// most 1/2 in size) within `2 eps` of itself, or [`SMALL_SHARE`] where it is no more than the
/// least normal number: the inputs' errors mixed as the values are, one rounding of each of the
/// two sums, and under `5 eps` of the step, rounded up.
fn near_mid(a: &Hb, b: &Hb, off: f64) -> Hb {
    let mut out = ([0.0; 4], [0.0; 4]);
    for k in 0..4 {
        let (va, vb) = (at(&a.0, k), at(&b.0, k));
        let (m, step) = (0.5 * (va + vb), off * (vb - va));
        let v = m + step;
        let mixed = (0.5 - off) * at(&a.1, k) + (0.5 + off) * at(&b.1, k);
        let mut e = mixed * (1.0 + 8.0 * f64::EPSILON)
            + f64::EPSILON * (0.5 * (m.abs() + v.abs()) * (1.0 + f64::EPSILON) + 6.0 * step.abs());
        if off.abs() <= f64::MIN_POSITIVE {
            e += SMALL_SHARE * ((vb - va).abs() + at(&a.1, k) + at(&b.1, k));
        }
        if let (Some(slot), Some(err)) = (out.0.get_mut(k), out.1.get_mut(k)) {
            *slot = v;
            *err = up(e);
        }
    }
    out
}

/// A net of degrees `(du, dv)` halved in `u` (`along_u`) or in `v`.
pub(crate) fn halved(net: &[Hb], degrees: (usize, usize), along_u: bool) -> (Vec<Hb>, Vec<Hb>) {
    halved_by(net, degrees, along_u, mid)
}

/// [`halved`], but `off` past the middle ([`off_half`]): where the piece's `uv` is halved, so
/// that each part's net is the surface over the part's own `lo` and `hi`, its error included.
pub(crate) fn halved_at(
    net: &[Hb],
    degrees: (usize, usize),
    along_u: bool,
    off: f64,
) -> (Vec<Hb>, Vec<Hb>) {
    if off == 0.0 {
        // perf: [`near_mid`]'s own point there.
        return halved(net, degrees, along_u);
    }
    // perf: dearer than a plain midpoint; 5% on 2000 searches of a bicubic net of 81 patches.
    halved_by(net, degrees, along_u, |a, b| near_mid(a, b, off))
}

/// A net split in `u` (`along_u`) or in `v`, `step` making each level's points.
fn halved_by(
    net: &[Hb],
    degrees: (usize, usize),
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    if degrees == (3, 3)
        && let Ok(net) = <&[Hb; 16]>::try_from(net)
    {
        return halved_bicubic(net, along_u, step);
    }
    split_net(net, degrees, along_u, step)
}

/// [`halved_by`] of a bicubic net: each line's de Casteljau levels written out, the same
/// points as [`split_net`] makes, so the same parts bit for bit
/// (row SD157: the patches a NURBS inversion halves are bicubic, and the general levels'
/// buffer and lookups were most of a halving's work).
fn halved_bicubic(
    net: &[Hb; 16],
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    let (mut lower, mut upper) = (*net, *net);
    let put = |part: &mut [Hb; 16], k: usize, x: Hb| {
        if let Some(slot) = part.get_mut(k) {
            *slot = x;
        }
    };
    for line in 0..4 {
        let idx = |t: usize| if along_u { t * 4 + line } else { line * 4 + t };
        let p = |t: usize| {
            net.get(idx(t))
                .copied()
                .unwrap_or(([f64::NAN; 4], [f64::NAN; 4]))
        };
        let (p0, p1, p2, p3) = (p(0), p(1), p(2), p(3));
        let (a, b, c) = (step(&p0, &p1), step(&p1, &p2), step(&p2, &p3));
        let (d, e) = (step(&a, &b), step(&b, &c));
        let f = step(&d, &e);
        for (k, x) in [(0, p0), (1, a), (2, d), (3, f)] {
            put(&mut lower, idx(k), x);
        }
        for (k, x) in [(3, p3), (2, c), (1, e), (0, f)] {
            put(&mut upper, idx(k), x);
        }
    }
    (lower.to_vec(), upper.to_vec())
}

/// A net of degrees `(du, dv)` over `lo..hi` in `u` (`along_u`) or in `v`, split there at the
/// parameter `t` between them: each part's net is the surface over the exact `lo..t` and
/// `t..hi`, its error included. The step takes its fraction from the parameters ([`lerp`]),
/// so the fraction's rounding is charged; a fraction rounded before it is not, where the
/// step is taken from the far end (row PF8274).
pub(crate) fn split_at(
    net: &[Hb],
    degrees: (usize, usize),
    along_u: bool,
    t: f64,
    (lo, hi): (f64, f64),
) -> (Vec<Hb>, Vec<Hb>) {
    split_net(net, degrees, along_u, |a, b| lerp(a, b, t, lo, hi))
}

/// A net of degrees `(du, dv)` split in `u` (`along_u`) or in `v`, each line by de
/// Casteljau's levels, each level's points made by `step` from the level before. The levels
/// are made in place in one buffer for every line (row SD157: a vector per level and per
/// line was a tenth of a NURBS inversion's work); the parts are the first and the last point
/// of each level, the same points as a level made whole.
fn split_net(
    net: &[Hb],
    (du, dv): (usize, usize),
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    let (mut lower, mut upper) = (net.to_vec(), net.to_vec());
    let (lines, len) = if along_u {
        (dv + 1, du + 1)
    } else {
        (du + 1, dv + 1)
    };
    let mut level: Vec<Hb> = Vec::with_capacity(len);
    for line in 0..lines {
        let idx = |t: usize| {
            if along_u {
                t * (dv + 1) + line
            } else {
                line * (dv + 1) + t
            }
        };
        level.clear();
        level.extend((0..len).filter_map(|t| net.get(idx(t)).copied()));
        let n = level.len();
        for r in 0..n {
            if r > 0 {
                for j in 0..n - r {
                    if let (Some(a), Some(b)) = (level.get(j), level.get(j + 1)) {
                        let m = step(a, b);
                        if let Some(slot) = level.get_mut(j) {
                            *slot = m;
                        }
                    }
                }
            }
            // Level `r` holds `n - r` points: its first is the lower part's point `r`, its
            // last the upper part's point `n - 1 - r`.
            let last = n - 1 - r;
            if let (Some(&x), Some(l)) = (level.first(), lower.get_mut(idx(r))) {
                *l = x;
            }
            if let (Some(&y), Some(u)) = (level.get(last), upper.get_mut(idx(last))) {
                *u = y;
            }
        }
    }
    (lower, upper)
}

/// `min_k N_k / W_k` of `N = D . D`, `W = w^2`, each coefficient taken at the side of its
/// error bound that lowers the quotient, the quotient rounded down; 0 where a form is not
/// finite (no bound).
fn lower_bound_sq(
    d: &[Bounded; 3],
    w: &Bounded,
    (du, dv): (usize, usize),
) -> Result<(f64, (bool, bool)), ()> {
    let mut n = d[0].mul(&d[0]).map_err(|_| ())?;
    for c in d.iter().skip(1) {
        n = n
            .plus_scaled(&c.mul(c).map_err(|_| ())?, 1.0)
            .map_err(|_| ())?;
    }
    let ww = w.mul(w).map_err(|_| ())?;
    if !(n.is_finite() && ww.is_finite()) {
        return Ok((0.0, (false, false)));
    }
    // Each quotient computed where it is read, the same bits each time (row SD157: no
    // vector of them).
    let (nc, wc) = (n.f.coefficients(), ww.f.coefficients());
    let quotient = |k: usize| match (nc.get(k), wc.get(k)) {
        (Some(&nk), Some(&wk)) => (nk - n.err).max(0.0) / (wk + ww.err),
        _ => f64::NAN,
    };
    let count = nc.len().min(wc.len());
    let (lb, top) = (0..count)
        .map(quotient)
        .fold((f64::INFINITY, 0.0), |(lb, top), x| {
            (f64::min(lb, x), f64::max(top, x))
        });
    // The coefficients are `(2 du + 1) x (2 dv + 1)`, row `i` along `u`.
    let (nu, nv) = (2 * du + 1, 2 * dv + 1);
    let least_w =
        ww.f.coefficients()
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
    let tol = FLAT * top + 2.0 * n.err / (least_w + ww.err).max(f64::MIN_POSITIVE);
    let at = |i: usize, j: usize| {
        let k = i * nv + j;
        if k < count { quotient(k) } else { f64::NAN }
    };
    let flat_u = (0..nv).all(|j| (1..nu).all(|i| (at(i, j) - at(0, j)).abs() <= tol));
    let flat_v = (0..nu).all(|i| (1..nv).all(|j| (at(i, j) - at(i, 0)).abs() <= tol));
    Ok(((lb * (1.0 - 4.0 * f64::EPSILON)).max(0.0), (flat_u, flat_v)))
}

/// How near equal (relative to the largest) the bound's coefficients along a parameter must
/// be to call the distance constant there.
const FLAT: f64 = 1e-13;

// ---------------------------------------------------------------- the patch index

/// A lower bound of the squared distance from `q` to every point of a surface whose
/// control points `b` holds, below every squared distance computed at a corner of its
/// patches too.
///
/// The surface lies in the hull of its control points (positive weights), so each axis's
/// gap from `q` to the box bounds the distance. A corner's computed distance can fall short
/// of the true one by its rounding: blossoming and the shift to `q` round at most about
/// `3 (p + q) + 4` times, each by `eps` of the largest `|w P|` or `|q w|`, which divided by
/// the corner's weight is `eps R m` with `R` the greatest weight over the least and `m` the
/// largest coordinate. Each gap is taken short by `eps (64 (p + q + 1) R + 16) m`, ample for
/// that and for the gap's own rounding, and the sum short by `16 eps`. 0 where anything is
/// not finite.
fn box_sq(b: &PatchBox<3>, q: Point3, (p, r): (usize, usize)) -> f64 {
    let [wl, wh] = b.weights;
    let ratio = wh / wl;
    if !(wl > 0.0 && ratio.is_finite()) {
        return 0.0;
    }
    let rel = f64::EPSILON * (64.0 * (p + r + 1) as f64 * ratio + 16.0);
    let mut sum = 0.0;
    for ((&lo, &hi), qk) in b.bbox.lo.iter().zip(&b.bbox.hi).zip([q.x, q.y, q.z]) {
        let m = lo.abs().max(hi.abs()).max(qk.abs());
        let gap = (lo - qk).max(qk - hi).max(0.0) - rel * m;
        if gap > 0.0 {
            sum += gap * gap;
        }
    }
    let out = sum * (1.0 - 16.0 * f64::EPSILON);
    if out.is_finite() { out } else { 0.0 }
}

/// A patch's uv rectangle and its net shifted to the query ([`shifted`]).
type Shifted = (Point2, Point2, Vec<Hb>);

/// A query's view of the surface's [`PatchTree`]: each patch's net, shifted to the query,
/// built once when the search first reaches it.
struct Index<'a> {
    n: &'a NurbsSurface<3>,
    tree: &'a PatchTree<3>,
    q: Point3,
    degrees: (usize, usize),
    /// By position in the tree's patches: the patch's uv rectangle and `D = w P - q w`
    /// ([`shifted`]); `None` for a patch without a finite box (never searched).
    built: HashMap<usize, Option<Shifted>>,
}

impl<'a> Index<'a> {
    fn new(n: &'a NurbsSurface<3>, tree: &'a PatchTree<3>, q: Point3) -> Self {
        Self {
            n,
            tree,
            q,
            degrees: (n.degree(ParamAxis::U), n.degree(ParamAxis::V)),
            built: HashMap::new(),
        }
    }

    /// [`box_sq`] of node `node`, `INFINITY` past the nodes.
    fn node_sq(&self, node: usize) -> f64 {
        self.tree
            .nodes()
            .get(node)
            .map_or(f64::INFINITY, |nd| box_sq(&nd.bounds, self.q, self.degrees))
    }

    /// [`box_sq`] of the patch at position `at` (its box kept with the tree).
    fn patch_sq(&self, at: usize) -> f64 {
        self.tree
            .patch_boxes()
            .get(at)
            .map_or(f64::INFINITY, |b| box_sq(b, self.q, self.degrees))
    }

    /// The patch at position `at`, shifted to the query on first use, one unit: the
    /// surface's kept patch ([`NurbsSurface::kept_patch`], blossomed once for every query on
    /// the surface: row PF1931), bit for bit [`patch_at`](scx_nurbs_surface::bezier::patch_at)'s.
    fn patch(
        &mut self,
        at: usize,
        search: &Search<'_>,
        budget: &mut Budget,
    ) -> Result<Option<&Shifted>, Halt> {
        if !self.built.contains_key(&at) {
            search.tick(budget)?;
            let made = self
                .n
                .kept_patch(at)
                .map(|patch| (patch.lo, patch.hi, shifted(&patch, self.q)));
            self.built.insert(at, made);
        }
        Ok(self.built.get(&at).and_then(Option::as_ref))
    }

    /// The two halves of `node`, nearer box first (the first among equals).
    fn halves(&self, node: usize) -> Option<[(usize, f64); 2]> {
        let [a, b] = self.tree.nodes().get(node)?.halves?;
        let (la, lb) = (self.node_sq(a), self.node_sq(b));
        Some(if lb < la {
            [(b, lb), (a, la)]
        } else {
            [(a, la), (b, lb)]
        })
    }

    /// The best corner of the patches of the first leaf below `node` into the incumbent,
    /// nearer box first; a box farther than the incumbent is skipped, its corners being no
    /// nearer. `first` keeps the incumbent's patch and corner, to break exact ties toward the
    /// first patch and its first corner. Whether a leaf was taken.
    fn seed(
        &mut self,
        search: &mut Search<'_>,
        node: usize,
        first: &mut Option<(usize, usize)>,
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        search.tick(budget)?;
        if self.node_sq(node) > search.best_sq {
            return Ok(false);
        }
        if let Some(halves) = self.halves(node) {
            for (half, _) in halves {
                if self.seed(search, half, first, budget)? {
                    return Ok(true);
                }
            }
            return Ok(false);
        }
        let run = self
            .tree
            .nodes()
            .get(node)
            .map_or(0..0, |nd| nd.run.clone());
        let degrees = self.degrees;
        for at in run {
            if self.patch_sq(at) > search.best_sq {
                continue;
            }
            let Some((lo, hi, net)) = self.patch(at, search, budget)? else {
                continue;
            };
            for (k, (sq, uv)) in corners(*lo, *hi, degrees, net).into_iter().enumerate() {
                let earlier = first.is_some_and(|f| (at, k) < f);
                if sq < search.best_sq || (sq == search.best_sq && earlier) {
                    search.best_sq = sq;
                    search.best_uv = uv;
                    *first = Some((at, k));
                }
            }
        }
        Ok(first.is_some())
    }

    /// Searches the patches below `node`, nearer box first: a node whose box may not beat
    /// the incumbent by `eps` is dropped (one unit to test); a leaf's patches are bounded
    /// (one unit each piece) and refined in order of their bounds (the first among equals).
    fn search(
        &mut self,
        search: &mut Search<'_>,
        node: usize,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        search.tick(budget)?;
        if !search.open(self.node_sq(node)) {
            return Ok(());
        }
        if let Some(halves) = self.halves(node) {
            for (half, _) in halves {
                self.search(search, half, budget)?;
            }
            return Ok(());
        }
        let run = self
            .tree
            .nodes()
            .get(node)
            .map_or(0..0, |nd| nd.run.clone());
        let degrees = self.degrees;
        let mut pieces = Vec::new();
        for at in run {
            if !search.open(self.patch_sq(at)) {
                continue;
            }
            let Some((lo, hi, net)) = self.patch(at, search, budget)? else {
                continue;
            };
            let (lo, hi, net) = (*lo, *hi, net.clone());
            search.tick(budget)?;
            // A patch whose hull bound is not below the target now never is: the incumbent
            // only falls, and the refinement would close it untouched.
            pieces.extend(Piece::below(
                lo,
                hi,
                degrees,
                net,
                Some(search.target_sq()),
            )?);
        }
        pieces.sort_by(|a, b| a.lb_sq.total_cmp(&b.lb_sq));
        for piece in pieces {
            search.refine(piece, budget)?;
        }
        Ok(())
    }
}

// ---------------------------------------------------------------- the search

/// A piece waiting in a leaf's refinement, ordered so the heap pops the least bound first
/// (then the earliest pushed).
struct Queued {
    seq: u64,
    piece: Piece,
}

impl PartialEq for Queued {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Queued {}

impl PartialOrd for Queued {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Queued {
    fn cmp(&self, other: &Self) -> Ordering {
        // reversed: `BinaryHeap` pops the greatest
        other
            .piece
            .lb_sq
            .total_cmp(&self.piece.lb_sq)
            .then(other.seq.cmp(&self.seq))
    }
}

struct Search<'a> {
    surface: &'a NurbsSurface<3>,
    domain: Extent2d,
    q: Point3,
    /// The incumbent: the least squared distance found, and where.
    best_sq: f64,
    best_uv: Point2,
    /// The certified gap.
    eps: f64,
    /// The most a piece closed at its rounding ([`Piece::rounding`]) may hold a point nearer
    /// than the incumbent: the certified gap is the larger of this and `eps`.
    slack: f64,
    /// The least bound (squared) of a piece that became its two edges
    /// ([`Piece::collapses`]): what it holds between them, at no floating point `uv`, is no
    /// nearer than this. Infinite where there was none.
    between_sq: f64,
    /// An incumbent nearer than this (squared) ends the search: no nearer one is asked for. 0
    /// asks for the nearest.
    enough_sq: f64,
    stop: &'a Stop,
    seq: u64,
    /// Whether a descent stays at the net's ends also where the net repeats there
    /// ([`foot_on_this_side`]).
    held: bool,
}

impl Search<'_> {
    /// Charges one unit to `budget` and polls the stop flag.
    fn tick(&self, budget: &mut Budget) -> Result<(), Halt> {
        budget.charge(1).map_err(Halt::Exhausted)?;
        self.stop.check().map_err(|_| Halt::Stopped)
    }

    /// The squared distance a region must beat to matter: `(best - eps)^2`, 0 once the
    /// incumbent is within `eps` of the query, or near enough.
    fn target_sq(&self) -> f64 {
        if self.best_sq < self.enough_sq {
            return 0.0;
        }
        let t = self.best_sq.sqrt() - self.eps;
        if t > 0.0 { t * t } else { 0.0 }
    }

    /// The certified gap of the finished search: no point of the surface is nearer than the
    /// incumbent less it.
    fn gap(&self) -> f64 {
        let gap = self.eps.max(self.slack);
        if self.between_sq < self.best_sq {
            gap.max(self.short(self.between_sq))
        } else {
            gap
        }
    }

    /// How far the bound `lb_sq` (squared) lies below the incumbent, rounded up: the two
    /// square roots rounded, each under `eps / 2` of the incumbent.
    fn short(&self, lb_sq: f64) -> f64 {
        let best = self.best_sq.sqrt();
        up(best - lb_sq.sqrt() + f64::EPSILON * best)
    }

    /// Whether a region bounded below by `lb_sq` may hold a nearer point.
    fn open(&self, lb_sq: f64) -> bool {
        lb_sq < self.target_sq()
    }

    fn take(&mut self, sq: f64, uv: Point2) {
        if sq < self.best_sq {
            self.best_sq = sq;
            self.best_uv = uv;
        }
    }

    /// The squared distance at `uv`, from the surface.
    fn eval_sq(&self, uv: Point2) -> Option<f64> {
        let s = self.surface.point(uv.to_array(), ABOVE).ok()?;
        let r = Vec3::new(s[0] - self.q.x, s[1] - self.q.y, s[2] - self.q.z);
        Some(r.length_squared())
    }

    /// Projected Newton on `|S - q|^2 / 2` from `start`, keeping only decreases; the
    /// incumbent takes every point it reaches.
    fn newton(&mut self, start: Point2, budget: &mut Budget) -> Result<(), Halt> {
        self.newton_within(start, 0.0, budget)
    }

    /// `at` within the domain: moved by whole periods along an axis the net repeats on, clamped to
    /// the net's ends along the others. A start on another copy clamped to the end it lies past
    /// could be half a turn off the place it names (row `PF6060`).
    fn homed(&self, at: Point2) -> Point2 {
        let (lo, hi) = (self.domain.min(), self.domain.max());
        let home = |axis, t: f64, lo: f64, hi: f64| {
            if t < lo || t > hi {
                self.surface.home(axis, t, Approach::Above).0
            } else {
                t
            }
        };
        self.domain.clamp_point(Point2::new(
            home(ParamAxis::U, at.x, lo.x, hi.x),
            home(ParamAxis::V, at.y, lo.y, hi.y),
        ))
    }

    /// [`Self::newton`], stopped once the distance or the last step's length on the surface is
    /// within `enough` (after so short a step Newton is off by its square).
    ///
    /// Along an axis the net repeats on, its ends are one line inside the wall and hold nothing: a
    /// descent out of one goes on from the other (row `PF6060`).
    fn newton_within(
        &mut self,
        start: Point2,
        enough: f64,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let mut uv = self.homed(start);
        let repeats =
            [ParamAxis::U, ParamAxis::V].map(|a| !self.held && self.surface.period(a).is_some());
        for _ in 0..NEWTON_STEPS {
            self.tick(budget)?;
            let Ok(j) = self.surface.jet::<2>(uv.to_array(), ABOVE) else {
                return Ok(());
            };
            let v = |i, k| {
                j.get(i, k)
                    .map_or(Vec3::splat(f64::NAN), |a| Vec3::new(a[0], a[1], a[2]))
            };
            let s = v(0, 0);
            let r = s - Vec3::new(self.q.x, self.q.y, self.q.z);
            let f = r.length_squared();
            self.take(f, uv);
            if f <= enough * enough {
                return Ok(());
            }
            let (su, sv) = (v(1, 0), v(0, 1));
            let (g0, g1) = (su.dot(r), sv.dot(r));
            let (ga, gb, gc) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let (ha, hb, hc) = (
                ga + v(2, 0).dot(r),
                gb + v(1, 1).dot(r),
                gc + v(0, 2).dot(r),
            );
            // A parameter at its bound with the descent pointing out is held there (the
            // active set), and the step is the one-dimensional Newton in the other.
            let (lo, hi) = (self.domain.min(), self.domain.max());
            let held =
                |t: f64, g: f64, lo: f64, hi: f64| (t <= lo && g > 0.0) || (t >= hi && g < 0.0);
            // over the line one copy meets the next at: the same point read at the other end, where
            // the same descent points in. A foot on the line itself, no farther over it than the
            // search is out by, stays at the end it was reached from: which way its slope points is
            // rounding
            let q = Vec3::new(self.q.x, self.q.y, self.q.z);
            let near = GAP_REL * (s.length() + q.length());
            let over = |repeats: bool, t: f64, g: f64, along: Vec3, lo: f64, hi: f64| {
                if !repeats || !held(t, g, lo, hi) || g.abs() <= along.length() * near {
                    t
                } else if t <= lo {
                    hi
                } else {
                    lo
                }
            };
            uv = Point2::new(
                over(repeats[0], uv.x, g0, su, lo.x, hi.x),
                over(repeats[1], uv.y, g1, sv, lo.y, hi.y),
            );
            let one = |h: f64, g2: f64, g: f64| {
                if h > 0.0 {
                    Some(-g / h)
                } else {
                    (g2 > 0.0).then(|| -g / g2)
                }
            };
            let along_v = one(hc, gc, g1).map(|s| Point2::new(0.0, s));
            let along_u = one(ha, ga, g0).map(|s| Point2::new(s, 0.0));
            // Where the full step finds no decrease (a crease at a knot, where the one-sided
            // partials do not see across), the steps that hold one parameter.
            let steps = match (held(uv.x, g0, lo.x, hi.x), held(uv.y, g1, lo.y, hi.y)) {
                (true, true) => [None, None, None],
                (true, false) => [along_v, None, None],
                (false, true) => [along_u, None, None],
                (false, false) => {
                    let solve = |a: f64, b: f64, c: f64| {
                        let det = a * c - b * b;
                        (a > 0.0 && det > 1e-14 * a * c).then(|| {
                            Point2::new(-(c * g0 - b * g1) / det, -(a * g1 - b * g0) / det)
                        })
                    };
                    let full = solve(ha, hb, hc).or_else(|| solve(ga, gb, gc)).or_else(|| {
                        let s = ga + gc;
                        (s > 0.0).then(|| Point2::new(-g0 / s, -g1 / s))
                    });
                    [full, along_v, along_u]
                }
            };
            let mut moved = None;
            for step in steps.into_iter().flatten() {
                if !(step.x.is_finite() && step.y.is_finite()) {
                    continue;
                }
                moved = self.line_search(uv, step, f, budget)?;
                if moved.is_some() {
                    break;
                }
            }
            let Some((next, fn_)) = moved else {
                return Ok(());
            };
            self.take(fn_, next);
            let size = 1.0 + uv.x.abs().max(uv.y.abs());
            let small =
                (next.x - uv.x).abs().max((next.y - uv.y).abs()) <= 4.0 * f64::EPSILON * size;
            let by = su * (next.x - uv.x) + sv * (next.y - uv.y);
            uv = next;
            // a step cut short at the end of a copy tells nothing of the foot
            let cut = (repeats[0] && (uv.x <= lo.x || uv.x >= hi.x))
                || (repeats[1] && (uv.y <= lo.y || uv.y >= hi.y));
            if !cut && (small || (enough > 0.0 && by.length() <= enough)) {
                return Ok(());
            }
        }
        Ok(())
    }

    /// The first of `uv + step`, `uv + step / 2`, ... (clamped to the domain, at most
    /// [`HALVINGS`] halvings) whose squared distance is below `f`, and that distance.
    fn line_search(
        &mut self,
        uv: Point2,
        step: Point2,
        f: f64,
        budget: &mut Budget,
    ) -> Result<Option<(Point2, f64)>, Halt> {
        let mut t = 1.0;
        for _ in 0..HALVINGS {
            let next = self
                .domain
                .clamp_point(Point2::new(uv.x + t * step.x, uv.y + t * step.y));
            if next == uv {
                return Ok(None);
            }
            self.tick(budget)?;
            if let Some(fn_) = self.eval_sq(next).filter(|&x| x < f) {
                return Ok(Some((next, fn_)));
            }
            t *= 0.5;
        }
        Ok(None)
    }

    /// Refines one patch best first until no piece of it may beat the incumbent by `eps`.
    fn refine(&mut self, piece: Piece, budget: &mut Budget) -> Result<(), Halt> {
        let mut heap = BinaryHeap::new();
        heap.push(Queued { seq: 0, piece });
        while let Some(Queued { piece, .. }) = heap.pop() {
            if !self.open(piece.lb_sq) {
                break; // the least bound left: every other is no lower
            }
            self.tick(budget)?;
            for (sq, uv) in piece.corners() {
                if sq < self.best_sq {
                    let gain = self.best_sq.sqrt() - sq.sqrt();
                    self.take(sq, uv);
                    if gain > self.eps && self.best_sq >= self.enough_sq {
                        self.newton(uv, budget)?;
                    }
                }
            }
            if !self.open(piece.lb_sq) {
                continue;
            }
            // Within `eps` and twice its rounding of the incumbent: no halving would close
            // it, so it is closed here and widens the certified gap.
            let short = self.short(piece.lb_sq);
            let rounding = piece.rounding();
            if rounding.is_finite() && short <= self.eps + 2.0 * rounding {
                self.slack = self.slack.max(short);
                continue;
            }
            if piece.collapses() {
                self.between_sq = self.between_sq.min(piece.lb_sq);
            }
            for child in piece.split_below(Some(self.target_sq()))? {
                if self.open(child.lb_sq) {
                    self.seq += 1;
                    heap.push(Queued {
                        seq: self.seq,
                        piece: child,
                    });
                }
            }
        }
        Ok(())
    }
}

#[path = "nurbs_invert_seed.rs"]
mod seed;

#[cfg(test)]
#[path = "nurbs_invert_tests.rs"]
mod tests;
