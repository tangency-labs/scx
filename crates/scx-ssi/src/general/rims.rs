// Written for solidcorex. Apache-2.0.
//! Where a side of one NURBS patch lies along the other patch, or meets it at points (row
//! PF693): the pin's boundary-curve step, `find_boundary_start_points_under` with
//! `add_boundary_curve` and `compute_curve_type`.
//!
//! The pin's order is kept: the first surface's sides, then the second's, each at min u,
//! min v, max u and max v; a stretch whose middle lies on one already found is not taken
//! again, so a side two patches share is one [`Stretch`], which names both sides.
//!
//! # What makes a stretch
//!
//! [`intersect_curve_ranged`](scx_surface::intersect_curve_ranged) gives the ranges of a side
//! that lie on the other patch, from a proof or from stations along the side: the answer built
//! on them is sampled either way. One is a [`Stretch`] when all of these hold:
//!
//! - it is longer than 1/100 of the side ([`is_long`]), or a part of such a range the other patch's
//!   seam cuts; a shorter one is a point, at the end nearer the other patch unless the start is on
//!   that patch's own side;
//! - its middle is on no stretch found before;
//! - it has a pcurve on each patch whose image is within the tolerance of it, at every
//!   parameter. That distance is computed ([`pcurve_edge_gap`]), never assumed. The other patch's
//!   is held to the approximation tolerance, else, where the caller asks sides to the whole of
//!   it ([`SideReach::Whole`], row PF7452), to the tolerance; a range that has
//!   none within the first, along which the two read as one wall with a film between, is only
//!   proposed ([`Rims::films`]).
//!
//! The pin also drops a range whose ends' distances from the other patch differ by more than
//! a factor of 100 (`find_boundary_start_points_under`'s `size_ratio`), reading a side that
//! leaves the patch at a slant as no stretch. Here the pcurves' gap proves the whole range,
//! ends included, within the tolerance: it lies on the patch however uneven its ends are, so
//! the ratio is not read (docs/12 `solidcore-ratio-drops-proven-stretch`, row PF3006).
//!
//! A range the side goes through the other patch in, leaving the tolerance on opposite sides of
//! it, is no stretch but the point where it does ([`Work::passed_through`]).
//!
//! A side the other patch passes at a small angle may lie within the tolerance of it all along while
//! the two surfaces cross far from it: the gap between them, over the sine of that angle. Where that is
//! past the tolerance at an end, the side is no stretch: the crossing is a curve of its own, found from
//! where it meets the patches' sides (row PF7890, [`Work::beside_patch`]).
//!
//! An end that is no corner of its side is where the side crosses the other patch's side
//! ([`Curve::meetings`]), not where it has gone past that by the tolerance.
//!
//! Its [`Kind`] is read at its middle, or at the first of the pin's other fractions where both
//! surfaces have normals and curvatures; a stretch read tangent whose normals part at a later
//! fraction is crossing (row PF3986, [`kind`]).
//!
//! The tolerance is the pair's coincidence (the resolution's zone, or an operand's recorded
//! accuracy where that is wider): a side within it of the other patch is on it. The pin's
//! is its trace's approximation tolerance, which is wider, so a side the pin takes may have
//! no stretch here.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, CurveError, Line2, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, MarkSampled, Proofs, Site};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Collapse, NurbsSurface, ParamAxis};
use scx_surface::{
    Aim, Contact, CurveSurfaceHit, GapError, PcurveAim, PcurveFit, PcurveFitError, Short, Surface,
    SurfaceError, fit_pcurve, intersect_curve_ranged_under, pcurve_edge_gap, point_curve_gap,
};

use super::SideReach;
use super::loops::Side;
use super::march::Rule;
use super::net::up;
use super::rim_point::runs_across;
use crate::error::SsiError;

mod rise;
pub(super) use rise::{in_contact, in_one_contact, is_an_end};

/// The sides in the pin's order.
const SIDES: [Side; 4] = [Side::ULow, Side::VLow, Side::UHigh, Side::VHigh];

/// The part of the tolerance a stretch's ends leave for its image on the other patch
/// ([`Work::with_room`]): a choice of method. More of it ends the stretch sooner and leaves more of
/// the section to be traced; less leaves the fit less to work with.
const ROOM: f64 = 1.0 / 32.0;

/// The halvings that place such an end: a thousandth of the range, as no more is asked of it than
/// to stand within the room.
const ROOM_CUTS: u32 = 10;

/// Where along a stretch its kind is read, in order, until both surfaces answer (the pin's
/// `CURVE_TYPE_FRACTIONS`).
const KIND_AT: [f64; 15] = [
    0.5, 0.25, 0.75, 0.375, 0.625, 0.125, 0.875, 0.4375, 0.5625, 0.3125, 0.6875, 0.1875, 0.8125,
    0.0625, 0.9375,
];

/// The pin's limit on normals, curvatures and principal directions that agree.
const SAME: f64 = 1e-4;

/// The most times a short range's point is moved nearer the other patch.
const REFINE: usize = 16;

/// The most pieces a pcurve is halved into to show it holds clipped into the patch's extent
/// ([`Work::holds_clipped`]; a choice of the search).
const CLIPPED: usize = 256;

/// The width a pcurve's gap is read to, in tolerances.
const WIDTH: f64 = 1e-3;

/// How far a side stands beside the other patch along a range ([`Work::beside_patch`]).
#[derive(Clone, Copy, Debug)]
struct Beside {
    /// The least of its distances from the patch.
    least: f64,
    /// The farther of its ends' distances from where the two surfaces cross there, by the angle
    /// between them; zero where they are parallel at both.
    away: f64,
}

/// How the two surfaces stand to each other along a stretch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    /// The normals differ.
    Crossing,
    /// The normals are parallel and the curvatures differ.
    Tangent,
    /// The normals are parallel and the curvatures agree: the surfaces may run on together
    /// beside the stretch.
    Coincident,
}

/// An end of a [`Stretch`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct StretchEnd {
    /// The point, on the stretch's curve.
    pub(super) point: Point3,
    /// Its parameters on the two surfaces, in the caller's order: the pcurves' ends.
    pub(super) uv: [Point2; 2],
    /// Whether the side itself ends here. Otherwise the side goes on and leaves the other
    /// patch.
    pub(super) corner: bool,
}

/// A range of one patch's side that lies along the other patch.
#[derive(Clone, Debug)]
pub(super) struct Stretch {
    /// Which surface's side it is (0 or 1), and which side.
    pub(super) on: (usize, Side),
    /// The range of the side's running parameter, which is the parameter of `curve` and of
    /// both `pcurves`.
    pub(super) over: Extent1d,
    /// The other surface's side it also runs along whole, if any, with that side's range.
    #[cfg_attr(not(test), expect(dead_code, reason = "read by the tests"))]
    pub(super) twin: Option<(Side, Extent1d)>,
    /// The side's curve over the range.
    pub(super) curve: Curve,
    /// The pcurves, in the caller's order of the surfaces.
    pub(super) pcurves: [Curve2; 2],
    /// The largest distance, at one parameter, between `curve` and each pcurve's image on its
    /// surface: computed, an upper bound.
    pub(super) reach: [Length; 2],
    /// The start and the end, by the parameter.
    pub(super) ends: [StretchEnd; 2],
    /// How the surfaces stand to each other along it.
    pub(super) kind: Kind,
}

/// A point where a patch's side meets the other patch, on no [`Stretch`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct RimPoint {
    /// Which surface's side it is (0 or 1), and which side.
    pub(super) on: (usize, Side),
    /// The side's running parameter.
    pub(super) t: f64,
    /// The point, on the side.
    pub(super) point: Point3,
    /// Its parameters on the two surfaces, in the caller's order.
    pub(super) uv: [Point2; 2],
    /// The distance from `point` to the other surface.
    pub(super) gap: Length,
    /// Whether the two are compatible with a meeting at the point to rounding ([`rise::meets`], a
    /// numerical check). Otherwise the search only came within the tolerance.
    pub(super) meets: bool,
    /// Whether the side crosses the other patch or touches it.
    pub(super) contact: Contact,
    /// Whether the point is on a side of the other patch too.
    pub(super) on_both: bool,
}

/// What the sides of two patches have in common with the patches ([`rims`]).
#[derive(Clone, Debug, Default)]
pub(super) struct Rims {
    /// The stretches, in the order found (module docs).
    pub(super) stretches: Vec<Stretch>,
    /// The ranges whose side the other patch stands off by a film: past the pcurve's bar, within
    /// the tolerance, read coincident at the middle (row PF4990). No stretch, unless
    /// [`Region::of`](super::region::Region::of) proves the patches one place all along it.
    pub(super) films: Vec<Stretch>,
    /// The points on no stretch, in the order found.
    pub(super) points: Vec<RimPoint>,
    /// The sides something could not be decided on. What was found on them is kept, and more
    /// may be there.
    pub(super) undecided: Vec<(usize, Side)>,
}

/// How many times [`sides_touch`] halves a pair of side pieces before it leaves the pair
/// undecided (a choice of the search: a side's piece is then 1/256 of it).
const TOUCH_SPLITS: u32 = 8;

/// The pieces a side is read in by [`sides_touch`]'s runs: `2^TOUCH_SPLITS`.
const TOUCH_PIECES: usize = 1 << TOUCH_SPLITS;

/// The fewest of a side's [`TOUCH_PIECES`] in a row that hold a range longer than 1/100 of
/// the side ([`is_long`]): such a range, `2.56` pieces long, meets at least three.
const LONG_RUN: usize = 3;

/// Which sides of each patch, in [`SIDES`]' order, are true.
pub(super) type SideSet = [[bool; 4]; 2];

/// Every side of both patches.
pub(super) const ALL_SIDES: SideSet = [[true; 4]; 2];

/// The sides of `s[0]` over `e[0]` and of `s[1]` over `e[1]` that may hold a rim stretch
/// with a touch on it (row PF3007, `rim_curves::rim_stretch`), in pairs, one side of each
/// patch: a range of one side, longer than 1/100 of it ([`is_long`], the pin's stretch),
/// within `tol` of the other's side, on which pieces may hold normals parallel by the pin's
/// limit ([`are_parallel`]), either way round, and pieces may hold normals that are not.
/// Certified the other way: a side left out is in no such pair, and `None` proves the
/// patches hold no such range.
///
/// Each side is read as a strip `EFF_ZERO_SQRT` of its extent's largest dimension wide, the
/// reach within which a point is on the extent's boundary. A pair of strip pieces whose
/// boxes ([`Surface::box_over`]) are within `tol` meets; its normal cones
/// ([`Surface::normal_cone_over`]) prove it a crossing (normals apart), parallel (within the
/// limit), or neither, and then it is halved along the side, [`TOUCH_SPLITS`] times at most,
/// past which it is taken as both (but at a singular corner, [`toward_corners`]). The
/// pieces of each side that meet the other side are marked in [`TOUCH_PIECES`]; a meeting
/// pair counts only where its piece lies in a row of [`LONG_RUN`] marked pieces of its side
/// (or the other's piece of the other side): a side that meets the other only at points (two
/// rims crossing, a shared corner) holds no stretch. A side that is a point (a pole,
/// [`is_point`]) holds none either ([`rims`] reads none on it), so its pieces count no run of
/// their own: a pole on the other patch's side meets that side in a run of its own length.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn sides_touch(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SideSet>, SsiError> {
    let strips = |e: &Extent2d| {
        let w = EFF_ZERO_SQRT * e.max_dimension();
        let (u, v) = (e.x_interval(), e.y_interval());
        let (u0, u1, v0, v1) = (u.min(), u.max(), v.min(), v.max());
        SIDES.map(|side| match side {
            Side::ULow => Extent2d::from_bounds(u0, v0, (u0 + w).min(u1), v1),
            Side::UHigh => Extent2d::from_bounds((u1 - w).max(u0), v0, u1, v1),
            Side::VLow => Extent2d::from_bounds(u0, v0, u1, (v0 + w).min(v1)),
            Side::VHigh => Extent2d::from_bounds(u0, (v1 - w).max(v0), u1, v1),
        })
    };
    let ([a, b], [ae, be]) = (s, e);
    // The largest angle between parallel normals by the pin's limit: `|cos| > 1 - SAME`.
    let parallel = parallel_limit();
    // A side that is a point holds no stretch ([`rims`] reads none on it): its pieces mark
    // no run of their own.
    let points = [point_sides(a, ae), point_sides(b, be)];
    // The sides of each patch, in [`SIDES`]' order, in a pair of sides that may hold one.
    let mut found = [[false; 4]; 2];
    for (i, (x0, xp)) in strips(ae).into_iter().zip(points[0]).enumerate() {
        let Some(x0) = x0 else { continue };
        for (j, (y0, yp)) in strips(be).into_iter().zip(points[1]).enumerate() {
            let Some(y0) = y0 else { continue };
            // Both sides already to be searched: nothing this pair says changes that.
            let known = found[0].get(i).is_some_and(|&f| f) && found[1].get(j).is_some_and(|&f| f);
            if (xp && yp) || known {
                continue;
            }
            // Which pieces of each side meet the other side, and each meeting pair's pieces
            // with what its normals may be: (parallel, crossing).
            let mut marks = [[false; TOUCH_PIECES]; 2];
            let mut meets: Vec<Meet> = Vec::new();
            // Each piece's pieces of its side ([`TOUCH_PIECES`], `[first, past the last]`),
            // kept exactly as the strips are halved along their sides.
            let along = [along_x(&x0), along_x(&y0)];
            let whole = [0, TOUCH_PIECES];
            let mut stack: Vec<(Extent2d, Extent2d, u32, Pieces)> =
                vec![(x0, y0, 0, [whole, whole])];
            while let Some((x, y, depth, at)) = stack.pop() {
                stop.check()?;
                budget.charge(1)?;
                if let (Some(p), Some(q)) = (a.box_over(x), b.box_over(y))
                    && p.are_disjoint(&q, tol)
                {
                    continue;
                }
                let cones = [a.normal_cone_over(x), b.normal_cone_over(y)];
                let decided = cones[0].zip(cones[1]).and_then(|((n, h), (m, k))| {
                    // The axes' angle, either way round, against the cones' half angles and
                    // the limit, with the rounding of the angle's reading.
                    let apart = fmath::atan2(n.cross(m).length(), n.dot(m).abs());
                    let round = gamma(8);
                    if apart > (h + k + parallel) * (1.0 + round) {
                        Some(false)
                    } else if (apart + h + k) * (1.0 + round) < parallel * (1.0 - round) {
                        Some(true)
                    } else {
                        None
                    }
                });
                let may = match decided {
                    Some(p) => (p, !p),
                    None if depth >= TOUCH_SPLITS => {
                        match toward_corners(
                            [a, b],
                            [ae, be],
                            [x, y],
                            along,
                            cones.map(|c| c.is_none()),
                            tol,
                        ) {
                            AtCorner::Split([xs, ys]) => {
                                // Within one piece of each side: the pieces stay.
                                for &p in &xs {
                                    for &q in &ys {
                                        stack.push((p, q, depth + 1, at));
                                    }
                                }
                                continue;
                            }
                            // A touch confined to a piece shorter than a stretch: no touch
                            // on a stretch here. A neighbouring piece that may hold parallel
                            // normals counts on its own, so the corner's touch is set aside
                            // only where every neighbour is decided no touch.
                            AtCorner::Confined => (false, true),
                            AtCorner::Undecided => (true, true),
                        }
                    }
                    None => {
                        let [xa, ya] = at;
                        for (p, pa) in halves_along(x, along[0]).into_iter().zip(split(xa)) {
                            for (q, qa) in halves_along(y, along[1]).into_iter().zip(split(ya)) {
                                stack.push((p, q, depth + 1, [pa, qa]));
                            }
                        }
                        continue;
                    }
                };
                for (m, [lo, hi]) in marks.iter_mut().zip(at) {
                    m.iter_mut().take(hi).skip(lo).for_each(|k| *k = true);
                }
                meets.push((at, may));
            }
            let long = |m: &[bool; TOUCH_PIECES], [lo, hi]: [usize; 2]| {
                let before = m.iter().take(lo).rev().take_while(|&&k| k).count();
                let after = m.iter().skip(hi).take_while(|&&k| k).count();
                before + (hi - lo) + after >= LONG_RUN
            };
            let (mut parallel_at, mut crossing) = (false, false);
            for &([pa, pb], (p, c)) in &meets {
                if (!xp && long(&marks[0], pa)) || (!yp && long(&marks[1], pb)) {
                    parallel_at |= p;
                    crossing |= c;
                }
            }
            if parallel_at
                && crossing
                && let [fa, fb] = &mut found
                && let (Some(x), Some(y)) = (fa.get_mut(i), fb.get_mut(j))
            {
                *x = true;
                *y = true;
            }
        }
    }
    Ok(found.iter().flatten().any(|&f| f).then_some(found))
}

/// A pair of side pieces' pieces of their sides ([`TOUCH_PIECES`]), each `[first, past the
/// last]`.
type Pieces = [[usize; 2]; 2];

/// A meeting pair of side pieces: each one's pieces, and whether its normals may be parallel
/// and may cross.
type Meet = (Pieces, (bool, bool));

/// Whether `strip` (a side's) runs along `u`: its longer dimension.
fn along_x(strip: &Extent2d) -> bool {
    let (lo, hi) = (strip.min(), strip.max());
    hi.x - lo.x >= hi.y - lo.y
}

/// The pieces `[first, past the last]` halved, as [`halves_along`] halves their extent; one
/// piece stays whole in both halves.
const fn split([lo, hi]: [usize; 2]) -> [[usize; 2]; 2] {
    if hi - lo < 2 {
        [[lo, hi], [lo, hi]]
    } else {
        let mid = lo + (hi - lo) / 2;
        [[lo, mid], [mid, hi]]
    }
}

/// `r` halved along `u` where `along_u`, else along `v` (a side's strip, along the side),
/// the lower half first.
fn halves_along(r: Extent2d, along_u: bool) -> [Extent2d; 2] {
    let (lo, hi) = (r.min(), r.max());
    let mid = r.mid();
    let split = if along_u {
        [
            Extent2d::from_bounds(lo.x, lo.y, mid.x, hi.y),
            Extent2d::from_bounds(mid.x, lo.y, hi.x, hi.y),
        ]
    } else {
        [
            Extent2d::from_bounds(lo.x, lo.y, hi.x, mid.y),
            Extent2d::from_bounds(lo.x, mid.y, hi.x, hi.y),
        ]
    };
    split.map(|h| h.unwrap_or(r))
}

/// What [`toward_corners`] makes of a pair of side pieces past [`sides_touch`]'s halvings.
enum AtCorner {
    /// The pieces to work on next: a piece at or near a singular corner split, the other
    /// kept whole.
    Split([Vec<Extent2d>; 2]),
    /// A piece holds a singular corner within the coincidence of the other piece: a touch
    /// here is confined to that piece, shorter than [`is_long`]'s length.
    Confined,
    /// Neither: the pair may hold anything.
    Undecided,
}

/// How close to a singular corner, in its own lengths along the side, an undecided piece is
/// halved past [`TOUCH_SPLITS`] ([`toward_corners`]): a piece that ends within this many of
/// its lengths of the corner is halved, so the pieces stop at a quarter of their distance
/// from it (a choice of the search, as [`TOUCH_SPLITS`] is). The normal turns across a piece
/// about as much as the piece's length over that distance where it vanishes at the corner.
const NEAR_CORNER: f64 = 4.0;

/// Past [`sides_touch`]'s halvings, a pair of side pieces `p` (of `s[0]` over `e[0]` and
/// `s[1]` over `e[1]`, each side running along `u` where `along_u`) still undecided, where
/// `coneless` marks each piece that has no normal cone (row PF3007, the 12-12 singular-corner
/// and weld-corner rulings). A singular corner is a corner of a piece's extent on its side
/// whose normal may vanish ([`Surface::normal_over`] of the corner holds zero).
///
/// - A piece that holds its singular corner is decided by the corner's own certified box
///   ([`Surface::box_over`]) against the other piece's: apart by more than `tol`, it is
///   split, the corner's half apart from the other piece once it is small enough; within,
///   a touch of the pair is confined to this piece (`Confined`), one of [`TOUCH_PIECES`] or
///   less, shorter than the pin's stretch ([`is_long`]), so it holds no stretch there; where
///   every neighbouring piece is decided no touch, the pair holds none.
/// - A piece that ends within [`NEAR_CORNER`] of its lengths of its singular corner is
///   split: near the corner the normal turns fast, and its cone shrinks only as the piece
///   does against its distance from the corner.
/// - Otherwise a piece with a cone is kept whole, and a piece without one leaves the pair
///   `Undecided`, as does a pair nothing splits or a piece that no longer halves in
///   floating point.
fn toward_corners(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    p: [Extent2d; 2],
    along_u: [bool; 2],
    coneless: [bool; 2],
    tol: f64,
) -> AtCorner {
    /// One piece: split, its corner within the coincidence, kept whole, or undecided.
    enum Piece {
        Split(Vec<Extent2d>),
        Corner,
        Whole,
        Undecided,
    }
    let piece = |k: usize, other: Option<Extent3d>| {
        let (Some(s), Some(e), Some(&x), Some(&along_u), Some(&coneless)) = (
            s.get(k),
            e.get(k),
            p.get(k),
            along_u.get(k),
            coneless.get(k),
        ) else {
            return Piece::Undecided;
        };
        let otherwise = if coneless {
            Piece::Undecided
        } else {
            Piece::Whole
        };
        // The piece's range along its side, and each end of the extent on that side.
        let (lo, hi) = (e.min(), e.max());
        let (xl, xh) = (x.min(), x.max());
        let (run, ends, across) = if along_u {
            ((xl.x, xh.x), (lo.x, hi.x), (xl.y + xh.y) * 0.5)
        } else {
            ((xl.y, xh.y), (lo.y, hi.y), (xl.x + xh.x) * 0.5)
        };
        // The side the piece lies on: the extent's own coordinate nearest the piece.
        let held = |a: f64, b: f64| {
            if (across - a).abs() <= (across - b).abs() {
                a
            } else {
                b
            }
        };
        let on = if along_u {
            held(lo.y, hi.y)
        } else {
            held(lo.x, hi.x)
        };
        let singular = [ends.0, ends.1].into_iter().find_map(|t| {
            let (u, v) = if along_u { (t, on) } else { (on, t) };
            let c = Extent2d::from_bounds(u, v, u, v)?;
            s.normal_over(c)
                .is_some_and(|n| {
                    [n.x, n.y, n.z]
                        .into_iter()
                        .all(|c| c.lo <= 0.0 && c.hi >= 0.0)
                })
                .then_some((t, c))
        });
        let Some((t, corner)) = singular else {
            return otherwise;
        };
        let len = run.1 - run.0;
        let holds = run.0 <= t && t <= run.1;
        if holds {
            // The corner's distance to the other piece, against the coincidence.
            let (Some(at), Some(other)) = (s.box_over(corner), other) else {
                return otherwise;
            };
            if !at.are_disjoint(&other, tol) {
                return Piece::Corner;
            }
        } else {
            let far = (run.0 - t).abs().min((run.1 - t).abs());
            if far >= NEAR_CORNER * len {
                return otherwise;
            }
        }
        let split = halves_along(x, along_u);
        if split.contains(&x) {
            otherwise
        } else {
            Piece::Split(split.to_vec())
        }
    };
    let [sa, sb] = s;
    let [pa, pb] = p;
    let xs = piece(0, sb.box_over(pb));
    let ys = piece(1, sa.box_over(pa));
    match (xs, ys) {
        // A touch is confined to the corner's piece whatever the other piece holds.
        (Piece::Corner, _) | (_, Piece::Corner) => AtCorner::Confined,
        (Piece::Split(xs), Piece::Split(ys)) => AtCorner::Split([xs, ys]),
        (Piece::Split(xs), Piece::Whole) => AtCorner::Split([xs, vec![pb]]),
        (Piece::Whole, Piece::Split(ys)) => AtCorner::Split([vec![pa], ys]),
        _ => AtCorner::Undecided,
    }
}

/// Whether a side whose control points' box is `hull` is a point (a pole): [`rims`] reads
/// no stretch and no point on such a side. The box is point-sized to `EFF_ZERO` scaled by
/// its distance from the origin, as the pin's `is_ncrv_degenerate` reads it (a box's
/// largest coordinate alone would miss every pole away from the origin).
fn is_point(hull: &Extent3d) -> bool {
    hull.is_point_sized(EFF_ZERO * (1.0 + hull.max_dimension()))
}

/// Which of the sides of `s` over `e`, in [`SIDES`]' order, are points ([`is_point`], as
/// [`rims`] reads them); none of a surface that is not NURBS.
fn point_sides(s: &Surface, e: &Extent2d) -> [bool; 4] {
    let Surface::Nurbs(n) = s else {
        return [false; 4];
    };
    let patch = Patch { s, n, e: *e };
    SIDES.map(|side| {
        patch
            .side_line(side)
            .is_some_and(|(_, hull)| is_point(&hull))
    })
}

/// The sides of `s[0]` over `e[0]` and of `s[1]` over `e[1]`, each against the other patch
/// (module docs). `None` unless both surfaces are NURBS. `rule` gives the mode the sides'
/// meetings are asked under ([`Curve::meetings_under`]): under [`Proofs::Sample`] a side that
/// runs along a rim is read at the pin's samples (row PF4388); and how far off the other patch
/// a side is a stretch on it ([`SideReach`], row PF7452).
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn rims(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    res: Resolution,
    tol: Length,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rims>, SsiError> {
    rims_on(s, e, ALL_SIDES, res, tol, rule, budget, stop)
}

/// [`rims`] on the sides `on` only, in the same order: the stretches and points of those
/// sides (a stretch of one whose middle lies on a stretch of a side left out is kept).
///
/// # Errors
///
/// As [`rims`].
#[allow(
    clippy::too_many_arguments,
    reason = "rims' inputs and the sides asked"
)]
pub(super) fn rims_on(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    on: SideSet,
    res: Resolution,
    tol: Length,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rims>, SsiError> {
    let [Surface::Nurbs(a), Surface::Nurbs(b)] = s else {
        return Ok(None);
    };
    // The pcurves are held to the approximation tolerance, widened by what the operands'
    // accuracy adds to the coincidence past the resolution.
    let tol = tol.mm().max(res.zone().mm());
    let mut w = Work {
        tol,
        approx: up(res.approx().mm() + (tol - res.zone().mm())),
        res,
        proofs: rule.proofs(),
        sides: rule.sides(),
        budget,
        stop,
        out: Rims::default(),
        beside: Vec::new(),
        met: Vec::new(),
        runs: Vec::new(),
    };
    let patches = [
        Patch {
            s: s[0],
            n: a,
            e: *e[0],
        },
        Patch {
            s: s[1],
            n: b,
            e: *e[1],
        },
    ];
    let [pa, pb] = &patches;
    for ((k, this, other), on) in [(0, pa, pb), (1, pb, pa)].into_iter().zip(on) {
        for (side, _) in SIDES.into_iter().zip(on).filter(|&(_, on)| on) {
            match w.side(k, side, this, other) {
                Ok(true) => {}
                Ok(false) | Err(Cut::Undecided) => w.out.undecided.push((k, side)),
                Err(Cut::End(e)) => return Err(e),
            }
        }
    }
    let Work {
        mut out,
        tol,
        budget,
        stop,
        beside,
        ..
    } = w;
    // A stretch found after a point may run over it.
    let mut kept = Vec::with_capacity(out.points.len());
    for p in out.points {
        match on_stretch(p.point, &out.stretches, tol, budget, stop) {
            Ok(true) => {}
            Ok(false) | Err(Cut::Undecided) => kept.push(p),
            Err(Cut::End(e)) => return Err(e),
        }
    }
    kept.extend(beside);
    out.points = kept;
    Ok(Some(out))
}

/// Why a step gave nothing.
pub(super) enum Cut {
    /// Nothing proved or measured says which.
    Undecided,
    /// The budget or the stop.
    End(SsiError),
}

/// A side's search refused ([`Work::search`]), with the site whose sampled arm refused.
#[derive(Debug)]
struct Met {
    error: SurfaceError,
    sampled: Option<Site>,
}

impl From<SurfaceError> for Met {
    fn from(error: SurfaceError) -> Self {
        Self {
            error,
            sampled: None,
        }
    }
}

impl MarkSampled for Met {
    fn sampled(site: Site, inner: Self) -> Self {
        Self {
            error: inner.error,
            sampled: Some(site),
        }
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        match self.sampled {
            Some(site) => Ok((
                site,
                Self {
                    error: self.error,
                    sampled: None,
                },
            )),
            None => Err(self),
        }
    }
}

/// The sampled arm of `DecisionSite::RimSidesSeeded` (row PF4388).
mod sampled {
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Proofs, Unproved};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::units::Resolution;
    use scx_surface::{CurveSurfaceHit, Surface, intersect_curve_ranged_seeded_under};

    use super::Met;

    /// The sampled arm of `DecisionSite::RimSidesSeeded` beside the certified search of a
    /// side ([`super::Work::search`]): the side met as the pin's
    /// `find_boundary_start_points_under` meets an iso boundary curve, by
    /// `Surface::global_curve_intersect` (`surface_global_curve_intersect`): the coincidence
    /// check's middle foot and the meetings by seeds and Newton
    /// ([`intersect_curve_ranged_seeded_under`]), a curve lying on the surface broken into its
    /// stretches by meetings asked under `proofs`.
    #[allow(clippy::type_complexity)]
    pub(super) fn sides_seeded(
        licence: &Licence<'_>,
        proofs: Proofs,
        (c, ce, s, se): (&Curve, &Extent1d, &Surface, &Extent2d),
        res: Resolution,
        run: &mut (&mut Budget, &Stop),
    ) -> Result<Unproved<(Vec<CurveSurfaceHit>, bool)>, Met> {
        intersect_curve_ranged_seeded_under(licence, proofs, c, ce, s, se, res, run.0, run.1)
            .map_err(Met::from)
    }
}

impl From<SurfaceError> for Cut {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::End(x.into()),
            SurfaceError::Stopped => Self::End(SsiError::Stopped),
            _ => Self::Undecided,
        }
    }
}

impl From<CurveError> for Cut {
    fn from(e: CurveError) -> Self {
        match e {
            CurveError::Exhausted(x) => Self::End(x.into()),
            CurveError::Stopped => Self::End(SsiError::Stopped),
            _ => Self::Undecided,
        }
    }
}

impl From<GapError> for Cut {
    fn from(e: GapError) -> Self {
        match e {
            GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            } => Self::End(x.into()),
            GapError::Undecided {
                why: Short::Stopped,
                ..
            } => Self::End(SsiError::Stopped),
            _ => Self::Undecided,
        }
    }
}

/// One of the two patches.
struct Patch<'s> {
    s: &'s Surface,
    n: &'s NurbsSurface<3>,
    e: Extent2d,
}

impl Patch<'_> {
    /// Side `side`'s iso line over the side's range, with the box of its control points
    /// (which holds the line); `None` where either cannot be had.
    fn side_line(&self, side: Side) -> Option<(NurbsCurve<3>, Extent3d)> {
        let (axis, at, ivl) = self.held(side);
        let line = self.n.iso(axis, at).ok()?.trimmed(ivl).ok()?;
        let hull = Extent3d::hull(line.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)))?;
        Some((line, hull))
    }

    /// The parameter a side holds, its value there, and the range of the other one.
    const fn held(&self, side: Side) -> (ParamAxis, f64, Extent1d) {
        let e = &self.e;
        match side {
            Side::ULow => (ParamAxis::U, e.x_min(), e.y_interval()),
            Side::UHigh => (ParamAxis::U, e.x_max(), e.y_interval()),
            Side::VLow => (ParamAxis::V, e.y_min(), e.x_interval()),
            Side::VHigh => (ParamAxis::V, e.y_max(), e.x_interval()),
        }
    }

    /// An upper bound of how far the surface's point at any parameters in `at` is from its point
    /// there clipped into the patch's extent: along `u` and then `v`, each by the most `at` is past
    /// the extent times the most the partial is over the way. Nought where `at` is in the extent;
    /// `None` where the partials have no enclosure.
    ///
    /// A closed net's parameters are taken into its domain, so a way past the domain's end goes over
    /// the cut, where its two ends are up to [`NurbsSurface::cut_gap`] apart: once for the way and
    /// once for an end on the cut, which is read from either side.
    fn clip_cost(&self, at: Point2<Ivl>) -> Option<f64> {
        let axes = [
            (ParamAxis::U, at.x, self.e.x_interval()),
            (ParamAxis::V, at.y, self.e.y_interval()),
        ];
        if !axes.iter().all(|(_, q, _)| q.is_finite()) {
            return None;
        }
        let less = |a: f64, b: f64| {
            if a > b {
                (Ivl::from(a) - Ivl::from(b)).hi
            } else {
                0.0
            }
        };
        let past = axes.map(|(_, q, e)| less(e.min(), q.lo).max(less(q.hi, e.max())));
        if past == [0.0; 2] {
            return Some(0.0);
        }
        // The box of `at` and of all it is clipped to.
        let [u, v] =
            axes.map(|(_, q, e)| q.hull(Ivl::new(e.clamp_value(q.lo), e.clamp_value(q.hi))));
        let way = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        let jet = self.s.jet1_over(way)?;
        let mut cost = Ivl::from(0.0);
        for (((axis, ..), past), d) in axes.into_iter().zip(past).zip([jet.su, jet.sv]) {
            if past == 0.0 {
                continue;
            }
            if let Some(period) = self.n.period(axis) {
                if past >= period {
                    return None;
                }
                cost = cost + Ivl::from(2.0) * Ivl::from(self.n.cut_gap(axis)?);
            }
            let speed = norm3_upper(d.to_array().map(Ivl::mag));
            cost = cost + Ivl::from(speed) * Ivl::from(past);
        }
        cost.is_finite().then_some(cost.hi)
    }

    /// Whether the surface has one point and one normal at `uv`, to `tol`.
    fn is_regular(&self, uv: Point2, tol: f64) -> bool {
        matches!(self.s.collapse(uv, tol), Ok(Collapse::Neither)) && normal(self.s, uv).is_some()
    }
}

/// `uv` with the held parameter `c` and the running one `t`.
const fn on_side(axis: ParamAxis, c: f64, t: f64) -> Point2 {
    match axis {
        ParamAxis::U => Point2::new(c, t),
        ParamAxis::V => Point2::new(t, c),
    }
}

/// `pair` in the caller's order, where its first is of surface `k`.
pub(super) fn ordered<T>(k: usize, pair: [T; 2]) -> [T; 2] {
    let [this, other] = pair;
    if k == 0 { [this, other] } else { [other, this] }
}

/// The first curve's parameters at the point meetings among `met`.
fn points(met: &[Meeting]) -> Vec<f64> {
    met.iter()
        .filter_map(|m| match m {
            &Meeting::Point { t: [x, _], .. } => Some(x),
            Meeting::Overlap { .. } => None,
        })
        .collect()
}

/// One call's state.
struct Work<'w> {
    tol: f64,
    /// The bar for a stretch's pcurve on each patch.
    approx: f64,
    res: Resolution,
    /// The mode the sides' meetings are asked under ([`rims`]).
    proofs: Proofs,
    /// How far off the other patch a side is a stretch on it.
    sides: SideReach,
    budget: &'w mut Budget,
    stop: &'w Stop,
    out: Rims,
    /// The points [`Work::beside`] finds, kept apart from the filter by stretches.
    beside: Vec<RimPoint>,
    /// What [`Work::side_meetings`] read, by its inputs: each range of a side that
    /// [`Work::clipped`] places asks the same rim against the same side of the other patch.
    met: Vec<(MetKey, Vec<Meeting>)>,
    /// Whether a range of a side is proved along a side of the other patch ([`Self::along`]).
    runs: Vec<(MetKey, [f64; 2], bool)>,
}

/// The inputs of one [`Work::side_meetings`] call, to the bit: the rim (its surface and
/// side, held value and range) and the other patch's side (held value and range).
#[derive(Clone, Copy, PartialEq, Eq)]
struct MetKey {
    rim: (usize, Side),
    at: u64,
    ivl: [u64; 2],
    side: Side,
    c: u64,
    range: [u64; 2],
}

impl MetKey {
    /// The key of `rim` and the other patch's side `side`, at `c` over `ivl`.
    fn of(rim: &Rim, side: Side, c: f64, ivl: Extent1d) -> Self {
        Self {
            rim: rim.on,
            at: rim.at.to_bits(),
            ivl: [rim.ivl.min().to_bits(), rim.ivl.max().to_bits()],
            side,
            c: c.to_bits(),
            range: [ivl.min().to_bits(), ivl.max().to_bits()],
        }
    }
}

/// How a side's point stands to the other patch ([`Work::height`]).
#[derive(Clone, Copy)]
struct Height {
    /// The nearest point of the patch, as trimmed.
    foot: Point2,
    /// The distance to it.
    gap: f64,
    /// The part of that along the patch's normal there, signed. At a foot on the patch's side the
    /// distance may be all across it, and this nought.
    over: f64,
}

impl Height {
    /// How far the point stands past the patch's end: the part of the distance along the patch.
    fn beside(self) -> f64 {
        (self.gap * self.gap - self.over * self.over)
            .max(0.0)
            .sqrt()
    }
}

/// One side of a patch, as a curve.
struct Rim<'r> {
    /// Which surface's, and which side.
    on: (usize, Side),
    this: &'r Patch<'r>,
    other: &'r Patch<'r>,
    axis: ParamAxis,
    /// The held parameter's value.
    at: f64,
    /// The running parameter's range.
    ivl: Extent1d,
    curve: Curve,
}

impl Rim<'_> {
    fn this_uv(&self, t: f64) -> Point2 {
        on_side(self.axis, self.at, t)
    }

    /// Whether this is one of the two sides at a parameter's high end.
    const fn is_high(&self) -> bool {
        matches!(self.on.1, Side::UHigh | Side::VHigh)
    }
}

impl Work<'_> {
    /// Every stretch and point of one side, added to the answer; false where one of them
    /// could not be decided.
    fn side(&mut self, k: usize, side: Side, this: &Patch, other: &Patch) -> Result<bool, Cut> {
        let Some(rim) = self.rim(k, side, this, other)? else {
            return Ok(true);
        };
        let ivl = rim.ivl;
        self.search(&rim, ivl, true)
    }

    /// Side `side` of `this` as a curve against `other`; `None` where it is a point or its box
    /// is away from the other patch's.
    fn rim<'r>(
        &self,
        k: usize,
        side: Side,
        this: &'r Patch<'r>,
        other: &'r Patch<'r>,
    ) -> Result<Option<Rim<'r>>, Cut> {
        let (axis, at, ivl) = this.held(side);
        let (line, hull) = this.side_line(side).ok_or(Cut::Undecided)?;
        if is_point(&hull) {
            return Ok(None);
        }
        let there = other.s.box_over(other.e).ok_or(Cut::Undecided)?;
        if hull.are_disjoint(&there, self.tol) {
            return Ok(None);
        }
        Ok(Some(Rim {
            on: (k, side),
            this,
            other,
            axis,
            at,
            ivl,
            curve: Curve::Nurbs(Arc::new(line)),
        }))
    }

    /// Every stretch and point of `rim` over `over`, added to the answer; false where one of
    /// them could not be decided. A range long enough for a stretch is undecided where
    /// `stretches` is false, unless the side goes through the patch in it ([`Self::passed_through`]).
    fn search(&mut self, rim: &Rim, over: Extent1d, stretches: bool) -> Result<bool, Cut> {
        let ivl = rim.ivl;
        let other = rim.other;
        // A straight side is searched as the line it is, by the same parameter
        // ([`Curve::as_line`]), as the pin hands a line to its line intersector: a line along
        // a straight side of the other patch is then decided from that side's control points
        // before any search (PF1856), where the search, given the same side as a NURBS curve,
        // cut it to pieces near tangency and left it undecided after seconds (row PF3007,
        // pf87's block edge on the loft's top side). The rim keeps its NURBS curve for every
        // other step.
        let line = rim.curve.as_line().map(Curve::Line);
        let curve = line.as_ref().unwrap_or(&rim.curve);
        let res = Resolution::new(Length::from_mm(self.tol)).unwrap_or(self.res);
        let proofs = self.proofs;
        let at = (curve, &over, other.s, &other.e);
        // Decision site `RimSidesSeeded` (row PF4388): under Sample the side is met as the
        // pin's `find_boundary_start_points_under` meets its iso boundary curves, by
        // `Surface::global_curve_intersect`'s seeds and Newton. The rims are asked under
        // Sample only inside the sampled arm of `MarchCert` (`Rule::proofs`), whose answer
        // carries that mark; the seeds' mark adds nothing there, so it is not kept.
        let (hits, _) = proofs
            .fork_decision(
                DecisionSite::RimSidesSeeded,
                &mut (&mut *self.budget, self.stop),
                at,
                |run, (c, ce, s, se)| {
                    intersect_curve_ranged_under(proofs, c, ce, s, se, res, run.0, run.1)
                        .map_err(Met::from)
                },
                |run, licence, at| sampled::sides_seeded(licence, proofs, at, res, run),
            )
            .map_err(|m| Cut::from(m.error))?
            .settle_with(|_| ());
        let mut decided = true;
        for hit in hits {
            let found = match hit {
                CurveSurfaceHit::Point { t, uv, contact, .. } => match contact {
                    Contact::Crossing => Ok((t, uv)),
                    Contact::Tangent => self.settled(rim, t, uv),
                }
                .and_then(|(t, uv)| {
                    let inside = other.e.contains_point(uv, EFF_ZERO);
                    let uv = if inside {
                        uv
                    } else {
                        self.foot(other, rim.curve.point(t))?.0
                    };
                    let (t, uv) = self.passed(rim, (t, uv))?;
                    self.point(rim, t, uv, contact);
                    Ok(())
                }),
                CurveSurfaceHit::Overlap { t } if is_long(&t, &ivl) => {
                    match self.passed_through(rim, t) {
                        Ok(Some((t, uv))) => {
                            self.point(rim, t, uv, Contact::Crossing);
                            Ok(())
                        }
                        Ok(None) if stretches => self.stretch(rim, t),
                        Ok(None) => Err(Cut::Undecided),
                        Err(e) => Err(e),
                    }
                }
                CurveSurfaceHit::Overlap { t } => self.short(rim, t),
            };
            match found {
                Ok(()) => {}
                Err(Cut::Undecided) => decided = false,
                Err(end) => return Err(end),
            }
        }
        Ok(decided)
    }

    /// The nearest point of the patch to `p`, its distance, and its parameters.
    fn foot(&mut self, on: &Patch, p: Point3) -> Result<(Point2, f64), Cut> {
        let f =
            on.s.invert(p, None, Some(&on.e), self.budget, self.stop)?
                .into_foot();
        if on.e.contains_point(f.at, EFF_ZERO) {
            return Ok((f.at, f.distance));
        }
        // The net's nearest point is past the patch's end: the patch's is on a side. On a part
        // of a closed net that starts at the seam, a point at its corner is also at the net's
        // other end.
        let mut best: Option<(Point2, f64)> = None;
        for side in SIDES {
            let (axis, c, ivl) = on.held(side);
            let line = on.n.iso(axis, c).map_err(|_| Cut::Undecided)?;
            let line = line.trimmed(ivl).map_err(|_| Cut::Undecided)?;
            let f = Curve::Nurbs(Arc::new(line))
                .invert_within(p, Some(&ivl), self.budget, self.stop)?
                .into_foot();
            if best.is_none_or(|(_, d)| f.distance < d) {
                best = Some((on_side(axis, c, ivl.clamp_value(f.at)), f.distance));
            }
        }
        best.ok_or(Cut::Undecided)
    }

    /// Adds the side's point at `t`, met at `uv` of the other patch: not at a pole of either,
    /// and not twice.
    fn point(&mut self, rim: &Rim, t: f64, uv: Point2, contact: Contact) {
        let here = rim.this_uv(t);
        if !rim.this.is_regular(here, self.tol) || !rim.other.is_regular(uv, self.tol) {
            return;
        }
        let point = rim.curve.point(t);
        let p = RimPoint {
            on: rim.on,
            t,
            point,
            uv: ordered(rim.on.0, [here, uv]),
            gap: Length::from_mm((point - rim.other.s.point(uv)).length()),
            meets: rise::meets(rim, t, uv),
            contact,
            on_both: rim.other.e.is_point_on_boundary(uv, 100.0 * EFF_ZERO).0,
        };
        let e = ordered(rim.on.0, [rim.this.e, rim.other.e]);
        // Two sides meet at a corner, and a closed patch has one place at two parameters: the
        // same point only where both surfaces' parameters agree.
        let same = |q: &RimPoint| {
            (q.point - point).length() <= self.tol
                && q.uv
                    .iter()
                    .zip(&p.uv)
                    .zip(&e)
                    .all(|((a, b), e)| (*a - *b).length() <= EFF_ZERO_SQRT * e.max_dimension())
        };
        if !self.out.points.iter().any(same) {
            self.out.points.push(p);
        }
    }

    /// A touching point moved to where the side runs along the other patch. The search gives
    /// any point of the range within the tolerance, so one as far off as the tolerance's root
    /// times the radius the two part with, where the side is not yet tangent. Newton on the
    /// side's slope over the other patch, kept as long as it stays within the tolerance.
    fn settled(&mut self, rim: &Rim, t: f64, uv: Point2) -> Result<(f64, Point2), Cut> {
        let (mut t, mut uv) = (t, uv);
        for _ in 0..REFINE {
            let c = rim.curve.jet::<2>(t, Approach::Above);
            let [along, bend] = c.d;
            let sides = [Approach::Above; 2];
            let (Some(n), Some(k)) = (
                normal(rim.other.s, uv),
                rim.other.s.normal_curvature(uv, sides, along),
            ) else {
                break;
            };
            let step = along.dot(n) / (bend.dot(n) - k.along * along.dot(along));
            let next = rim.ivl.clamp_value(t - step);
            if !next.is_finite() || (next - t).abs() <= EFF_ZERO * rim.ivl.length() {
                break;
            }
            let (at, gap) = self.foot(rim.other, rim.curve.point(next))?;
            if gap > self.tol {
                break;
            }
            (t, uv) = (next, at);
        }
        Ok((t, uv))
    }

    /// The place the side goes through the other patch, for a point `(t, uv)` found within the
    /// tolerance that stands off the patch while the side passes it there (row PF7324): a search
    /// stops where the side runs along the patch, and [`Work::settled`] moves a touch there. The
    /// point is kept unless there is a place where
    ///
    /// - the side and the patch, as trimmed, are compatible with a meeting to rounding
    ///   ([`rise::meets`]), and
    /// - the side stays within the tolerance of the patch all the way from the point to it
    ///   ([`Work::stays_within`]), so the two are in one contact. A meeting beyond that is another
    ///   one, which the search finds as its own.
    ///
    /// Where to look is read from signs: going each way, at doubling steps, the side leaves the
    /// tolerance on opposite sides of the patch. That is sampled and only suggests the place. A way
    /// that leaves it past the patch's end is on no side of the patch, whatever its height there, and
    /// the point stays: a net's fitting error there reads as a height that a side only touching the
    /// patch comes down through (`capped_foot_twin` in scx-blend: 1.4e-7 up at the end, through it
    /// 5e-4 along).
    // perf: up to about 40 feet for a point that stands off the patch (one for any other), and about
    // 50 more (a bisection) and a pcurve where the side passes it.
    fn passed(&mut self, rim: &Rim, (t, uv): (f64, Point2)) -> Result<(f64, Point2), Cut> {
        let kept = Ok((t, uv));
        let Some(here) = self.height(rim, t)? else {
            return kept;
        };
        if rise::meets(rim, t, here.foot) {
            return kept;
        }
        let mut ends = [(t, 0.0); 2];
        for (end, way) in ends.iter_mut().zip([-1.0, 1.0]) {
            let mut step = EFF_ZERO_SQRT * rim.ivl.length();
            loop {
                let at = rim.ivl.clamp_value(t + way * step);
                let Some(h) = self.height(rim, at)? else {
                    return kept;
                };
                if h.gap > self.tol {
                    if h.beside() > self.tol {
                        return kept;
                    }
                    *end = (at, h.over);
                    break;
                }
                if at == rim.ivl.min() || at == rim.ivl.max() {
                    return kept;
                }
                step *= 2.0;
            }
        }
        let [(lo, below), (hi, above)] = ends;
        if (below < 0.0) == (above < 0.0) {
            return kept;
        }
        let Some(best) = self.halved(rim, [lo, hi], below, (t, here))? else {
            return kept;
        };
        let (to, at) = best;
        if rise::meets(rim, to, at.foot) && self.stays_within(rim, t, to)? {
            Ok((to, at.foot))
        } else {
            kept
        }
    }

    /// The place nearest the other patch, of `best` and those met halving `[lo, hi]` to where the
    /// side's height changes sign; `below` is its height at `lo`. `None` where the patch has no
    /// normal at one of them.
    fn halved(
        &mut self,
        rim: &Rim,
        [mut lo, mut hi]: [f64; 2],
        below: f64,
        mut best: (f64, Height),
    ) -> Result<Option<(f64, Height)>, Cut> {
        loop {
            let mid = lo.midpoint(hi);
            if mid <= lo || mid >= hi {
                return Ok(Some(best));
            }
            let Some(h) = self.height(rim, mid)? else {
                return Ok(None);
            };
            if h.gap < best.1.gap {
                best = (mid, h);
            }
            if h.over == 0.0 {
                return Ok(Some(best));
            }
            if (h.over < 0.0) == (below < 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
    }

    /// Where the side goes through the other patch, for a range `over` of it that is within the
    /// tolerance only because the two cross at a slight angle, and so no stretch: at both ends the
    /// side leaves the tolerance, not at a corner of its own nor past the patch's end, and on
    /// opposite sides of the patch; between them it meets the patch to rounding; and the surfaces
    /// cross there in a direction off the side's ([`runs_across`]). A curve of the intersection
    /// starts there. Kept as a stretch, the range took the start with it: a point on a stretch is
    /// part of it ([`rims_on`]; rows PF2812, PF7324).
    ///
    /// The surfaces' angle is not held to the limit [`kind`] reads parallel normals at: a crossing
    /// under it is a crossing. Of three meetings in one range one is given.
    // perf: up to two feet for a long range, and a bisection (about 50 feet) where its ends stand on
    // opposite sides; such a range then needs no pcurves.
    fn passed_through(&mut self, rim: &Rim, over: Extent1d) -> Result<Option<(f64, Point2)>, Cut> {
        let ends = [over.min(), over.max()];
        if ends[0] <= rim.ivl.min() || ends[1] >= rim.ivl.max() {
            return Ok(None);
        }
        let (Some(low), Some(high)) = (self.height(rim, ends[0])?, self.height(rim, ends[1])?)
        else {
            return Ok(None);
        };
        let leaves = |h: Height| h.over.abs() > h.beside();
        if !leaves(low) || !leaves(high) || (low.over < 0.0) == (high.over < 0.0) {
            return Ok(None);
        }
        let Some((t, at)) = self.halved(rim, ends, low.over, (ends[0], low))? else {
            return Ok(None);
        };
        let along = rim.curve.jet::<1>(t, Approach::Above).d[0];
        let here = [
            normal(rim.this.s, rim.this_uv(t)),
            normal(rim.other.s, at.foot),
        ];
        let [Some(m), Some(n)] = here else {
            return Ok(None);
        };
        let through = runs_across(along, m.cross(n)) && rise::meets(rim, t, at.foot);
        Ok(through.then_some((t, at.foot)))
    }

    /// Whether the side is shown to stay within the tolerance of the other patch, as trimmed, from
    /// `a` to `b` ([`Work::runs_along`]). Where that is undecided it is not shown.
    fn stays_within(&mut self, rim: &Rim, a: f64, b: f64) -> Result<bool, Cut> {
        let Some(over) = Extent1d::spanning(a, b).filter(|o| o.length() > 0.0) else {
            return Ok(false);
        };
        match self.runs_along(rim, over) {
            Err(Cut::Undecided) => Ok(false),
            shown => shown,
        }
    }

    /// Whether the side is shown within the tolerance of the other patch, as trimmed, at every
    /// parameter of `over`: a pcurve is within it on the patch's surface, and clipped into the
    /// patch's extent it still is ([`Work::holds_clipped`]). The pcurve is no curve of an answer,
    /// which is held to half the tolerance.
    fn runs_along(&mut self, rim: &Rim, over: Extent1d) -> Result<bool, Cut> {
        match self.pcurve_along(rim, over)? {
            Some((pc, gap)) => self.holds_clipped(rim.other, &pc, over, gap),
            None => Ok(false),
        }
    }

    /// The side's pcurve on the other patch's surface over `over`, within the tolerance, and its
    /// distance; `None` where it has none.
    fn pcurve_along(&mut self, rim: &Rim, over: Extent1d) -> Result<Option<(Curve2, Length)>, Cut> {
        let ends = [over.min(), over.mid(), over.max()].map(|t| rim.curve.point(t));
        let [p0, pm, p1] = ends;
        let feet = [
            self.foot(rim.other, p0)?.0,
            self.foot(rim.other, pm)?.0,
            self.foot(rim.other, p1)?.0,
        ];
        let feet = self.unseam(rim, ends, feet);
        let found = self.other_pcurve(rim, over, feet, self.tol)?;
        Ok(found.map(|(pc, gap, _)| (pc, gap)))
    }

    /// Whether a curve within `gap` of `pc`'s image on `on`'s surface over `over` is within the
    /// tolerance of `on` as trimmed. The pcurve's gap is taken on the surface, which goes on past
    /// the patch's extent, and a fitted pcurve may leave the extent between its ends. Each of its
    /// points is clipped into the extent, and the most that moves it on the surface over a piece
    /// of the pcurve ([`Patch::clip_cost`]) is added to the gap. The pcurve is halved until
    /// every piece holds.
    // perf: one box of the pcurve where it lies in the extent; else also one enclosure of the
    // patch's partials for each piece that may leave it.
    fn holds_clipped(
        &mut self,
        on: &Patch,
        pc: &Curve2,
        over: Extent1d,
        gap: Length,
    ) -> Result<bool, Cut> {
        let tol = self.tol;
        let holds = |at: Point2<Ivl>| match on.clip_cost(at) {
            // Nothing is clipped, and no sum is rounded.
            Some(0.0) => is_near(gap.mm(), tol),
            Some(by) => is_near((Ivl::from(gap.mm()) + Ivl::from(by)).hi, tol),
            None => false,
        };
        let mut left = vec![[over.min(), over.max()]];
        let mut read = 0;
        while let Some([a, b]) = left.pop() {
            read += 1;
            self.budget.charge(1).map_err(|e| Cut::End(e.into()))?;
            self.stop.check().map_err(|_| Cut::End(SsiError::Stopped))?;
            if holds(pc.enclose_over(a, b)) {
                continue;
            }
            let m = a.midpoint(b);
            // No piece holds about a point that does not.
            if read >= CLIPPED || m <= a || m >= b || !holds(pc.point_over(Ivl::from(m))) {
                return Ok(false);
            }
            left.extend([[m, b], [a, m]]);
        }
        Ok(true)
    }

    /// How the side stands to the other patch at `t`; `None` where the patch has no normal.
    fn height(&mut self, rim: &Rim, t: f64) -> Result<Option<Height>, Cut> {
        let p = rim.curve.point(t);
        let (foot, gap) = self.foot(rim.other, p)?;
        Ok(normal(rim.other.s, foot).map(|n| Height {
            foot,
            gap,
            over: (p - rim.other.s.point(foot)).dot(n),
        }))
    }

    /// A range too short for a stretch, as the point of it nearest the other patch: from the
    /// better end (the start where that is on the other patch's side), moved by nearest
    /// points while that brings it nearer.
    fn short(&mut self, rim: &Rim, over: Extent1d) -> Result<(), Cut> {
        let mut t = over.min();
        let (mut uv, mut gap) = self.foot(rim.other, rim.curve.point(t))?;
        let (uv1, gap1) = self.foot(rim.other, rim.curve.point(over.max()))?;
        if gap > gap1 && !rim.other.e.is_point_on_boundary(uv, EFF_ZERO).0 {
            (t, uv, gap) = (over.max(), uv1, gap1);
        }
        let about = over
            .expanded(rim.ivl.length() * EFF_ZERO_SQRT)
            .and_then(|x| x.intersect(rim.ivl))
            .ok_or(Cut::Undecided)?;
        for _ in 0..REFINE {
            let next = rim
                .curve
                .invert_within(rim.other.s.point(uv), Some(&about), self.budget, self.stop)?
                .into_foot()
                .at;
            let (uv1, gap1) = self.foot(rim.other, rim.curve.point(next))?;
            if gap1 >= gap {
                break;
            }
            (t, uv, gap) = (next, uv1, gap1);
        }
        let (t, uv) = self.passed(rim, (t, uv))?;
        self.point(rim, t, uv, Contact::Tangent);
        Ok(())
    }

    /// The range of the side on the other patch, where `over` runs on past the patch's own
    /// side by as much as the tolerance allows: an end that is no corner, and whose foot is on
    /// a side there, moves to the nearest point the two sides have in common. A side the range
    /// runs along ends it only where it crosses that side apart from there ([`Self::apart`]): where two sides stand apart by a
    /// little under the tolerance and part slowly, every place they are within it is a common
    /// point, and the nearest one found is no end of anything (row PF7452: a loft's circle
    /// beside a cone's of the same radius, `2e-5` aside, within `1e-5` of it for 100 mm, was
    /// ended 13 mm short, past the touch the section comes down at).
    fn clipped(&mut self, rim: &Rim, over: Extent1d) -> Result<Extent1d, Cut> {
        let mut to = [over.min(), over.max()];
        for (t, corner) in to.iter_mut().zip([rim.ivl.min(), rim.ivl.max()]) {
            if *t == corner {
                continue;
            }
            let (uv, _) = self.foot(rim.other, rim.curve.point(*t))?;
            let mut best: Option<f64> = None;
            for side in SIDES {
                let (axis, c, ivl) = rim.other.held(side);
                let held = match axis {
                    ParamAxis::U => uv.x,
                    ParamAxis::V => uv.y,
                };
                if (held - c).abs() > EFF_ZERO_SQRT * rim.other.e.max_dimension() {
                    continue;
                }
                // only point meetings move an end: an overlap, proved or owed
                // (`met.owed`, row PF1082), is passed over, so nothing sampled is used
                let met = points(&self.side_meetings(rim, side, axis, c, ivl)?);
                let met = self.apart(rim, over, (side, axis, c, ivl), met)?;
                for x in met {
                    if best.is_none_or(|b| (x - *t).abs() < (b - *t).abs()) {
                        best = Some(x);
                    }
                }
            }
            if let Some(x) = best.filter(|x| over.contains_value(*x, 0.0)) {
                *t = x;
            }
        }
        Ok(Extent1d::new(to[0], to[1]).unwrap_or(over))
    }

    /// Where `rim` over its whole range meets the other patch's side `side` (the iso line
    /// at `c` of `axis`, over `ivl`): [`Curve::meetings`] within the tolerance. Both ends of
    /// a range, and every range of the rim, ask the same question of a side ([`Self::clipped`]):
    /// it is answered once per call of [`rims_on`] and read again, the same meetings.
    fn side_meetings(
        &mut self,
        rim: &Rim,
        side: Side,
        axis: ParamAxis,
        c: f64,
        ivl: Extent1d,
    ) -> Result<Vec<Meeting>, Cut> {
        let key = MetKey::of(rim, side, c, ivl);
        if let Some((_, met)) = self.met.iter().find(|(k, _)| *k == key) {
            return Ok(met.clone());
        }
        let line = rim.other.n.iso(axis, c).map_err(|_| Cut::Undecided)?;
        let met = rim.curve.meetings_under(
            self.proofs,
            rim.ivl,
            &Curve::Nurbs(Arc::new(line)),
            ivl,
            self.tol,
            self.budget,
            self.stop,
        )?;
        self.met.push((key, met.meets.clone()));
        Ok(met.meets)
    }

    /// A long range as a [`Stretch`], where it is one (module docs), split where the side
    /// crosses a side of the other patch ([`Self::crossings`]): each part is its own range.
    ///
    /// Whether it is long enough is asked of the whole range, as the pin asks it: a closed patch's
    /// seam cuts one contact in parts of any length, each longer than the tolerance (row `PF9743`:
    /// a thread's flank of 3.5 turns starts 0.11 of a radian before the seam of the cylinder its rim
    /// lies on; read as a point, that part was marched from as the start of a crossing, along
    /// the contact, and the pair was refused).
    fn stretch(&mut self, rim: &Rim, over: Extent1d) -> Result<(), Cut> {
        let over = self.clipped(rim, over)?;
        let long = is_long(&over, &rim.ivl);
        let cuts = self.crossings(rim, over)?;
        let mut from = over.min();
        for to in cuts.into_iter().chain([over.max()]) {
            let part = Extent1d::new(from, to).ok_or(Cut::Undecided)?;
            if long {
                self.one_stretch(rim, part)?;
            } else {
                self.short(rim, part)?;
            }
            from = to;
        }
        Ok(())
    }

    /// `over` without what its ends stand off the other patch by more than the tolerance less
    /// [`ROOM`]: a range that ends where the side leaves the tolerance has no room there for any
    /// image within it (row PF7452: a fit asked of one, `1e-5` off at its ends, ran for minutes).
    /// The section beside what is left out is traced as any other. `None` where the range's
    /// middle is no nearer. An end at the side's own is moved as any other.
    fn with_room(&mut self, rim: &Rim, over: Extent1d) -> Result<Option<Extent1d>, Cut> {
        let near = self.tol * (1.0 - ROOM);
        let mid = over.mid();
        if self.foot(rim.other, rim.curve.point(mid))?.1 > near {
            return Ok(None);
        }
        let mut to = [over.min(), over.max()];
        for t in &mut to {
            if self.foot(rim.other, rim.curve.point(*t))?.1 <= near {
                continue;
            }
            // perf: a search of the patch for each halving, at such an end only.
            let (mut on, mut off) = (mid, *t);
            for _ in 0..ROOM_CUTS {
                let x = 0.5 * (on + off);
                if self.foot(rim.other, rim.curve.point(x))?.1 <= near {
                    on = x;
                } else {
                    off = x;
                }
            }
            *t = on;
        }
        Ok(Extent1d::new(to[0], to[1]))
    }

    /// Of the parameters `met` at which `rim` meets the other patch's side `side`, those apart from
    /// a run along it. `rim` over `over` runs along the side where the middle half of the range is
    /// proved within the tolerance of it. A meeting in that half is of the run. In the quarter at each
    /// end the rim may leave the side and come back, and cross it there: a meeting is of the run
    /// only where the whole way back to the middle is proved within the tolerance too, and one
    /// that is not is a crossing of its own. A meeting outside `over` is left in.
    ///
    /// perf: no work without a meeting; three feet, and only with those on the side the proof
    /// over the half and one an end, from its farthest meeting (one a meeting only where that does
    /// not hold), each asked once ([`Self::along`]).
    fn apart(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        (side, axis, c, ivl): (Side, ParamAxis, f64, Extent1d),
        mut met: Vec<f64>,
    ) -> Result<Vec<f64>, Cut> {
        if !met.iter().any(|x| over.contains_value(*x, 0.0)) {
            return Ok(met);
        }
        let line = Curve::Nurbs(Arc::new(
            rim.other.n.iso(axis, c).map_err(|_| Cut::Undecided)?,
        ));
        for f in [0.25, 0.5, 0.75] {
            let p = rim.curve.point(over.min() + f * over.length());
            let foot = line
                .invert_within(p, Some(&ivl), self.budget, self.stop)?
                .into_foot();
            if foot.distance > self.tol {
                return Ok(met);
            }
        }
        let quarter = 0.25 * over.length();
        let (lo, hi) = (over.min() + quarter, over.max() - quarter);
        let on = (side, c, ivl, &line);
        if !self.along(rim, [lo, hi], on)? {
            return Ok(met);
        }
        // From the farthest out: held from there, every meeting nearer the middle is of the run too.
        met.sort_by(f64::total_cmp);
        let mut apart = Vec::new();
        let mut of_run = [false; 2];
        let outer = met.iter().filter(|x| **x < lo);
        let outer: Vec<_> = outer
            .map(|x| (0, *x))
            .chain(met.iter().rev().filter(|x| **x > hi).map(|x| (1, *x)))
            .collect();
        for (end, x) in outer {
            let Some(held) = of_run.get_mut(end) else {
                continue;
            };
            let part = if end == 0 { [x, lo] } else { [hi, x] };
            *held = *held || (over.contains_value(x, 0.0) && self.along(rim, part, on)?);
            if !*held {
                apart.push(x);
            }
        }
        apart.sort_by(f64::total_cmp);
        Ok(apart)
    }

    /// Whether `rim` over the parameters `part`, in order, is proved within the tolerance of the
    /// other patch's side, its line given; what one call of [`rims_on`] has proved is read again.
    fn along(
        &mut self,
        rim: &Rim,
        part: [f64; 2],
        (side, c, ivl, line): (Side, f64, Extent1d, &Curve),
    ) -> Result<bool, Cut> {
        let key = MetKey::of(rim, side, c, ivl);
        // A part of one that is held is held, and one with a part that is not held is not.
        let known = self.runs.iter().find(|(k, [from, to], held)| {
            let [a, b] = part;
            *k == key
                && if *held {
                    *from <= a && b <= *to
                } else {
                    a <= *from && *to <= b
                }
        });
        if let Some((_, _, held)) = known {
            return Ok(*held);
        }
        let [a, b] = part;
        let over = Extent1d::new(a, b).ok_or(Cut::Undecided)?;
        let held = over.length() <= 0.0
            || rim
                .curve
                .proved_near(&over, line, &ivl, self.tol, &[], self.budget, self.stop)?;
        self.runs.push((key, part, held));
        Ok(held)
    }

    /// The parameters inside `over` where `rim` crosses a side of the other patch, in order.
    /// A pcurve on the other patch cannot run past its side, and the pin's ranges are solved
    /// in that patch's parameters, so each ends there (`find_boundary_start_points_under`
    /// adds one boundary curve per range): on a closed patch, at its seam, where the side
    /// goes on from the twin side. A crossing within the tolerance of an end of `over`, or
    /// of one found before, is that point. Each crossing is a point meeting of the two
    /// curves ([`Curve::meetings`]); where the curve runs along a side it does not cross it,
    /// whatever points the meetings name there ([`Self::apart`]).
    fn crossings(&mut self, rim: &Rim, over: Extent1d) -> Result<Vec<f64>, Cut> {
        let mut out: Vec<(f64, Point3)> = Vec::new();
        let ends = [over.min(), over.max()].map(|t| rim.curve.point(t));
        for side in SIDES {
            let (axis, c, ivl) = rim.other.held(side);
            let line = rim
                .other
                .n
                .iso(axis, c)
                .map_err(|_| Cut::Undecided)?
                .trimmed(ivl)
                .map_err(|_| Cut::Undecided)?;
            let hull = Extent3d::hull(line.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)))
                .ok_or(Cut::Undecided)?;
            // A side that is one point (a pole) has nothing to cross.
            if hull.max_dimension() <= EFF_ZERO {
                continue;
            }
            let met = rim.curve.meetings_under(
                self.proofs,
                over,
                &Curve::Nurbs(Arc::new(line)),
                ivl,
                self.tol,
                self.budget,
                self.stop,
            )?;
            let mut met = points(&met.meets);
            met.retain(|x| {
                let p = rim.curve.point(*x);
                ends.iter().all(|q| (p - *q).length() > self.tol)
            });
            let met = self.apart(rim, over, (side, axis, c, ivl), met)?;
            for x in met {
                let p = rim.curve.point(x);
                let known = ends
                    .iter()
                    .chain(out.iter().map(|(_, q)| q))
                    .any(|q| (p - *q).length() <= self.tol);
                if !known {
                    out.push((x, p));
                }
            }
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(out.into_iter().map(|(x, _)| x).collect())
    }

    /// A long range as a [`Stretch`], where it is one, its ends already placed. Its ends'
    /// distances from the other patch are not compared (the pin's `size_ratio`, module docs):
    /// the pcurves' gap ([`Self::reach`], [`Self::other_pcurve`]) proves the whole range within
    /// the tolerance, or the range is no stretch.
    fn one_stretch(&mut self, rim: &Rim, over: Extent1d) -> Result<(), Cut> {
        let [p0, p1] = [over.min(), over.max()].map(|t| rim.curve.point(t));
        let mid = rim.curve.point(over.mid());
        let (q0, _) = self.foot(rim.other, p0)?;
        let (q1, _) = self.foot(rim.other, p1)?;
        if on_stretch(mid, &self.out.stretches, self.tol, self.budget, self.stop)? {
            return Ok(());
        }
        let here = along(rim.axis, rim.at).ok_or(Cut::Undecided)?;
        let Some(near) = self.reach(rim.this, &here, rim, over)? else {
            return Ok(());
        };
        let (qm, film) = self.foot(rim.other, mid)?;
        let feet = self.unseam(rim, [p0, mid, p1], [q0, qm, q1]);
        let beside = self.beside_patch(rim, over)?;
        // Two walls that lean little to each other cross far from a side that is near both: where
        // they cross farther than the tolerance from an end of it, the crossing is a curve of its
        // own, and the faces beside this one are cut where it runs (row PF7890). And beside the
        // patch by more than a pcurve there may be, there is none: a fit cannot say so, it only
        // fails. Either way the range is no stretch, and a film where the two read as one place.
        let bar = self.approx - WIDTH * self.tol;
        let own = if beside.is_some_and(|b| b.away > self.tol || b.least > bar) {
            None
        } else {
            self.other_pcurve(rim, over, feet, self.approx)?
        };
        // Along one wall read twice the side stands off the other patch by the film between the
        // two readings, one place up to the coincidence (row PF4990), and its pcurve there by
        // that and the approximation. Such a range is only proposed ([`Rims::films`]).
        // Where the two are not one wall there, the range is a stretch to the tolerance for a
        // caller that asks so, as every side is on the patch to there (row PF7452: a loft's circle 7e-6 off a cone was no
        // stretch, and the section beside it was traced).
        let mut is_film = false;
        let (there, far, twin) = if let Some(own) = own {
            own
        } else {
            let pair = ordered(rim.on.0, [rim.this.s, rim.other.s]);
            let at = ordered(rim.on.0, [rim.this_uv(over.mid()), qm]);
            is_film = is_coincident_at(pair, at);
            if !is_film {
                if self.sides == SideReach::Half || self.leaves_contact(rim, over)? {
                    return Ok(());
                }
                let Some(part) = self.with_room(rim, over)? else {
                    return Ok(());
                };
                if part != over {
                    return if is_long(&part, &rim.ivl) {
                        self.one_stretch(rim, part)
                    } else {
                        self.short(rim, part)
                    };
                }
            }
            // The side is decided without it: what cannot be read of a film proposes none.
            // perf: a second fit, for a range with none at the approximation; the wider bar is
            // the film's or the stretch's, chosen by the reading at the range's middle.
            let bar = if is_film {
                up(self.approx + film).min(self.tol)
            } else {
                self.tol
            };
            match self.other_pcurve(rim, over, feet, bar) {
                Ok(Some(found)) => found,
                Ok(None) | Err(Cut::Undecided) => return Ok(()),
                Err(end) => return Err(end),
            }
        };
        let pcurves = ordered(rim.on.0, [here, there]);
        let s = ordered(rim.on.0, [rim.this.s, rim.other.s]);
        let end = |t: f64, point: Point3, corner: bool| {
            let [a, b] = &pcurves;
            StretchEnd {
                point,
                uv: [a.point(t), b.point(t)],
                corner,
            }
        };
        let ends = [
            end(over.min(), p0, over.min() <= rim.ivl.min()),
            end(over.max(), p1, over.max() >= rim.ivl.max()),
        ];
        let kind = kind(s, &pcurves, &over);
        let curve = match &rim.curve {
            Curve::Nurbs(c) => Curve::Nurbs(Arc::new(c.trimmed(over).map_err(|_| Cut::Undecided)?)),
            c => c.clone(),
        };
        let found = Stretch {
            on: rim.on,
            over,
            twin,
            curve,
            pcurves,
            reach: ordered(rim.on.0, [near, far]),
            ends,
            kind,
        };
        if is_film {
            if kind == Kind::Coincident {
                self.out.films.push(found);
            }
            return Ok(());
        }
        self.out.stretches.push(found);
        // Beside a stretch along which the surfaces coincide is their shared region, which
        // the pin does not search past.
        match twin {
            Some(twin) if kind != Kind::Coincident => self.beside(rim, over, twin),
            _ => Ok(()),
        }
    }

    /// Whether `over`, which ends inside the side, runs out of a corner from whose other side the
    /// walls are one place all along ([`is_coincident_at`]): the strip of that contact, near the
    /// other patch only because the two part slowly from it. Its end is where they stand the
    /// tolerance apart, no end of their section, and a stretch to there would lead away from the
    /// contact's own line (row PF8689's walls, alike to the second order along the side they share:
    /// each side square to it is within `1e-5` of the other wall for its first 0.1 mm). Read at the
    /// corner and three places along that other side: it keeps a range from being a stretch past
    /// the approximation, never makes one.
    fn leaves_contact(&mut self, rim: &Rim, over: Extent1d) -> Result<bool, Cut> {
        let corner = match [over.min() <= rim.ivl.min(), over.max() >= rim.ivl.max()] {
            [true, false] => over.min(),
            [false, true] => over.max(),
            _ => return Ok(false),
        };
        let e = &rim.this.e;
        let pair = ordered(rim.on.0, [rim.this.s, rim.other.s]);
        for part in [0.0, 0.25, 0.5, 0.75] {
            // from the corner along the patch's side square to this one
            let part = if rim.is_high() { 1.0 - part } else { part };
            let uv = match rim.axis {
                ParamAxis::U => Point2::new(e.x_interval().evaluate(part), corner),
                ParamAxis::V => Point2::new(corner, e.y_interval().evaluate(part)),
            };
            let (foot, gap) = self.foot(rim.other, rim.this.s.point(uv))?;
            let at = ordered(rim.on.0, [uv, foot]);
            if gap > self.approx || !is_coincident_at(pair, at) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// A veto on taking `over` for a stretch, from three readings: how the side stands to the other
    /// patch at the start, the middle and the end, where it is off it on one side at all three
    /// ([`Beside`]), else `None`. It proves nothing of the points between, and can only keep a range
    /// from being a stretch, never make one.
    fn beside_patch(&mut self, rim: &Rim, over: Extent1d) -> Result<Option<Beside>, Cut> {
        let (mut way, mut least, mut away) = (0.0, f64::INFINITY, 0.0_f64);
        for (t, end) in [(over.min(), true), (over.mid(), false), (over.max(), true)] {
            let Some(h) = self.height(rim, t)? else {
                return Ok(None);
            };
            if h.over.abs() <= WIDTH * self.tol || h.over * way < 0.0 {
                return Ok(None);
            }
            (way, least) = (h.over, least.min(h.over.abs()));
            let sine = normal(rim.this.s, rim.this_uv(t))
                .zip(normal(rim.other.s, h.foot))
                .map_or(0.0, |(a, b)| a.cross(b).length());
            if end && sine > SAME {
                away = away.max(h.over.abs() / sine);
            }
        }
        Ok(Some(Beside { least, away }))
    }

    /// The points where a stretch's side meets the other patch away from the stretch, and its
    /// twin side this patch: where a sheet folds back to the shared side, so that a curve
    /// across the sheet ends on it. The pin's solve of the side finds those apart from the
    /// stretch, as short ranges that become start points; the ranged search here answers the
    /// side as the stretch alone, so each side is searched again against its patch without the
    /// knot span next to the other side. They are kept although they lie on the stretch: their
    /// parameters are on the other sheet.
    fn beside(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        (side, range): (Side, Extent1d),
    ) -> Result<(), Cut> {
        let held = std::mem::take(&mut self.out.points);
        let found = self.sheets(rim, over, side, range);
        let new = std::mem::replace(&mut self.out.points, held);
        self.beside.extend(new);
        found
    }

    /// [`Self::beside`]'s two searches.
    fn sheets(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        side: Side,
        range: Extent1d,
    ) -> Result<(), Cut> {
        let mut decided = true;
        if let Some(e) = past_span(rim.other, side) {
            let other = Patch { e, ..*rim.other };
            if let Some(r) = self.rim(rim.on.0, rim.on.1, rim.this, &other)? {
                decided &= self.search(&r, over, false)?;
            }
        }
        if let Some(e) = past_span(rim.this, rim.on.1) {
            let this = Patch { e, ..*rim.this };
            if let Some(r) = self.rim(1 - rim.on.0, side, rim.other, &this)? {
                decided &= self.search(&r, range, false)?;
            }
        }
        if decided { Ok(()) } else { Err(Cut::Undecided) }
    }

    /// The largest distance between the side and `pc`'s image on the patch over `over`, where
    /// it is within the tolerance.
    fn reach(
        &mut self,
        on: &Patch,
        pc: &Curve2,
        rim: &Rim,
        over: Extent1d,
    ) -> Result<Option<Length>, Cut> {
        let width = WIDTH * self.tol;
        let mut gap = |aim| {
            match pcurve_edge_gap(on.s, pc, &rim.curve, &over, aim, self.budget, self.stop) {
                Ok(b) => Ok(b),
                // The bracket is the rounding's: its upper end is still a bound.
                Err(GapError::Undecided {
                    reached,
                    why: Short::Precision,
                }) => Ok(reached),
                Err(e) => Err(Cut::from(e)),
            }
        };
        // Whether it is near first: a pcurve far off is not worth a close figure.
        let decided = gap(Aim::Decide {
            allowance: self.tol,
            width,
        })?;
        if decided.exceeds(self.tol) != Some(false) {
            return Ok(None);
        }
        let d = gap(Aim::Width(width))?.upper();
        Ok(is_near(d, self.tol).then(|| Length::from_mm(d)))
    }

    /// The feet of a stretch's start, middle and end on the other patch, read on one side of
    /// its seam. Where the whole stretch is at both ends of a parameter (a closed patch's
    /// seam), the pin takes the low one for a low side and the high one for a high side. Where
    /// only an end is, the one nearer the middle's foot is taken.
    fn unseam(&self, rim: &Rim, p: [Point3; 3], q: [Point2; 3]) -> [Point2; 3] {
        let (s, e) = (rim.other.s, &rim.other.e);
        let mut out = q;
        for axis in [ParamAxis::U, ParamAxis::V] {
            let ivl = match axis {
                ParamAxis::U => e.x_interval(),
                ParamAxis::V => e.y_interval(),
            };
            let split = |q: Point2| match axis {
                ParamAxis::U => (q.x, q.y),
                ParamAxis::V => (q.y, q.x),
            };
            let both = |p: Point3, q: Point2| {
                [ivl.min(), ivl.max()]
                    .into_iter()
                    .all(|c| (s.point(on_side(axis, c, split(q).1)) - p).length() <= self.tol)
            };
            let [p0, pm, p1] = p;
            let [q0, qm, q1] = out;
            let seam = [both(p0, q0), both(pm, qm), both(p1, q1)];
            let to = |q: Point2, high: bool| {
                on_side(axis, if high { ivl.max() } else { ivl.min() }, split(q).1)
            };
            out = if seam == [true; 3] {
                [q0, qm, q1].map(|q| to(q, rim.is_high()))
            } else {
                let high = split(qm).0 > ivl.mid();
                [
                    if seam[0] { to(q0, high) } else { q0 },
                    qm,
                    if seam[2] { to(q1, high) } else { q1 },
                ]
            };
        }
        out
    }

    /// The stretch's pcurve on the other patch and its reach: the line between its ends'
    /// feet (along the patch's own side first, which is then the twin) where that is within
    /// `bar`, else a fit held to it.
    #[expect(clippy::type_complexity, reason = "one private answer, read at once")]
    fn other_pcurve(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        [q0, qm, q1]: [Point2; 3],
        bar: f64,
    ) -> Result<Option<(Curve2, Length, Option<(Side, Extent1d)>)>, Cut> {
        for side in SIDES {
            let (axis, c, ivl) = rim.other.held(side);
            let slack = EFF_ZERO_SQRT * rim.other.e.max_dimension();
            let split = |q: Point2| match axis {
                ParamAxis::U => (q.x, q.y),
                ParamAxis::V => (q.y, q.x),
            };
            if [q0, qm, q1].iter().any(|q| (split(*q).0 - c).abs() > slack) {
                continue;
            }
            let [r0, r1] = [q0, q1].map(|q| {
                let r = split(q).1;
                // An end at the side's own end, to rounding.
                let near = ivl.snap_value(r, 1e3 * EFF_ZERO * ivl.max_dimension());
                on_side(axis, c, near)
            });
            if let Some((pc, d)) = self.line(rim, over, r0, r1, bar)? {
                let range = Extent1d::spanning(split(r0).1, split(r1).1);
                return Ok(range.map(|x| (pc, d, Some((side, x)))));
            }
        }
        if let Some((pc, d)) = self.line(rim, over, q0, q1, bar)? {
            return Ok(Some((pc, d, None)));
        }
        let fit = fit_pcurve(
            &rim.curve,
            rim.other.s,
            over,
            PcurveAim::within(bar),
            self.res,
            self.budget,
            self.stop,
        );
        let pc = match fit {
            Ok(PcurveFit::Exact(c)) => c,
            Ok(PcurveFit::Fitted(f)) => Curve2::Nurbs(f.pcurve),
            Err(PcurveFitError::Exhausted(x)) => return Err(Cut::End(x.into())),
            Err(PcurveFitError::Stopped) => return Err(Cut::End(SsiError::Stopped)),
            Err(PcurveFitError::OffSurface { .. }) => return Ok(None),
            // (a distance not told from the bar, `AtAim`, is no answer either way)
            Err(_) => return Err(Cut::Undecided),
        };
        Ok(self
            .reach(rim.other, &pc, rim, over)?
            .map(|d| (pc, d, None)))
    }

    /// The line from `q0` to `q1` of the other patch over `over`, and its reach, where that is
    /// within `bar`.
    fn line(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        q0: Point2,
        q1: Point2,
        bar: f64,
    ) -> Result<Option<(Curve2, Length)>, Cut> {
        let d = (q1 - q0) * (1.0 / over.length());
        let Ok(line) = Line2::new(q0 - d * over.min(), d) else {
            return Ok(None);
        };
        let pc = Curve2::Line(line);
        let d = self.reach(rim.other, &pc, rim, over)?;
        Ok(d.filter(|d| d.mm() <= bar).map(|d| (pc, d)))
    }
}

/// `p`'s extent without the knot span next to `side`; `None` where that span is all of it.
fn past_span(p: &Patch, side: Side) -> Option<Extent2d> {
    let (axis, c, _) = p.held(side);
    let ivl = match axis {
        ParamAxis::U => p.e.x_interval(),
        ParamAxis::V => p.e.y_interval(),
    };
    let knots = p.n.knots(axis).iter().copied();
    let rest = if matches!(side, Side::UHigh | Side::VHigh) {
        let k = knots.rev().find(|&k| k < c && k > ivl.min())?;
        Extent1d::new(ivl.min(), k)?
    } else {
        let k = knots.into_iter().find(|&k| k > c && k < ivl.max())?;
        Extent1d::new(k, ivl.max())?
    };
    Some(match axis {
        ParamAxis::U => p.e.with_x_interval(rest),
        ParamAxis::V => p.e.with_y_interval(rest),
    })
}

/// The pcurve of a patch's own side: the held parameter `c`, the other the curve's own.
fn along(axis: ParamAxis, c: f64) -> Option<Curve2> {
    let d = match axis {
        ParamAxis::U => Vec2::new(0.0, 1.0),
        ParamAxis::V => Vec2::new(1.0, 0.0),
    };
    Line2::new(on_side(axis, c, 0.0), d).ok().map(Curve2::Line)
}

/// Whether a range is long enough for a stretch: more than 1/100 of its side.
pub(super) fn is_long(over: &Extent1d, side: &Extent1d) -> bool {
    over.length() > side.length() / 100.0
}

/// Whether a stretch's distance from a surface is within the tolerance.
pub(super) fn is_near(distance: f64, tol: f64) -> bool {
    distance <= tol
}

/// Whether `p` is within `tol` of a stretch. A distance equal to `tol` to its rounding is.
pub(super) fn on_stretch(
    p: Point3,
    found: &[Stretch],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let aim = Aim::Decide {
        allowance: tol,
        width: 1e-3 * tol,
    };
    for s in found {
        if point_curve_gap(p, &s.curve, &s.over, aim, budget, stop)?.exceeds(tol) != Some(true) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `p` is proved within `tol` of a stretch: what may be left out for being one place with
/// it, where [`on_stretch`] only keeps a doubtful point from being called apart. A distance that
/// is `tol` to the bracket's width is not proved.
pub(super) fn is_within(
    p: Point3,
    found: &[Stretch],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let aim = Aim::Decide {
        allowance: tol,
        width: 1e-3 * tol,
    };
    for s in found {
        if point_curve_gap(p, &s.curve, &s.over, aim, budget, stop)?.exceeds(tol) == Some(false) {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(super) fn normal(s: &Surface, uv: Point2) -> Option<Vec3> {
    s.normal(uv, [Approach::Above; 2]).map(UnitVec3::as_vec)
}

/// How the surfaces stand to each other along a stretch (the pin's `compute_curve_type`):
/// parallel normals without curvatures anywhere are tangent, no normals crossing.
///
/// The pin labels the stretch by the first of its fractions where both surfaces answer. Here
/// a stretch first read tangent whose normals part at a later fraction is crossing: the
/// surfaces cross along it and touch at points only, as a rod's rim along a thread's start rim
/// moved `1e-9..1e-8` across it touches the screw wall at one point, where the thread's seam
/// at the rim's top puts the middle of each half of the rim (row PF3986). Read tangent there,
/// the stretch was no rim stretch with a touch ([`super::rim_curves::rim_stretch`]), and the
/// general trace ended the rod's wall section on the rim `0.12` rad short of the touch, the
/// rod's wall and the screw wall folded through each other between (docs/12
/// `solidcore-curve-type-at-a-touch`). A coincident read stands as the pin's.
// perf: a stretch read tangent reads the normals at all 15 fractions (one or more before); a
// crossing or coincident one still stops where it did. A pair that now holds a crossing
// stretch with a touch is answered by `rim_stretch`, whose survey of the near-tangent sliver
// costs more than the general trace it replaces: the rod-into-thread rows of PF3986 (rim-top
// seam, moved 1e-10..1e-8 either way) take 16.8G-18.0G instructions per operation against
// main's 5.9G-7.8G and the pin's 3.4G-11.1G (SD429; the cost is row PF4337).
fn kind(s: [&Surface; 2], pcurves: &[Curve2; 2], over: &Extent1d) -> Kind {
    let ([a, b], [pa, pb]) = (s, pcurves);
    let mut parallel = false;
    let mut tangent = false;
    for f in KIND_AT {
        let t = over.evaluate(f);
        let (ua, ub) = (pa.point(t), pb.point(t));
        let (Some(na), Some(nb)) = (normal(a, ua), normal(b, ub)) else {
            continue;
        };
        if !are_parallel(na, nb) {
            return Kind::Crossing;
        }
        if tangent {
            continue;
        }
        let Some(both) = bends_of(s, [ua, ub], [na, nb]) else {
            continue;
        };
        match both {
            [Some(p), Some(q)] if p.agrees(&q) => return Kind::Coincident,
            [Some(_), Some(_)] => tangent = true,
            _ => parallel = true,
        }
    }
    if tangent || parallel {
        Kind::Tangent
    } else {
        Kind::Crossing
    }
}

/// The bends of the two surfaces at `uv`, their normals `n` parallel there, in one tangent
/// frame and about the first's normal; `None` where the first has no tangent along `u`.
fn bends_of(s: [&Surface; 2], uv: [Point2; 2], n: [Vec3; 2]) -> Option<[Option<Bends>; 2]> {
    let ([a, b], [ua, ub], [na, nb]) = (s, uv, n);
    let x = a
        .jet::<1>(ua, [Approach::Above; 2])
        .get(1, 0)?
        .normalized()?
        .as_vec();
    let y = na.cross(x);
    let sign = if na.dot(nb) < 0.0 { -1.0 } else { 1.0 };
    Some([bends(a, ua, x, y, 1.0), bends(b, ub, x, y, sign)])
}

/// Whether the surfaces read as one place at `uv` ([`Kind::Coincident`] at one point): normals
/// parallel and bends that agree, by the pin's limits.
pub(super) fn is_coincident_at(s: [&Surface; 2], uv: [Point2; 2]) -> bool {
    let ([a, b], [ua, ub]) = (s, uv);
    let (Some(na), Some(nb)) = (normal(a, ua), normal(b, ub)) else {
        return false;
    };
    are_parallel(na, nb)
        && matches!(bends_of(s, uv, [na, nb]), Some([Some(p), Some(q)]) if p.agrees(&q))
}

/// The largest angle between parallel normals by the pin's limit ([`are_parallel`]), in radians.
pub(super) fn parallel_limit() -> f64 {
    fmath::acos(1.0 - SAME)
}

/// Whether two unit normals are parallel, either way, to the pin's limit.
pub(super) fn are_parallel(a: Vec3, b: Vec3) -> bool {
    a.dot(b).abs() > 1.0 - SAME
}

/// A surface's principal curvatures at a point, the larger first, and the angle of the first
/// one's direction in a tangent frame.
#[derive(Clone, Copy, Debug)]
pub(super) struct Bends {
    pub(super) k: [f64; 2],
    pub(super) angle: f64,
}

/// The principal curvatures of `s` at `uv` in the orthonormal tangent frame `x`, `y`, times
/// `sign`, from its normal curvatures along `x`, `y` and between them.
fn bends(s: &Surface, uv: Point2, x: Vec3, y: Vec3, sign: f64) -> Option<Bends> {
    let along = |d: Vec3| {
        s.normal_curvature(uv, [Approach::Above; 2], d)
            .map(|b| sign * b.along)
            .filter(|k| k.is_finite())
    };
    let (a, d) = (along(x)?, along(y)?);
    let b = along(x + y)? - 0.5 * (a + d);
    let (mean, r) = (0.5 * (a + d), fmath::hypot(0.5 * (a - d), b));
    Some(Bends {
        k: [mean + r, mean - r],
        angle: 0.5 * fmath::atan2(2.0 * b, a - d),
    })
}

impl Bends {
    /// Whether the curvatures agree within the pin's limit, times one more than their size,
    /// and the principal directions line up; at a point that bends the same every way on both
    /// surfaces there are no directions to compare.
    pub(super) fn agrees(&self, o: &Self) -> bool {
        let ([k1, k2], [m1, m2]) = (self.k, o.k);
        let limit = SAME * (1.0 + k1.abs());
        let round = [(k1 - k2).abs() < limit, (m1 - m2).abs() < limit];
        match round {
            [true, true] => (k1 - m1).abs() <= limit,
            [false, false] => {
                fmath::cos(self.angle - o.angle).abs() > 1.0 - SAME
                    && (k1 - m1).abs() <= limit
                    && (k2 - m2).abs() <= SAME * (1.0 + k2.abs())
            }
            _ => false,
        }
    }
}
