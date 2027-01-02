// Written for solidcorex. Apache-2.0.
//! A band along a pcurve that is not a side of the face's box (row `PF1603`; the `band`
//! module doc, "Tubes").
//!
//! The band is a chain of uv boxes along the pcurve, one per piece of the edge's cut. Each
//! piece `k` has a cross direction `d` (uv), whose image at the piece's middle is the
//! surface's direction across the edge into the face, scaled to unit length. Its box is
//! the hull of the pcurve's enclosure over the piece moved `w d` into the face and `w d` out
//! of it: the outer half holds no face point (below), so it drops out of every ask. With `l(x) = x × d` and `g(t) = σ l(p(t))` for the use's sense `σ`:
//!
//! - **Every point of the box is `p(t) + s d`** for one `t` inside a range `T` of whole
//!   pieces about the piece: `σ (p' × d) > 0` over `T` and one piece past each end (so `g`
//!   is strictly increasing there), and `g` of the box lies strictly between `g` at `T`'s
//!   ends. Then `l(q) = l(p(t))` has one root `t` in `T` for each `q` of the box, and
//!   `q - p(t)` is along `d`: exactly, with no slack.
//! - **Every face point of the box has `s >= 0`.** The loops run counter-clockwise about the
//!   surface's natural normal, so the face lies left of `σ p'`, and `σ (p' × d) > 0` puts
//!   `d` on that side at every `t` of `T`. The segment from `p(t)` to `q` lies in the hull
//!   `H` of the box and the pcurve's enclosures over `T`, and keeps `l = l(q)`. No other
//!   piece of the face's boundary, as its tree (scx-brep `boundary`) reads it, meets it:
//!   every other use's pcurve piece, collapsed point and gap piece between consecutive uses,
//!   and the edge's own outside `T` and the pieces past its ends, is proved off `H`
//!   or off `l`'s range over the box (the own pieces past `T`'s ends have `g` outside it by
//!   the monotony). So a segment with `s < 0` meets the boundary only at `p(t)`, not at a
//!   vertex (`t` is inside `T`), and leaves on the side away from the face. The face's own
//!   point test must answer Outside at a point of the far half, or the piece is not banded.
//! - **Closed surfaces** (row `PF1541`, rig 23077's sphere patch beside its seam). On a
//!   surface closed in `u` or `v` the face's region is read with lifts by whole periods: in
//!   the plane of the parameters it is the union of the loops' region moved by every whole
//!   period, bounded by the moved boundary. So the claim above is made on that cover: every
//!   boundary piece, the edge's own pieces in `T` too, moved by each whole period that brings
//!   its box to meet `H`, must be proved off `H` or off `l`'s range as well. The moves are
//!   counted from the boxes, so the check is finite and exact (each moved box widened by the
//!   rounding of its move); where `H` spans a whole period the piece is not banded.
//! - **The proof's data**: the partial into the band, `J d`, enclosed over `H` (the mean
//!   value theorem along the segment); the edge parameters `T`; slack 0 (on a ring, the
//!   joint's, below). The band module's Cramer and sided bounds then hold for the face
//!   points as they do for a side band.
//!
//! A piece whose box fails either claim is not banded. Pieces may drop only in a run at
//! each end of the edge (where another edge of the loop comes in at the vertex), each at
//! most the span of [`END_RUN`] of the cut's even pieces; otherwise the tube is not taken at
//! this cut. A dropped run is left to the asks, and its reach from the vertex (the image's
//! distance from the vertex's image where the first kept piece begins) sizes the corner ball
//! there, whose hole takes it out of the asks where the ball is proved (row `PF1653`,
//! `corner`). On a graded cut (the band module's `Cut`, row `PF1983`) the pieces at an end
//! are halved toward it; the face's other boundary pieces are cut so too at their ends,
//! which meet the edge's vertices, so a piece near the vertex is not held off by a whole
//! even piece of another edge there.
//!
//! **Narrow tubes** (row `PF2563`). The box's width is cut to [`WIDEST`] of the face's box,
//! and does not shrink as the pieces do. Where another edge of the face meets the pcurve at
//! a shallow angle near a vertex (rig `pt-127d6db7`'s plane beside a round's foot, its other
//! edge 40 degrees off in uv), the wide box runs into that edge's pieces over more than an end
//! run at every count, and where the pieces clear it, the partial across enclosed over the wide
//! `H` is too loose for the Cramer and sided bounds at any count. So where no count proves the
//! band at the full width (the `band` module's search over counts), the search is made once
//! more with narrow tubes: each piece's width is also cut to half its axis gap to every other
//! boundary piece beside it, on the cover as the claims are ("Closed surfaces": the two rails
//! of a slit round a torus's tube pass 0.05 mm apart across its seam, one near `u = 0.5` and
//! one near `1.5`; row `PF6901`), and to [`NARROW`] times the piece's own uv length, so the boxes
//! and their enclosures tighten with the cut. A proof search over a stated sizing, as the count
//! doubling is: the claims and the proof are those above, at every width; the full width is
//! taken wherever it proves (a narrower box fails some claims the wide one passes: an end
//! piece's `T`, a run the narrow box drops past [`END_RUN`]).
//!
//! **Rings** (row `PF2838`). A closed edge whose pcurve runs once round a closed surface (a
//! cylinder's rim, the face's whole loop on that axis) ends a period from where it starts, and
//! the loop closes through the seam edge's two uses, which are the same curve moved by that
//! period with opposite senses. On the cover the loop's moved copies join into one curve:
//! the seam uses cancel (each is the other moved by a period, run backwards) and the edge
//! runs on from one lap into the next. So `T` may cross the joint between the edge's end and
//! its start, read on the lap before, the home lap and the lap after, the pieces moved by
//! the lap's period. The edge is read so only where all of this holds: the surface is
//! closed on the axis, the pcurve's ends lie a period apart (to rounding) at one vertex, the
//! uses before and after the edge's in its loop are one seam edge's two uses, moves of each
//! other by the period to within an ulp of each stored value (`seam_move`, row `PF2890`; slice
//! 2 asked for exact moves), and the gap pieces at the edge's ends lie in the joint `Z`, the
//! hull of the end's enclosure and the start's moved a lap. Then the seam uses and those gaps
//! are left out of the boundary the box is read against. Where the seam's uses miss an exact
//! move by those ulps, the face's cover leaves a sliver of the surface's parameters along the
//! seam unread or read twice: the surface itself is periodic bit for bit, so every bound read
//! over the box holds there, and the seam bounds no part of the face the tube claims.
//!
//! The pcurve's ends meet only to rounding, so at the joint the curve of the cover is not
//! known between them: `T` may hold at most one joint, never end on one, and its hull `H`
//! holds the joint's zone `N`, `Z` grown by the reach `g`'s range over `Z` allows across the
//! least speed of `g` over `T`. For a level `l(q)` outside `g(Z)` the root on the own curve
//! is unique as above; for a level inside it the face point lies within `N` of the curve,
//! which the piece's slack covers (`N`'s extent on each axis times the surface's speed on
//! it over `H`). The own pieces in `T`, and the joint inside it, lifted to where they lie
//! in `T` on the cover, are left out of the clear check (`near`'s skip, by each lift);
//! everything else, the own pieces at other lifts included, is checked as before. The
//! piece's parameters carry their laps ([`Piece`]'s `laps`), which the pair's stretch reads
//! (the band module's `stretch`).
//!
//! For the asks the pieces' boxes are merged into a few boxes inside their union ([`merged`],
//! row `PF1617`): the face less them and the band's part against the other face are then
//! asked in far fewer boxes than one per piece and its fragments.

use std::borrow::Cow;
use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_brep::{EdgeUse, Face, FaceId, Use, UseGeom};
use scx_curve::Curve2;
use scx_num::eft;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::walk::Walk;
use super::{Cut, Piece, WIDEST, axes};

mod near;

use near::Near;

/// The most pieces, as a share of the count, that may drop from the tube at each end of the
/// edge. A choice of method: the dropped ends are asked with the rest of the box.
pub(super) const END_RUN: usize = 8;

/// The margin a merged box of the asks keeps about the pcurve, as a share of the narrowest
/// piece's box across it less its enclosure (both bands): an eighth of one side's band. A
/// choice of method, measured on rig 1207 r0-5 (row `PF1617`): a half kept runs of two or
/// three pieces; no margin left the rest of the face asked up to the pcurve, slower than
/// the unmerged tube.
const MARGIN: f64 = 0.0625;

/// A narrow tube's widest uv reach across the pcurve, as a multiple of its piece's uv length
/// (module doc, "Narrow tubes"). A choice of method, as [`WIDEST`] is: measured on the pin
/// tests of row `PF2563` (`pt-127d6db7` proves at 32 and below, fails at 64 without the
/// clearance cut); 16 proves the twelve bodies the full width leaves warned.
const NARROW: f64 = 16.0;

/// A tube's kept pieces for the proof, and each one's uv box with the pcurve's enclosure over
/// it ([`Tube::pieces`]), for [`merged`] to lay the asks' boxes once the band knows which
/// pieces it keeps (row `PF2297`: pieces whose pairs fail in an end run drop too, `band`
/// module doc, "Failing ends").
pub(super) type Laid = (Vec<Piece>, Vec<(Extent2d, Extent2d)>);

/// The budget ran out, or the stop was set.
pub(super) struct Spent;

/// The boxes of a face's other uses' pcurve pieces as [`Tube::pieces`] reads them, kept for
/// the face's other edges and pairs (row `PF3710`): keyed by the face, the loop and use, and
/// the piece's parameter bits, each the bits of `uv_box(enclose_over(a, b))` asked afresh,
/// and charged to the budget as an enclosure each time it is read, so the work counted is
/// the same. A face of many edges (a thread's core, a turn's flanks along it) reads every
/// other use's pieces for each of its edges at each count of pieces: once each now.
#[derive(Default)]
pub(in crate::cross) struct KeptBoxes(
    HashMap<(FaceId, usize, usize, u64, u64), Option<Extent2d>, FixedState>,
);

/// One face's tube: its surface and pcurve, as the pair is asked.
#[derive(Clone)]
pub(super) struct Tube<'a> {
    pub(super) face: Face<'a>,
    pub(super) surface: &'a Surface,
    pub(super) pcurve: &'a Curve2,
    /// The shared edge's use on the face.
    pub(super) own: &'a EdgeUse,
    /// `+1` for a forward use, `-1` for a reversed one.
    pub(super) sense: f64,
    /// The band's reach from the edge, in mm.
    pub(super) reach: f64,
    /// The face's uv box.
    pub(super) bx: Extent2d,
    /// Whether the pieces are narrowed (module doc, "Narrow tubes").
    pub(super) narrow: bool,
}

pub(super) fn uv_box(p: Point2<Ivl>) -> Option<Extent2d> {
    Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
}

/// `σ (x × d)` over the box `b`.
pub(super) fn g_of(b: Extent2d, d: Vec2, sense: f64) -> Ivl {
    let (x, y) = (
        Ivl::new(b.x_min(), b.x_max()),
        Ivl::new(b.y_min(), b.y_max()),
    );
    (x * Ivl::from(d.y) - y * Ivl::from(d.x)) * Ivl::from(sense)
}

/// `b`'s range along `axis` (0 for `u`, 1 for `v`).
fn span(b: Extent2d, axis: usize) -> (f64, f64) {
    if axis == 0 {
        (b.x_min(), b.x_max())
    } else {
        (b.y_min(), b.y_max())
    }
}

/// The box `along` x `cross`, `along` taken on `axis`.
fn boxed(axis: usize, along: (f64, f64), cross: (f64, f64)) -> Option<Extent2d> {
    if axis == 0 {
        Extent2d::from_bounds(along.0, cross.0, along.1, cross.1)
    } else {
        Extent2d::from_bounds(cross.0, along.0, cross.1, along.1)
    }
}

/// `[a0, a1]` moved by `s`, widened by the move's rounding so it holds the exact move.
fn shifted((a0, a1): (f64, f64), s: f64) -> (f64, f64) {
    let r = 2.0 * f64::EPSILON * (s.abs() + a0.abs().max(a1.abs()));
    (a0 + s - r, a1 + s + r)
}

/// `x` moved by `s` along `axis`, widened by the move's rounding ([`shifted`]).
fn moved_on(x: Extent2d, axis: usize, s: f64) -> Option<Extent2d> {
    let along = shifted(span(x, axis), s);
    boxed(axis, along, span(x, 1 - axis))
}

/// Whether `x` lies inside `y`.
fn inside(x: Extent2d, y: Extent2d) -> bool {
    y.x_min() <= x.x_min()
        && x.x_max() <= y.x_max()
        && y.y_min() <= x.y_min()
        && x.y_max() <= y.y_max()
}

/// A use's two ends in the loop's order, enclosed.
pub(super) fn use_ends(u: Use<'_>) -> [Point2<Ivl>; 2] {
    match u.geom() {
        UseGeom::Point(p) => {
            let p = Point2::new(Ivl::from(p.x), Ivl::from(p.y));
            [p, p]
        }
        UseGeom::Pcurve { curve, interval } => {
            let (a, b) = (interval.min(), interval.max());
            let (pa, pb) = (curve.enclose_over(a, a), curve.enclose_over(b, b));
            if u.sense() == Sense::Forward {
                [pa, pb]
            } else {
                [pb, pa]
            }
        }
    }
}

/// The move by `period` along `axis` that takes pcurve `a` onto pcurve `b` (a seam's two uses,
/// row `PF2890`), signed the way `b` lies from `a`: both lines with one direction, or both NURBS
/// curves with the same knots and weights, over the same interval, each point of `b` the
/// point of `a` unchanged across `axis` and moved along it by `+-period` to within one
/// rounding of each stored value. The move each point makes is read exactly
/// (`eft::two_sum`); it may differ from the period by at most an ulp of each of the two
/// coordinates and of the period, so that two seam uses each rounded on their own (a round's
/// seam at `pi / 2` and `5 pi / 2`) still cancel on the cover, the ulps between them a sliver
/// the reads carry (module doc, "Rings"). `None` otherwise.
fn seam_move(
    a: (&Curve2, Extent1d),
    b: (&Curve2, Extent1d),
    axis: usize,
    period: f64,
) -> Option<f64> {
    if a.1.min() != b.1.min() || a.1.max() != b.1.max() || !period.is_finite() || period <= 0.0 {
        return None;
    }
    let pick = |[u, v]: [f64; 2]| if axis == 0 { (u, v) } else { (v, u) };
    let pairs: Vec<([f64; 2], [f64; 2])> = match (a.0, b.0) {
        (Curve2::Line(x), Curve2::Line(y)) => {
            let (dx, dy) = (x.direction(), y.direction());
            if dx.x != dy.x || dx.y != dy.y {
                return None;
            }
            let (ox, oy) = (x.origin(), y.origin());
            vec![([ox.x, ox.y], [oy.x, oy.y])]
        }
        (Curve2::Nurbs(x), Curve2::Nurbs(y)) => {
            if x.degree() != y.degree() || x.knots() != y.knots() || x.weights() != y.weights() {
                return None;
            }
            if x.points().len() != y.points().len() {
                return None;
            }
            x.points()
                .iter()
                .copied()
                .zip(y.points().iter().copied())
                .collect()
        }
        _ => return None,
    };
    let ulp = |x: f64| {
        let x = x.abs();
        x.next_up() - x
    };
    let mut sign = None;
    for (p, q) in pairs {
        let ((pa, po), (qa, qo)) = (pick(p), pick(q));
        let (d, err) = eft::two_sum(qa, -pa);
        if po != qo || !d.is_finite() || d == 0.0 {
            return None;
        }
        let s = d.signum();
        if sign.is_some_and(|x| x != s) {
            return None;
        }
        sign = Some(s);
        // `d + err` is the move exactly; its distance from the period, enclosed.
        let off = (Ivl::from(d.abs()) - Ivl::from(period) + Ivl::from(s * err)).mag();
        let bound = (Ivl::from(ulp(qa)) + Ivl::from(ulp(pa)) + Ivl::from(ulp(period))).lo;
        if off.is_nan() || off > bound {
            return None;
        }
    }
    sign.map(|s| s * period)
}

/// A ring edge on a closed surface (module doc, "Rings"): what the tube reads on the cover.
#[derive(Clone, Copy, Debug)]
struct Ring {
    /// The closed axis the pcurve winds along once.
    axis: usize,
    /// One lap's move on `axis`: `+P` or `-P`, the way the pcurve runs from its start to its
    /// end.
    lap: f64,
    /// The joint at the pcurve's end: the hull of its end's enclosure and its start's moved
    /// one lap, which holds the boundary that joins the laps there.
    joint: Extent2d,
    /// The loop and the positions in it of the two seam uses that cancel on the cover, and
    /// of the two gap pieces at the own use's ends (the gap after use `k` is `k`'s).
    omit: (usize, [usize; 2], [usize; 2]),
}

/// The most moves by whole periods [`each_lift`] tries for a box narrower than a period on each
/// closed axis, against a hull narrower than one: both widths over the period are under 2 together,
/// so with the spare move each side there are at most 4 an axis, `4 x 4` in all. The read of the box
/// pays for these.
pub(super) const NEAR_MOVES: usize = 16;

/// How a walk over a box's lifts ended ([`each_lift`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Lifts {
    /// Every lift that meets the hull was taken, and none was turned down.
    All,
    /// One was turned down, and the walk ended there.
    Failed,
    /// `go` said no: nothing is known of the lifts not reached.
    Ended,
    /// The hull spans a period or more on a closed axis (a lift of every piece in it would meet
    /// it), or a move is not a whole number in range.
    Refused,
}

/// Gives `each` the copies of `x` moved by whole periods on the closed axes (`periods`, `u` then
/// `v`), all but `x` itself, that meet `h` (module doc, "Closed surfaces"), each with its move's
/// whole periods `[k_u, k_v]`, until it says no. Each copy is widened by the rounding of its move, so
/// it holds the exact lift. `x` may span any number of periods, so the moves are made one by one, and
/// `go` is asked before each past the first [`NEAR_MOVES`], whether it meets `h` or not.
pub(super) fn each_lift(
    x: Extent2d,
    h: Extent2d,
    periods: [Option<f64>; 2],
    go: &mut impl FnMut() -> bool,
    mut each: impl FnMut(&Extent2d, [i64; 2]) -> bool,
) -> Lifts {
    // The whole periods `k` on one axis whose move of `[a0, a1]` can meet `[h0, h1]`, one more
    // each side for the rounding (the meet is tested exactly below).
    let ks = |(a0, a1): (f64, f64), (h0, h1): (f64, f64), p: Option<f64>| match p {
        None => Some(0..=0),
        Some(p) if p > 0.0 && h1 - h0 < p => {
            let lo = ((h0 - a1) / p).ceil() - 1.0;
            let hi = ((h1 - a0) / p).floor() + 1.0;
            let ok = |k: f64| k.is_finite() && k.abs() < f64::from(i32::MAX);
            (ok(lo) && ok(hi)).then_some((lo as i64)..=(hi as i64))
        }
        Some(_) => None,
    };
    let (Some(ku), Some(kv)) = (
        ks(span(x, 0), span(h, 0), periods[0]),
        ks(span(x, 1), span(h, 1), periods[1]),
    ) else {
        return Lifts::Refused;
    };
    let moved = |a: (f64, f64), k: i64, p: Option<f64>| shifted(a, p.map_or(0.0, |p| k as f64 * p));
    let mut tried = 0_usize;
    for i in ku {
        for j in kv.clone() {
            if i == 0 && j == 0 {
                continue;
            }
            tried = tried.saturating_add(1);
            if tried > NEAR_MOVES && !go() {
                return Lifts::Ended;
            }
            let (u, v) = (
                moved(span(x, 0), i, periods[0]),
                moved(span(x, 1), j, periods[1]),
            );
            if let Some(b) = Extent2d::from_bounds(u.0, v.0, u.1, v.1)
                && !b.are_disjoint(&h, 0.0)
                && !each(&b, [i, j])
            {
                return Lifts::Failed;
            }
        }
    }
    Lifts::All
}

/// The lifts of [`each_lift`] in a list; `None` where it refuses.
#[cfg(test)]
pub(super) fn lifts(
    x: Extent2d,
    h: Extent2d,
    periods: [Option<f64>; 2],
) -> Option<Vec<(Extent2d, [i64; 2])>> {
    let mut out = Vec::new();
    let all = each_lift(x, h, periods, &mut || true, |b, k| {
        out.push((*b, k));
        true
    });
    (all == Lifts::All).then_some(out)
}

/// How far two pieces' enclosures of one cut overlap by rounding, over the cut's size: a pcurve
/// enclosed over a stretch rounds outward by some tens of ulps, under this.
const CUT_ROUNDING: f64 = 1024.0 * f64::EPSILON;

/// The tube's boxes for the asks (row `PF1617`): a few boxes inside the union of the pieces'
/// boxes, made disjoint, from the pieces' boxes and their pcurve enclosures in order.
///
/// A run of consecutive pieces `j..k` is taken as one box `A x C`: along an axis, `A` the hull
/// of the boxes' ranges, each overlapping the hull of those before it (so their union is the
/// hull); across it, `C` the meet of their ranges. Every point `(a, c)` of it has `a` in some
/// box's range along and `c` in that box's range across, so lies in that box: inside the
/// union, proved as the boxes are. A run grows while `C` holds the pcurve's enclosures over
/// it with a margin ([`MARGIN`]): what the merged box leaves of a piece's box lies that far
/// from the pcurve, and is asked with the rest of the face. Of the two axes the longer run is
/// taken; a run of one piece is its own box. The pieces' proof is unchanged: the asks leave
/// out less (only the merged boxes), never more.
pub(super) fn merged(laid: &[(Extent2d, Extent2d)]) -> Vec<Extent2d> {
    let hull = |x: (f64, f64), y: (f64, f64)| (x.0.min(y.0), x.1.max(y.1));
    // The margin across `across`, from the piece's box and enclosure.
    let margin = |(b, e): (Extent2d, Extent2d), across: usize| {
        let (b, e) = (span(b, across), span(e, across));
        (MARGIN * ((b.1 - b.0) - (e.1 - e.0))).max(0.0)
    };
    let mut runs: Vec<Extent2d> = Vec::new();
    let mut k = 0;
    while let Some(&start) = laid.get(k) {
        let (mut best, mut end) = (start.0, k + 1);
        for axis in [0, 1] {
            let (mut along, mut cross) = (span(start.0, axis), span(start.0, 1 - axis));
            let mut curve = span(start.1, 1 - axis);
            let mut room = margin(start, 1 - axis);
            let mut last = k + 1;
            for &piece in laid.get(k + 1..).unwrap_or_default() {
                let a = span(piece.0, axis);
                if a.0 > along.1 || a.1 < along.0 {
                    break;
                }
                let c = span(piece.0, 1 - axis);
                let c = (cross.0.max(c.0), cross.1.min(c.1));
                let p = hull(curve, span(piece.1, 1 - axis));
                let r = room.min(margin(piece, 1 - axis));
                if c.0 > p.0 - r || c.1 < p.1 + r {
                    break;
                }
                (along, cross, curve, room) = (hull(along, a), c, p, r);
                last += 1;
            }
            if last > end
                && let Some(b) = boxed(axis, along, cross)
            {
                (best, end) = (b, last);
            }
        }
        // Two runs overlap at their shared cut by its enclosures' rounding alone; there the
        // later one starts where the one before ends (row `PF6943`), or the sweep below lays
        // that overlap, a few ulps wide, as a box of its own and the intersector is asked on
        // it. The boxes leave out less, as above.
        runs.push(runs.last().map_or(best, |&before| met(before, best)));
        k = end;
    }
    // perf: the union laid disjoint by one sweep, about one box a run where cutting each run
    // by those before left up to three (row `SD249`).
    super::super::corner::union_of(&runs)
}

/// `next`, started where `before` ends on each axis they overlap along by rounding alone:
/// [`CUT_ROUNDING`] of the cut's size, neither box inside the other's range.
fn met(before: Extent2d, next: Extent2d) -> Extent2d {
    [0, 1].into_iter().fold(next, |next, axis| {
        let ((a, b), (c, d)) = (span(before, axis), span(next, axis));
        let thin = |lo: f64, hi: f64| lo < hi && hi - lo <= CUT_ROUNDING * lo.abs().max(hi.abs());
        let along = if a < c && b < d && thin(c, b) {
            (b, d)
        } else if c < a && d < b && thin(a, d) {
            (c, a)
        } else {
            return next;
        };
        boxed(axis, along, span(next, 1 - axis)).unwrap_or(next)
    })
}

/// A narrow tube's width for the piece with pcurve enclosure `e` and cross direction `d`,
/// from the full width `w` (module doc, "Narrow tubes"): cut to half the gap, along `d`, to
/// every other boundary piece of `others` that meets the box grown `w` across and the range of
/// `l` over it, and to [`NARROW`] times the piece's uv length. On a surface closed in `u` or
/// `v` (`periods`) each other piece is read at its moves by whole periods too, as the claims
/// read it ([`each_lift`]; row `PF6901`). Sizing only: the claims are proved at whatever width this
/// gives; `None` where the grown box cannot be formed, or where `go`, asked before each piece is
/// read and before its further moves, says no: no width is given for a walk that did not end.
// perf: row PF6901: on a closed surface only, each other piece's moves per narrowed piece.
fn narrowed(
    w: f64,
    e: Extent2d,
    d: Vec2,
    sense: f64,
    others: &[Extent2d],
    periods: [Option<f64>; 2],
    mut go: impl FnMut() -> bool,
) -> Option<f64> {
    let (du, dv) = (d.x.abs(), d.y.abs());
    let grown = Extent2d::from_bounds(
        e.x_min() - w * du,
        e.y_min() - w * dv,
        e.x_max() + w * du,
        e.y_max() + w * dv,
    )?;
    let gg = g_of(grown, d, sense);
    // How far the box may move along `d` before it meets `x` on one axis, the larger of the
    // two (apart on either axis is apart); 0 where they already meet on both.
    let gap = |x: &Extent2d| {
        let apart = |(lo, hi): (f64, f64), (xlo, xhi): (f64, f64), dk: f64| {
            let g = (xlo - hi).max(lo - xhi);
            if dk > 0.0 && g > 0.0 { g / dk } else { 0.0 }
        };
        apart(span(e, 0), span(*x, 0), du).max(apart(span(e, 1), span(*x, 1), dv))
    };
    let cut = |w: f64, x: &Extent2d| {
        let gx = g_of(*x, d, sense);
        if gx.hi >= gg.lo && gx.lo <= gg.hi && !x.are_disjoint(&grown, 0.0) {
            w.min(0.5 * gap(x))
        } else {
            w
        }
    };
    let closed = periods.iter().any(Option::is_some);
    let mut w = w;
    for x in others {
        if !go() {
            return None;
        }
        w = cut(w, x);
        if !closed {
            continue;
        }
        let lifts = each_lift(*x, grown, periods, &mut go, |x, _| {
            w = cut(w, x);
            true
        });
        match lifts {
            Lifts::Ended => return None,
            // where the grown box spans a period the claims fail at this width whatever is read
            Lifts::All | Lifts::Failed | Lifts::Refused => {}
        }
    }
    let len = e.x_length().max(e.y_length());
    let dl = du.max(dv);
    Some(if dl > 0.0 {
        w.min(NARROW * len / dl)
    } else {
        w
    })
}

/// The edge's pieces as a tube piece reads them (module doc, "Rings"): over the edge's own
/// span, or on a ring over three laps, the one before, its own and the one after, indexed
/// from the first lap's start.
struct Lapped<'a, C: Fn(usize) -> f64> {
    /// The cut's pieces in one lap.
    n: usize,
    ring: Option<&'a Ring>,
    /// The pcurve's enclosure over each piece, moved by its lap.
    encl: &'a [Extent2d],
    /// The derivative's enclosure over each piece of one lap (the same on every lap).
    jets: &'a [Vec2<Ivl>],
    /// The cut's points over the edge's span.
    cut: &'a C,
    pcurve: &'a Curve2,
}

impl<C: Fn(usize) -> f64> Lapped<'_, C> {
    /// The index of the own lap's piece `k`.
    fn home(&self, k: usize) -> usize {
        if self.ring.is_some() { self.n + k } else { k }
    }

    /// The edge parameter at the start of piece `e` (the end of the last at `e = len`), and
    /// its lap.
    fn param(&self, e: usize) -> (f64, i8) {
        let n = self.n.max(1);
        if self.ring.is_none() {
            return ((self.cut)(e), 0);
        }
        if e >= 3 * n {
            return ((self.cut)(n), 1);
        }
        let lap = match e / n {
            0 => -1,
            1 => 0,
            _ => 1,
        };
        ((self.cut)(e % n), lap)
    }

    /// The pcurve's enclosure at the start of piece `e`, moved by its lap.
    fn at(&self, e: usize) -> Point2<Ivl> {
        let (t, lap) = self.param(e);
        let p = self.pcurve.enclose_over(t, t);
        let Some(r) = self.ring.filter(|_| lap != 0) else {
            return p;
        };
        let s = f64::from(lap) * r.lap;
        let move_ivl = |x: Ivl| {
            let (a, b) = shifted((x.lo, x.hi), s);
            Ivl::new(a, b)
        };
        if r.axis == 0 {
            Point2::new(move_ivl(p.x), p.y)
        } else {
            Point2::new(p.x, move_ivl(p.y))
        }
    }

    /// Whether `e` is a joint between laps, not counting the ends of the three.
    fn joint(&self, e: usize) -> bool {
        self.ring.is_some() && e.is_multiple_of(self.n.max(1)) && e != 0 && e != self.encl.len()
    }

    /// The derivative's enclosure over piece `e`.
    fn jet(&self, e: usize) -> Option<&Vec2<Ivl>> {
        self.jets.get(e % self.n.max(1))
    }

    /// Whether `near`'s own box `i` moved by `lift` whole periods is left out of the claims
    /// for a piece whose `T` grown a piece each way is `skip`, with `joint` inside `T`: an own
    /// piece of a lap whose index lies in `skip`, or on a ring the joint box ([`Ring`], own
    /// box `n`) at `joint`.
    fn skipped(
        &self,
        i: usize,
        lift: [i64; 2],
        skip: core::ops::Range<usize>,
        joint: Option<usize>,
    ) -> bool {
        let Some(r) = self.ring else {
            return lift == [0, 0] && skip.contains(&i);
        };
        if lift.get(1 - r.axis) != Some(&0) {
            return false;
        }
        let k = lift.get(r.axis).copied().unwrap_or(0);
        let m = if r.lap > 0.0 { k } else { -k };
        let Ok(m) = usize::try_from(m + 1) else {
            return false;
        };
        if m > 2 {
            return false;
        }
        match i.cmp(&self.n) {
            core::cmp::Ordering::Less => skip.contains(&(self.n * m + i)),
            core::cmp::Ordering::Equal => joint == Some(self.n * (m + 1)),
            core::cmp::Ordering::Greater => false,
        }
    }
}

impl Tube<'_> {
    /// The cross direction at parameter `m` (module doc), scaled so its image is of unit
    /// length; `None` where the surface's first form is singular there. Point evaluation:
    /// any direction would do, the claims about it are proved.
    fn cross_at(&self, m: f64, at: Point2) -> Option<Vec2> {
        let pd = self.pcurve.enclose_jet_over(m, m).d[0];
        let pd = Vec2::new(pd.x.mid(), pd.y.mid());
        let uv = Extent2d::from_point(at)?;
        // All three axes use the same surface parts and partials.
        let form = self.surface.along_form(uv)?;
        let [ax, ay, az] = axes().map(|a| form.along(a));
        let (ax, ay, az) = (ax?, ay?, az?);
        let su = Vec3::new(ax.du.mid(), ay.du.mid(), az.du.mid());
        let sv = Vec3::new(ax.dv.mid(), ay.dv.mid(), az.dv.mid());
        let tangent = su * pd.x + sv * pd.y;
        let across = su.cross(sv).cross(tangent);
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        let (ru, rv) = (su.dot(across), sv.dot(across));
        let d = Vec2::new((g * ru - f * rv) / det, (e * rv - f * ru) / det);
        let len = (su * d.x + sv * d.y).length();
        let d = Vec2::new(d.x / len, d.y / len);
        if !(d.x.is_finite() && d.y.is_finite()) || (d.x == 0.0 && d.y == 0.0) {
            return None;
        }
        // Into the face: left of the use's direction.
        let left = self.sense * (pd.x * d.y - pd.y * d.x);
        Some(if left < 0.0 { Vec2::new(-d.x, -d.y) } else { d })
    }

    /// The edge read as a ring on the cover (module doc, "Rings"), over `span`; `None` where
    /// any condition fails, and the tube is laid as on an open edge, or where the reads of the loops'
    /// uses end on `walk`, which then says so.
    fn ring(&self, (t0, t1): (f64, f64), walk: &mut Walk<'_>) -> Option<Ring> {
        let dom = self.surface.domain();
        let periods = [dom.u.period(), dom.v.period()];
        let (a, b) = (
            self.pcurve.enclose_over(t0, t0),
            self.pcurve.enclose_over(t1, t1),
        );
        // The laps the pcurve's end lies from its start on each axis, by its rounded move.
        let laps = |q: Ivl, p: Option<f64>| match p {
            Some(p) if p > 0.0 => (q.mid() / p).round(),
            _ => 0.0,
        };
        let (lu, lv) = (laps(b.x - a.x, periods[0]), laps(b.y - a.y, periods[1]));
        let (axis, lap) = match (lu, lv) {
            (l, 0.0) if l.abs() == 1.0 => (0, l * dom.u.period()?),
            (0.0, l) if l.abs() == 1.0 => (1, l * dom.v.period()?),
            _ => return None,
        };
        let (a, b) = (uv_box(a)?, uv_box(b)?);
        let joint = b.union(moved_on(a, axis, lap)?);
        // The loop holding the use: its neighbours both uses of one seam edge, which cancel
        // on the cover, and the gap pieces at its ends inside the joint or its move back one
        // lap.
        for (li, l) in self.face.loops().enumerate() {
            let mut uses: Vec<Use<'_>> = Vec::new();
            let mut at = None;
            for u in l.uses() {
                walk.read(1)?;
                if at.is_none() && core::ptr::eq(u.record(), self.own) {
                    at = Some(uses.len());
                }
                uses.push(u);
            }
            let Some(k) = at else {
                continue;
            };
            let own = uses.get(k)?;
            if own.start().id() != own.end().id() {
                return None;
            }
            let m = uses.len();
            let (prev, next) = ((k + m - 1) % m, (k + 1) % m);
            let (pu, nu) = (uses.get(prev)?, uses.get(next)?);
            if prev == next
                || prev == k
                || pu.edge().id() != nu.edge().id()
                || pu.sense() == nu.sense()
            {
                return None;
            }
            let (
                UseGeom::Pcurve {
                    curve: pc,
                    interval: pi,
                },
                UseGeom::Pcurve {
                    curve: nc,
                    interval: ni,
                },
            ) = (pu.geom(), nu.geom())
            else {
                return None;
            };
            seam_move((pc, *pi), (nc, *ni), axis, lap.abs())?;
            let back = moved_on(joint, axis, -lap)?;
            let gap = |i: usize, j: usize| -> Option<Extent2d> {
                let [_, end] = use_ends(*uses.get(i)?);
                let [start, _] = use_ends(*uses.get(j)?);
                Some(uv_box(end)?.union(uv_box(start)?))
            };
            let held = |x: Extent2d| inside(x, joint) || inside(x, back);
            if !(held(gap(prev, k)?) && held(gap(k, next)?)) {
                return None;
            }
            return Some(Ring {
                axis,
                lap,
                joint,
                omit: (li, [prev, next], [prev, k]),
            });
        }
        None
    }

    /// The tube's pieces for the edge's cut `cuts` over `span` (module doc) and their uv
    /// boxes, made disjoint for the asks; `Ok(None)` when the tube is not taken at this cut,
    /// `Err` when the budget runs out or the stop is set.
    pub(super) fn pieces(
        &self,
        span: (f64, f64),
        cuts: Cut,
        far: &mut f64,
        kept: &mut KeptBoxes,
        walk: &mut Walk<'_>,
    ) -> Result<Option<Laid>, Spent> {
        let points = cuts.points(span);
        let n = points.len() - 1;
        let cut = |k: usize| points.get(k).copied().unwrap_or(span.1);
        // The pcurve's enclosure over each piece, and the derivative's.
        let mut encl = Vec::with_capacity(n);
        let mut jets = Vec::with_capacity(n);
        for k in 0..n {
            walk.charge(1).ok_or(Spent)?;
            let Some(e) = uv_box(self.pcurve.enclose_over(cut(k), cut(k + 1))) else {
                return Ok(None);
            };
            encl.push(e);
            jets.push(self.pcurve.enclose_jet_over(cut(k), cut(k + 1)).d[0]);
        }
        // The rest of the face's boundary as its tree reads it (scx-brep `boundary`): the
        // other uses' pcurves cut into pieces of their own, collapsed points, and the
        // straight gap pieces joining one use's end to the next one's start.
        // On a ring ("Rings") the seam uses beside the edge cancel on the cover and the gap
        // pieces at its ends lie in the joint: none of them is a piece of its own.
        let ring = self.ring(span, walk);
        if walk.ended() {
            return Err(Spent);
        }
        let omitted = |li: usize, k: usize, of: fn(&Ring) -> [usize; 2]| {
            ring.as_ref()
                .is_some_and(|r| r.omit.0 == li && of(r).contains(&k))
        };
        let mut others: Vec<Extent2d> = Vec::new();
        for (li, l) in self.face.loops().enumerate() {
            let mut ends: Vec<[Point2<Ivl>; 2]> = Vec::new();
            for u in l.uses() {
                walk.read(1).ok_or(Spent)?;
                ends.push(use_ends(u));
            }
            for (k, [_, end]) in ends.iter().enumerate() {
                walk.read(1).ok_or(Spent)?;
                let Some(&[start, _]) = ends.get((k + 1) % ends.len()) else {
                    return Ok(None);
                };
                let gap = uv_box(*end).zip(uv_box(start)).map(|(x, y)| x.union(y));
                let Some(gap) = gap else {
                    return Ok(None);
                };
                if !omitted(li, k, |r| r.omit.2) {
                    others.push(gap);
                }
            }
            for (k, u) in l.uses().enumerate() {
                walk.read(1).ok_or(Spent)?;
                if core::ptr::eq(u.record(), self.own) || omitted(li, k, |r| r.omit.1) {
                    continue;
                }
                match u.geom() {
                    UseGeom::Point(p) => others.extend(Extent2d::from_point(*p)),
                    UseGeom::Pcurve { curve, interval } => {
                        // Graded at both ends as the edge's cut is, where it meets the
                        // edge's vertices (module doc).
                        let c = cuts.both_ends().points((interval.min(), interval.max()));
                        for (&a, &b) in c.iter().zip(c.iter().skip(1)) {
                            walk.charge(1).ok_or(Spent)?;
                            let key = (self.face.id(), li, k, a.to_bits(), b.to_bits());
                            let e = *kept
                                .0
                                .entry(key)
                                .or_insert_with(|| uv_box(curve.enclose_over(a, b)));
                            let Some(e) = e else {
                                return Ok(None);
                            };
                            others.push(e);
                        }
                    }
                }
            }
        }
        let dom = self.surface.domain();
        // On a ring the pcurve's pieces over three laps (the one before, its own, the one
        // after), each moved by its lap ("Rings"), and the joint read with the own pieces.
        // perf: on a ring only, three moved boxes a piece and one more own box in the grid
        // (row PF2838); off a ring the pieces are read as before, borrowed.
        let (laps, own_boxes): (Cow<'_, [Extent2d]>, Cow<'_, [Extent2d]>) = match &ring {
            Some(r) => {
                let mut x = Vec::with_capacity(3 * n);
                for m in [-1.0, 0.0, 1.0] {
                    for e in &encl {
                        let Some(b) = moved_on(*e, r.axis, m * r.lap) else {
                            return Ok(None);
                        };
                        x.push(b);
                    }
                }
                let mut own = encl.clone();
                own.push(r.joint);
                (Cow::Owned(x), Cow::Owned(own))
            }
            None => (Cow::Borrowed(&encl[..]), Cow::Borrowed(&encl[..])),
        };
        let periods = [dom.u.period(), dom.v.period()];
        let near = Near::new(&own_boxes, &others, periods, |n| walk.read(n).is_some());
        let near = near.ok_or(Spent)?;
        let lapped = Lapped {
            n,
            ring: ring.as_ref(),
            encl: &laps,
            jets: &jets,
            cut: &cut,
            pcurve: self.pcurve,
        };
        // Nearby outside probes halve many of the same pcurve spans.
        // Share their enclosures only for this face and cut. Each piece
        // still checks its own point and pays the same charge.
        let mut sides = self.face.cell_sides();
        let mut kept: Vec<Option<(Piece, Extent2d)>> = Vec::with_capacity(n);
        for k in 0..n {
            walk.charge(1).ok_or(Spent)?;
            kept.push(self.piece(k, &lapped, &others, &near, far, &mut sides, walk));
            if walk.ended() {
                return Err(Spent);
            }
        }
        let first = kept.iter().position(Option::is_some);
        let last = kept.iter().rposition(Option::is_some);
        let (Some(first), Some(last)) = (first, last) else {
            return Ok(None);
        };
        // At most a share of the even cut's pieces at each end (graded pieces inside it).
        let (lo, hi) = cuts.run_ends(span, cuts.n().div_ceil(END_RUN));
        if cut(first) > lo
            || cut(last + 1) < hi
            || kept
                .get(first..=last)
                .is_none_or(|k| k.iter().any(Option::is_none))
        {
            return Ok(None);
        }
        let mut pieces = Vec::with_capacity(last + 1 - first);
        let mut laid = Vec::with_capacity(last + 1 - first);
        for (k, kept) in kept.into_iter().enumerate() {
            if let (Some((p, b)), Some(&e)) = (kept, encl.get(k)) {
                laid.push((b, e));
                pieces.push(p);
            }
        }
        Ok(Some((pieces, laid)))
    }

    /// Piece `k`'s proof data and box (module doc); `None` when a claim fails, or where the reads of
    /// the boundary's boxes end on `walk`, which then says so.
    #[allow(clippy::too_many_arguments)]
    fn piece<C: Fn(usize) -> f64>(
        &self,
        k: usize,
        own: &Lapped<'_, C>,
        others: &[Extent2d],
        near: &Near,
        far: &mut f64,
        sides: &mut scx_brep::CellSides<'_>,
        walk: &mut Walk<'_>,
    ) -> Option<(Piece, Extent2d)> {
        let cut = own.cut;
        let mid = 0.5 * (cut(k) + cut(k + 1));
        let m = self.pcurve.point(mid);
        let d = self.cross_at(mid, m)?;
        // The band's width along `d`, cut to the widest share of the face's box.
        let mut w = self.reach;
        if d.x != 0.0 {
            w = w.min(WIDEST * self.bx.x_length() / d.x.abs());
        }
        if d.y != 0.0 {
            w = w.min(WIDEST * self.bx.y_length() / d.y.abs());
        }
        let w = w * (1.0 - 8.0 * f64::EPSILON);
        let ke = own.home(k);
        let e = *own.encl.get(ke)?;
        // The box's hull of the oblique strip reaches `2 w |d_u d_v|` further along `l` than
        // the piece: kept within the piece's own reach along it, so `T` stays a few pieces.
        let reach_l = g_of(e, d, self.sense);
        let skew = 2.0 * (d.x * d.y).abs();
        let w = if skew > 0.0 {
            w.min((reach_l.hi - reach_l.lo) / skew)
        } else {
            w
        };
        let w = if self.narrow {
            {
                let dom = self.surface.domain();
                let periods = [dom.u.period(), dom.v.period()];
                let go = || walk.read(1).is_some();
                narrowed(w, e, d, self.sense, others, periods, go)?
            }
        } else {
            w
        };
        // Both sides of the pcurve: the far side holds no face point (module doc).
        let shift = |t: f64| {
            Extent2d::from_bounds(
                e.x_min() + t * d.x,
                e.y_min() + t * d.y,
                e.x_max() + t * d.x,
                e.y_max() + t * d.y,
            )
        };
        let b = shift(w)?.union(shift(-w)?);
        let gb = g_of(b, d, self.sense);
        let g =
            |p: Point2<Ivl>| (p.x * Ivl::from(d.y) - p.y * Ivl::from(d.x)) * Ivl::from(self.sense);
        // `T` = pieces `lo..hi`, grown a piece at a time on the side that falls short, and on
        // a ring past a joint it would end at ("Rings").
        let (mut lo, mut hi) = (ke, ke + 1);
        let len = own.encl.len();
        loop {
            let low_ok = !own.joint(lo) && g(own.at(lo)).hi < gb.lo;
            let high_ok = !own.joint(hi) && gb.hi < g(own.at(hi)).lo;
            if low_ok && high_ok {
                break;
            }
            if (!low_ok && lo == 0) || (!high_ok && hi == len) {
                return None;
            }
            if !low_ok {
                lo -= 1;
            }
            if !high_ok {
                hi += 1;
            }
        }
        // `g` strictly increasing over `T` and a piece past each end: its least rate, and the
        // pcurve's greatest speed, there.
        let (lo1, hi1) = (lo.saturating_sub(1), (hi + 1).min(len));
        let (mut least, mut fastest) = (f64::INFINITY, 0.0_f64);
        for j in lo1..hi1 {
            let p = own.jet(j)?;
            let c = (p.x * Ivl::from(d.y) - p.y * Ivl::from(d.x)) * Ivl::from(self.sense);
            if c.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return None;
            }
            least = least.min(c.lo);
            fastest = fastest.max((p.x * p.x + p.y * p.y).sqrt().hi);
        }
        // `H`: the box and the pcurve over `T`, and on a ring the zone about a joint inside
        // `T` (at most one): the joint, grown by how far the pcurve runs from it while `g`
        // stays within the joint's range ("Rings").
        let h = own.encl.get(lo..hi)?.iter().fold(b, |h, x| h.union(*x));
        let mut joints = (lo + 1..hi).filter(|&j| own.joint(j));
        let joint = joints.next();
        if joints.next().is_some() {
            return None;
        }
        let zone = match (joint, own.ring) {
            (Some(j), Some(r)) => {
                let m = f64::from(i32::try_from(j / own.n).ok()? - 2);
                let z = moved_on(r.joint, r.axis, m * r.lap)?;
                let gz = g_of(z, d, self.sense);
                let rho = (Ivl::from(fastest) * (Ivl::from(gz.hi) - Ivl::from(gz.lo))
                    / Ivl::from(least))
                .hi;
                let (rho, lo_u, lo_v, hi_u, hi_v) = (
                    Ivl::from(rho),
                    Ivl::from(z.x_min()),
                    Ivl::from(z.y_min()),
                    Ivl::from(z.x_max()),
                    Ivl::from(z.y_max()),
                );
                Some(Extent2d::from_bounds(
                    (lo_u - rho).lo,
                    (lo_v - rho).lo,
                    (hi_u + rho).hi,
                    (hi_v + rho).hi,
                )?)
            }
            (Some(_), None) => return None,
            (None, _) => None,
        };
        let h = zone.map_or(h, |z| h.union(z));
        // No other piece of the boundary meets a segment (module doc): the edge's own pieces
        // outside `lo1..hi1` and the rest, and on a closed surface the lifts of the whole
        // boundary by whole periods, the pcurve's own pieces in `T` included ("Closed
        // surfaces"); on a ring the own pieces of the laps in `lo1..hi1` and the joint inside
        // `T` left out ("Rings"). Read through the grid of `near`: only the boxes that can
        // meet `H`.
        let clear = |x: &Extent2d| {
            let gx = g_of(*x, d, self.sense);
            x.are_disjoint(&h, 0.0) || gx.hi < gb.lo || gx.lo > gb.hi
        };
        let skip = |i: usize, lift: [i64; 2]| own.skipped(i, lift, lo1..hi1, joint);
        if !near.all_clear(h, || walk.read(1).is_some(), skip, clear) {
            return None;
        }
        // The face's own point test agrees that the far side holds no face point.
        let off = Point2::new(m.x - 0.5 * w * d.x, m.y - 0.5 * w * d.y);
        if sides.side_of_point(off) != Some(scx_brep::UvSide::Outside) {
            return None;
        }
        // The partial into the band over `H`, and the piece's box in space.
        let form = self.surface.along_form(h)?;
        let mut across = [Ivl::from(0.0); 3];
        for (a, axis) in across.iter_mut().zip(axes()) {
            let s = form.along(axis)?;
            *a = s.du * Ivl::from(d.x) + s.dv * Ivl::from(d.y);
        }
        let bx = self.surface.box_over(b)?;
        for c in [bx.min(), bx.max()] {
            *far = far.max(c.x.abs()).max(c.y.abs()).max(c.z.abs());
        }
        // A face point beside a joint lies within the zone's reach of the joint's image
        // ("Rings"): that much in space, from the speeds over `H`.
        // perf: one speed bound over `H` a piece whose `T` holds a joint (row PF2838).
        let slack = match zone {
            None => 0.0,
            Some(z) => {
                let [su, sv] = super::speeds(self.surface, h)?;
                let side = |a: f64, b: f64| Ivl::from(b) - Ivl::from(a);
                (side(z.x_min(), z.x_max()) * Ivl::from(su)
                    + side(z.y_min(), z.y_max()) * Ivl::from(sv))
                .hi
            }
        };
        let ((t0, l0), (t1, l1)) = (own.param(lo), own.param(hi));
        Some((
            Piece {
                bx,
                across: Some(Vec3::new(across[0], across[1], across[2])),
                t: (t0, t1),
                laps: [l0, l1],
                own: (cut(k), cut(k + 1)),
                slack,
                uv: b,
            },
            b,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn b(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
    }

    fn left_of(x: Extent2d, holes: &[Extent2d]) -> Vec<Extent2d> {
        holes.iter().fold(vec![x], |left, &h| {
            left.into_iter()
                .flat_map(|y| super::super::super::corner::less(y, h))
                .collect()
        })
    }

    /// On a surface closed in `u` with period 1 (row PF1541), a boundary piece beside
    /// `u = 1` lies a period from a tube piece's hull `H` beside `u = 0`: its lift by `-1`
    /// meets `H` and is checked; a piece in the middle has no lift meeting it, and `H` that
    /// spans a period is not taken. With no closed axis there is no lift.
    #[test]
    fn a_boundary_piece_a_period_away_is_lifted_onto_the_tube() {
        let h = b(-0.01, 0.4, 0.02, 0.6);
        let near = b(0.995, 0.45, 1.005, 0.55);
        let lifted = lifts(near, h, [Some(1.0), None]).unwrap_or_default();
        assert_eq!(lifted.len(), 1, "{lifted:?}");
        assert!(lifted[0].0.x_min() <= -0.005 && lifted[0].0.x_max() >= 0.005);
        assert_eq!(lifted[0].1, [-1, 0]);
        let middle = b(0.4, 0.45, 0.6, 0.55);
        assert!(lifts(middle, h, [Some(1.0), None]).is_some_and(|l| l.is_empty()));
        assert!(lifts(near, b(-0.5, 0.4, 0.6, 0.6), [Some(1.0), None]).is_none());
        assert!(lifts(near, h, [None, None]).is_some_and(|l| l.is_empty()));
    }

    /// Rows PF2838, PF2890: a seam's two uses cancel on the cover only as moves of each other
    /// by the period along the closed axis, each stored value to within an ulp: lines with one
    /// direction, over one interval, unmoved across the axis. A round's seam at `pi / 2` and
    /// `5 pi / 2`, each rounded, and a pair one ulp past that, cancel; two ulps past, or a move
    /// a tenth off the period, do not.
    #[test]
    fn seam_uses_are_moves_of_each_other_by_the_period_to_an_ulp() {
        let line = |u: f64, v: f64| {
            Curve2::Line(
                scx_curve::Line2::new(Point2::new(u, v), Vec2::new(0.0, 12.0))
                    .unwrap_or_else(|_| unreachable!()),
            )
        };
        let i = Extent1d::new(0.0, 0.563).unwrap_or_else(|| unreachable!());
        let p = 31.415_926_535_897_93;
        let (a, b) = (line(0.0, 0.0), line(p, 0.0));
        assert_eq!(seam_move((&a, i), (&b, i), 0, p), Some(p));
        assert_eq!(seam_move((&b, i), (&a, i), 0, p), Some(-p));
        // Moved across the axis too, over another interval, or a tenth off the period.
        assert_eq!(seam_move((&a, i), (&line(p, 1e-15), i), 0, p), None);
        let j = Extent1d::new(0.0, 0.5).unwrap_or_else(|| unreachable!());
        assert_eq!(seam_move((&a, i), (&b, j), 0, p), None);
        assert_eq!(seam_move((&line(0.1, 0.0), i), (&b, i), 0, p), None);
        // A round's seam, each use rounded on its own: not an exact move of the other.
        let turn = core::f64::consts::TAU;
        let (lo, hi) = (1.570_796_326_794_896_1, 7.853_981_633_974_483);
        let (d, err) = eft::two_sum(hi, -lo);
        assert!(err != 0.0 || d != turn);
        let at = |u: f64| line(u, 0.0);
        assert_eq!(seam_move((&at(lo), i), (&at(hi), i), 0, turn), Some(turn));
        assert_eq!(seam_move((&at(hi), i), (&at(lo), i), 0, turn), Some(-turn));
        // One ulp past either way, and two.
        let (up, down) = (hi.next_up(), hi.next_down());
        assert_eq!(seam_move((&at(lo), i), (&at(up), i), 0, turn), Some(turn));
        assert_eq!(seam_move((&at(lo), i), (&at(down), i), 0, turn), Some(turn));
        assert_eq!(
            seam_move((&at(lo), i), (&at(up.next_up()), i), 0, turn),
            None
        );
    }

    /// Row PF2838: a ring's pieces over three laps. Parameters carry their lap, the joints
    /// lie between the laps (not at the three laps' ends), and an own box lifted by whole
    /// periods is left out where its lap's index is in the range given; the joint box only
    /// at the joint inside `T`. Off a ring only the unmoved own pieces are.
    #[test]
    fn a_rings_pieces_are_read_over_three_laps() {
        let n = 4;
        let points = [3.0, 4.5, 6.0, 7.5, 9.0];
        let cut = |k: usize| points.get(k).copied().unwrap_or(9.0);
        let pcurve = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0))
                .unwrap_or_else(|_| unreachable!()),
        );
        let encl = vec![b(0.0, 0.0, 1.0, 1.0); 3 * n];
        let jets = vec![Vec2::new(Ivl::from(1.0), Ivl::from(0.0)); n];
        let ring = Ring {
            axis: 0,
            lap: -6.0,
            joint: b(0.0, 0.0, 1.0, 1.0),
            omit: (0, [0, 1], [0, 1]),
        };
        let lapped = Lapped {
            n,
            ring: Some(&ring),
            encl: &encl,
            jets: &jets,
            cut: &cut,
            pcurve: &pcurve,
        };
        assert_eq!(lapped.home(1), 5);
        assert_eq!(lapped.param(0), (3.0, -1));
        assert_eq!(lapped.param(5), (4.5, 0));
        assert_eq!(lapped.param(8), (3.0, 1));
        assert_eq!(lapped.param(12), (9.0, 1));
        // The lap after moves by `lap` (here -6 on u): the start of piece 9 is at 4.5 - 6.
        let at = lapped.at(9);
        assert!(at.x.lo <= 4.5 - 6.0 && 4.5 - 6.0 <= at.x.hi, "{at:?}");
        assert!(lapped.joint(4) && lapped.joint(8));
        assert!(!lapped.joint(0) && !lapped.joint(12) && !lapped.joint(5));
        // Own piece 3 lifted by +1 period is the lap before (the lap moves by -P): index 3.
        assert!(lapped.skipped(3, [1, 0], 2..6, None));
        assert!(!lapped.skipped(3, [-1, 0], 2..6, None));
        assert!(lapped.skipped(3, [-1, 0], 10..12, None));
        assert!(lapped.skipped(1, [0, 0], 4..6, None));
        assert!(!lapped.skipped(1, [0, 1], 4..6, None));
        // The joint box: at 8 unmoved, at 4 lifted a period.
        assert!(lapped.skipped(n, [0, 0], 0..12, Some(8)));
        assert!(lapped.skipped(n, [1, 0], 0..12, Some(4)));
        assert!(!lapped.skipped(n, [0, 0], 0..12, None));
        let open = Lapped {
            ring: None,
            encl: encl.get(..n).unwrap_or_default(),
            ..lapped
        };
        assert_eq!(open.param(2), (6.0, 0));
        assert!(!open.joint(2));
        assert!(open.skipped(1, [0, 0], 0..2, None));
        assert!(!open.skipped(1, [1, 0], 0..2, None));
    }

    /// A narrow tube's width (row PF2563): cut to half the gap along `d` to a boundary piece
    /// beside the piece, ignoring one off `l`'s range over the grown box, and to `NARROW`
    /// times the piece's uv length; never past the full width.
    #[test]
    fn a_narrow_tube_clears_the_boundary_beside_it_and_shrinks_with_its_piece() {
        const OPEN: [Option<f64>; 2] = [None; 2];
        let (d, w) = (Vec2::new(0.0, 1.0), 1.0);
        let e = b(0.0, 0.0, 0.01, 0.001);
        let cap = NARROW * 0.01;
        let near = |x: Option<f64>| x.is_some_and(|x| (x - 0.0245).abs() < 1e-12);
        // Alone: the cap from the piece's length.
        assert_eq!(narrowed(w, e, d, 1.0, &[], OPEN, || true), Some(cap));
        // Beside the piece across `d`, 0.049 away: half that.
        let beside = b(0.0, 0.05, 0.01, 0.06);
        assert!(near(narrowed(w, e, d, 1.0, &[beside], OPEN, || true)));
        // Off `l`'s range over the grown box (further along the pcurve): not read.
        let along = b(2.0, 0.05, 3.0, 0.06);
        assert_eq!(narrowed(w, e, d, 1.0, &[along], OPEN, || true), Some(cap));
        // Across a period of `v` (row PF6901): the piece stored 0.951 below reads 0.049 above.
        let across = b(0.0, -0.95, 0.01, -0.94);
        assert_eq!(narrowed(w, e, d, 1.0, &[across], OPEN, || true), Some(cap));
        let closed = [None, Some(1.0)];
        assert!(near(narrowed(
            0.4 * w,
            e,
            d,
            1.0,
            &[across],
            closed,
            || true
        )));
        // A full width under both stays.
        assert_eq!(
            narrowed(0.01, e, d, 1.0, &[beside, along], OPEN, || true),
            Some(0.01)
        );
    }

    /// A tube's boxes along a sloped pcurve (row PF1617) merge into a few for the asks: each
    /// inside the union of the pieces' boxes, disjoint, and holding the pcurve.
    #[test]
    fn a_tubes_boxes_merge_into_a_few_inside_their_union() {
        // Pieces along `v = u / 10`, one long, enclosures 0.1 high, bands 1 each side.
        let laid: Vec<_> = (0..16)
            .map(|k| {
                let (x, y) = (f64::from(k), 0.1 * f64::from(k));
                (b(x, y - 1.0, x + 1.0, y + 1.1), b(x, y, x + 1.0, y + 0.1))
            })
            .collect();
        let pieces: Vec<_> = laid.iter().map(|l| l.0).collect();
        let m = merged(&laid);
        assert!((2..=4).contains(&m.len()), "{m:?}");
        for x in &m {
            assert!(left_of(*x, &pieces).is_empty(), "{x:?} outside the pieces");
        }
        for (i, x) in m.iter().enumerate() {
            for y in m.iter().skip(i + 1) {
                assert!(
                    x.intersect(*y)
                        .is_none_or(|z| z.x_length() * z.y_length() == 0.0)
                );
            }
        }
        for (_, e) in &laid {
            assert!(left_of(*e, &m).is_empty(), "{e:?} not held");
        }
        // A run of one piece is its own box.
        assert_eq!(merged(laid.get(..1).unwrap_or_default()).len(), 1);
    }

    /// Row `PF6943`: enclosures overlapping by an ulp at their shared cut lay no box that wide.
    #[test]
    fn boxes_overlapping_by_rounding_meet_at_one_value() {
        let r = 4.0 * f64::EPSILON;
        for turned in [false, true] {
            let laid: Vec<_> = (1..9)
                .map(|k| {
                    let (x, y) = (f64::from(k), f64::from(k));
                    let (e, c) = ([x - r, x + 1.0 + r], [y, y + 1.0]);
                    let put = |g: f64| {
                        if turned {
                            b(c[0] - g, e[0], c[1] + g, e[1])
                        } else {
                            b(e[0], c[0] - g, e[1], c[1] + g)
                        }
                    };
                    (put(0.5), put(0.0))
                })
                .collect();
            let m = merged(&laid);
            assert!(m.len() > 1, "{m:?}");
            for x in &m {
                assert!(x.x_length().min(x.y_length()) > 0.1, "{x:?}");
            }
            for (_, e) in &laid {
                for left in left_of(*e, &m) {
                    assert!(left.x_length().min(left.y_length()) <= 4.0 * r, "{left:?}");
                }
            }
        }
    }
}
