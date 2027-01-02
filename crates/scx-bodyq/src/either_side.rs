// Written for solidcorex. Apache-2.0.
//! [`meet_at_rims_on_a_plane`]: whether two curved faces lie on either side of a plane, so that
//! they meet nowhere but where the rims of both run along it.
//!
//! Two runs of a sweep cut at a mitre, or two halves of a body cut by one plane, have such faces.
//! Their surfaces run on past the plane and cross there, and beside it: two tubes of one radius
//! round arcs of opposite bend, which meet at a corner of `t` radians, cross again
//! `2 t / (1 / R1 + 1 / R2)` from the joint and touch at the top and the bottom of both crossings.
//! At a small corner these places are too near each other to be told apart, though no point of
//! either face is there. The faces are bounded, and the plane between them says so at once.
//!
//! **The proof.** Let `h` be the height over the plane, the first face on or below it.
//! - *The rim.* `h` is at most `e` on the face's rim: each edge's curve by its own enclosed
//!   heights ([`Curve::heights_over`](scx_curve::Curve::heights_over)), and the pcurve's image,
//!   where the face ends, by its certified distance from the curve
//!   ([`scx_surface::pcurve_edge_gap`]). No record is read.
//! - *The climb.* Over the face's uv box, wherever the surface is not proved lower than `-e'`
//!   (`e'` the other face's `e`), its height climbs by at least `c` a unit of length in some
//!   direction. So `h` has no greatest value inside the face, and is at most `e` on all of it.
//! - A common point lies at a height `h` with `-e' <= h <= e`. From there the way up the first face
//!   climbs `c` a unit of length and cannot pass `e`, so it ends at that face's rim within
//!   `(e - h) / c`; the way down the other ends at its rim within `(h + e') / c`. The nearer of the
//!   two rims is within half the sum, `(e + e') / (2 c)`, and the edge there within that and the
//!   largest distance `g` of a pcurve's image from its edge: the way ends at the image.
//!
//! What is not proved is not told.
//!
//! Where the rims the two share stand further off every plane than that takes, a surface through the rims
//! takes the plane's place, and what they stand off is not in the bound ([`over_rim`]). It is asked only
//! by [`meet_at_rims_on_a_plane`], and only of faces that share an edge of one body. Which of the two is told from the rims' heights, before either.
//!
//! **The order.** The heights and a few points of the rims are read first, and the climb is asked for the
//! least that they leave: a wall that stands flat on the plane at one of them, as a round's does along its
//! rail, is told by that alone. For [`rims_show`] what the caller knows comes next: most pairs have none of
//! it. Only then are the images measured, which costs most, and the climb is asked for what they need. Each
//! earlier step is part of the last one, so it turns down nothing that would be proved.
//!
//! **How far out.** The heights and the distances are read from the coordinates, and far from the
//! origin those are rounded by more than they are asked to: a distance is then never told as finely,
//! however often its edge is halved. `4_194_304` mm out it was told to 2.7e-6 mm and asked to 1.6e-7.
//! Such faces are not read at all ([`TOLD`]), and all that is read of two has a limit of its own
//! ([`MOST_WORK`]).
//!
//! **How near.** The edges of both rims must lie on the plane within the reach asked for, and the climb
//! is asked to be `s / (2 (reach - g))` at least, `s = e + e'`, so a common point is within the reach of
//! the nearer rim. That is all [`meet_at_rims_on_a_plane`] tells, and enough for one who asks how deep in
//! both faces a common point can be.
//!
//! **What the rims alone show.** It is not enough for one who reads the rims in place of the crossing.
//! Two walls that lap over each other cross along a line from the one's rim to the other's, and beside
//! rims that run nearly side by side that line can be many times as long as the lap: two leaning
//! cylinders that lapped by 3e-6 crossed over 3e-5. It is so at any lap, and a lap no larger than the
//! coordinates' rounding says nothing by itself. [`rims_show`] asks for one of these:
//! - *The rim runs along the wall* ([`RimsShow::Along`]). Every edge of a rim that comes near the plane lies
//!   within [`TOGETHER`] of the reach of the other face's surface over its whole length, as at the corner
//!   of a sweep too small to be cut, and the caller found it on that face at both ends and between them.
//!   Where two such stretches leave a gap, as at a seam of the other face, the edge goes on beside the
//!   surface there, and the way over the gap is taken off the reach that the climb may use. So a common
//!   point is within the reach of a place that was found. The face's other edges are farther from the
//!   plane, and cut nothing there.
//!   Two tori at a mitre whose rims stand too far off the plane for that, by the full reach or so far that
//!   part of a rim is past the end of the other face, can instead use [`tube_ends`]. Both
//!   circles must still lie along the opposite surfaces throughout. Their spans on the faces
//!   need only cover the arcs reachable from a common point, as [`covers_cap`] checks.
//! - *One cut* ([`RimsShow::ByCut`]). The caller made both rims by one cut, and names the two faces it left.
//!   Every edge near the plane bounds the one of them, or ends on an edge that does, and its curve stands
//!   on its own side of the plane as far as the coordinates tell it ([`TOLD`]). Two faces that end on one
//!   plane, one under it and one over it, have no point in common but where the rims have it, a contact
//!   of an edge with an edge. So there is no crossing beyond what the rims are known to. It is no proof of
//!   none on the stored images: those leave the plane by up to `g`, and the surfaces may cross between
//!   them. Whoever takes it owes that.
//!
//! **Which faces.** Cylinders, cones, spheres and tori, which are smooth where both partials are
//! not zero. The planes tried are those of the plane faces across the rims of the two, and those
//! that the curved edges the two share lie in.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceId, Use, UseGeom, UvSide};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Aim, GapError, Short, Surface};

use crate::error::BodyqError;

mod over_rim;

/// The most cells of one face's uv box the climb is read over. A torus of up to half a turn takes a
/// few dozen; a face that needs more is not proved.
const MOST_CELLS: u32 = 512;

/// The most climb asked for: that of a wall that leaves the plane nearly squarely. Two rims that need
/// more can still be read by resolving the distance into two components ([`tube_ends`]).
const SQUARE: f64 = 0.9;

/// How near a rim must be to the surface it runs along, as a share of the reach: half, so that the edge
/// is read as lying on it with room for how finely that is read.
const TOGETHER: f64 = 0.5;

/// How finely a rim's heights and a pcurve's distance from its edge are read: this share of the
/// distance asked for.
const FINE: f64 = 1.0 / 64.0;

/// How finely the distance of a pcurve from its edge can be told at all: this many roundings of the
/// largest coordinate. The search stood still at 2,900 to 3,000 of them, 1e6 and 4e6 mm out.
const TOLD: f64 = 4096.0;

/// The most work on one pair of faces, in the units of [`Budget`]: past it nothing is proved. The walls
/// of a sweep at a corner took 324 to 597.
const MOST_WORK: u64 = 10_000;

/// The part of [`MOST_WORK`] that reading whether the rims lie along the other face may take.
const ALONG_WORK: u64 = MOST_WORK / 2;

/// Rounding of a height read from coordinates of size one: a few products and sums of doubles.
const ROUND: f64 = 64.0 * f64::EPSILON;

/// A plane by a point of it and its normal.
type Level = (Point3, UnitVec3);

/// A bound on the distance of a common point from the nearer rim, and why the rims show it where that was
/// asked.
type Near = (f64, Option<RimsShow>);

/// A bound on the distance from a common point of `a` and `b` to the nearer of their two rims, `reach` at
/// most, where the faces are proved to lie on either side of a plane that both rims lie on within `reach`,
/// or of a surface near a plane through the rim they share ([module](self)). A rim is its edges' curves.
///
/// Faces that only touch there are not told from faces that share a rim, nor from faces that lap over
/// each other by less than `reach`. The rims need not show where those cross
/// ([`rims_show`]). `None` where nothing is proved, and for other kinds of surface.
///
/// perf: for each plane tried a few points of each rim, up to the first two on either side of it, and
/// for the one the rims lie either side of, the heights and the distance from its pcurve of each edge
/// of the two and up to [`MOST_CELLS`] cells of each face, one unit a cell and an edge each time;
/// [`MOST_WORK`] units in all.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] where `budget` has less left than is needed, and
/// [`BodyqError::Cancelled`].
pub fn meet_at_rims_on_a_plane(
    a: Face<'_>,
    b: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let near = asked([a, b], reach, None, budget, stop)?;
    Ok(near.map(|(near, _)| near))
}

/// Why the rims of two faces show every place where the faces meet ([`rims_show`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RimsShow {
    /// Each near edge runs along the opposite surface throughout, with spans on the face
    /// close enough to every common point.
    Along,
    /// Both rims were made by one cut, as the caller says. Not proved on the pcurves' images: a result
    /// that rests on it owes that.
    ByCut,
}

/// What the caller of [`rims_show`] knows of the two faces.
#[derive(Clone, Copy)]
pub struct RimsKnown<'k> {
    /// Pairs of plane faces, one at the first face and one at the second, that one plane's cut left. Known
    /// from how they were made, never read from where they lie.
    pub cuts: &'k [[FaceId; 2]],
    /// Where an edge of the first face (0) or the second (1) was found to lie on the other face, from the
    /// one end to the other.
    pub lies: EdgeLies<'k>,
}

/// Asked of an edge of the first face (0) or the second (1): a bound on how far any place of it is from
/// a place where it was found to lie on the other face, `None` where it was not found to at both ends or
/// not at all. What it reads is charged, and the stop asked.
pub type EdgeLies<'k> =
    &'k dyn Fn(usize, Edge<'_>, &mut Budget, &Stop) -> Result<Option<f64>, BodyqError>;

/// Whether [`rims_show`] and [`meet_at_rims_on_a_plane`] read faces of `surface` at all.
#[must_use]
pub const fn reads_rims_on(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    )
}

/// Whether [`meet_at_rims_on_a_plane`] holds within `reach` and the contacts of either rim's edges with
/// the other face, read to `reach`, show every common point, and why: whoever has those needs no crossing
/// of the two surfaces ([module](self), "What the rims alone show"). `None` where neither is so.
///
/// perf: as there, and the distance of each edge near the plane from the other face's surface where all of
/// them lie on the other face; [`MOST_WORK`] units in all.
///
/// # Errors
///
/// As [`meet_at_rims_on_a_plane`].
pub fn rims_show(
    a: Face<'_>,
    b: Face<'_>,
    reach: f64,
    known: RimsKnown<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RimsShow>, BodyqError> {
    rims_show_with_span(a, b, reach, known, &|_, _| None, budget, stop)
}

/// An overlap span of the edge with the opposite face's surface, indexed as in [`EdgeLies`]: each
/// point the edge and that face have in common is within the reach of a point on it. The whole
/// span is not proved to be inside the face's trims. A closed edge's interval may run through its
/// seam. Read from an index, in one work unit.
pub type SpanOf<'a> = &'a dyn Fn(usize, EdgeId) -> Option<[f64; 2]>;

/// [`rims_show`] with the span of a circular rim on the other wall, where one is known.
/// A sampled stretch is not a span.
///
/// # Errors
///
/// As [`rims_show`].
pub fn rims_show_with_span(
    a: Face<'_>,
    b: Face<'_>,
    reach: f64,
    known: RimsKnown<'_>,
    span: SpanOf<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RimsShow>, BodyqError> {
    let near = asked([a, b], reach, Some((known, span)), budget, stop)?;
    Ok(near.and_then(|(near, shown)| shown.filter(|_| near <= reach)))
}

/// All rims of `f` in its surface's own parameters, each with the stretch of it used. `None` where one is no
/// curve there: a lone vertex in the face, or a pole. In time linear in the face's uses.
#[must_use]
pub fn rims_as_drawn(f: Face<'_>) -> Option<Vec<(&Curve2, Extent1d)>> {
    f.loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| match u.geom() {
            UseGeom::Pcurve { curve, interval } => Some((curve, *interval)),
            UseGeom::Point(_) => None,
        })
        .collect()
}

/// The nearness of two faces, and with `known` what their rims show, with [`MOST_WORK`] units at most.
fn asked(
    faces: [Face<'_>; 2],
    reach: f64,
    known: Option<(RimsKnown<'_>, SpanOf<'_>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Near>, BodyqError> {
    if !(faces.into_iter().all(|f| reads_rims_on(f.surface())) && reach.is_finite() && reach > 0.0)
    {
        return Ok(None);
    }
    let mut own = budget.part(MOST_WORK);
    let near = on_either_side(faces, reach, known, &mut own, stop);
    settled(near, &own, budget)
}

/// The `answer` of a proof on `own`, a part of what `budget` has left, booked on `budget`. Where the limit of
/// `own` alone ended it there is none, and no more than that limit is booked: the charge that failed may be for
/// many units, and nothing was read for it. Where `budget` had no more to give, it has run out.
fn settled<T>(
    answer: Result<Option<T>, BodyqError>,
    own: &Budget,
    budget: &mut Budget,
) -> Result<Option<T>, BodyqError> {
    let paid = budget.charge(own.charged().min(own.limit()));
    match answer {
        Err(e @ BodyqError::Cancelled) => Err(e),
        answer => {
            paid?;
            match answer {
                Err(BodyqError::Exhausted { .. }) => Ok(None),
                answer => answer,
            }
        }
    }
}

/// [`asked`] of two faces that are read, on a budget of its own.
fn on_either_side(
    [a, b]: [Face<'_>; 2],
    reach: f64,
    known: Option<(RimsKnown<'_>, SpanOf<'_>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Near>, BodyqError> {
    // no finer than the coordinates tell it, and the surfaces say so of most before a rim is read
    let told_at = |far: f64| Some(far * f64::EPSILON * TOLD).filter(|&t| t <= reach * FINE);
    for face in [a, b] {
        one_read(budget, stop)?;
        if origin(face).and_then(|o| told_at(largest(o))).is_none() {
            return Ok(None);
        }
    }
    let (on_a, on_b) = (rim(a, budget, stop)?, rim(b, budget, stop)?);
    let (on_a, on_b) = (on_a.as_slice(), on_b.as_slice());
    let mut told = 0.0_f64;
    for (face, rim) in [(a, on_a), (b, on_b)] {
        let far = farthest(face, rim, budget, stop)?;
        let Some(here) = far.and_then(told_at) else {
            return Ok(None);
        };
        told = told.max(here);
    }
    // the planes beside a rim the two share that the rims stand too far off for the proof with a plane
    let mut beside = Vec::new();
    for ((o, n), of_shared) in levels(b, on_a, on_b, budget, stop)? {
        let mut off = |told_off: bool| {
            if told_off && of_shared && known.is_none() {
                beside.push((o, n));
            }
        };
        let Some([a_lo, a_hi]) = seen(on_a, (o, n), reach, budget, stop)? else {
            off(true);
            continue;
        };
        let Some([b_lo, b_hi]) = seen(on_b, (o, n), reach, budget, stop)? else {
            off(true);
            continue;
        };
        // which of the two is the lower one, by a few points of the rims
        let up = if a_hi <= reach && b_lo >= -reach {
            n
        } else if a_lo >= -reach && b_hi <= reach {
            -n
        } else {
            continue;
        };
        let Some(low_a) = rim_low((a, on_a), (o, up), (reach, told), budget, stop)? else {
            off(true);
            continue;
        };
        let Some(low_b) = rim_low((b, on_b), (o, -up), (reach, told), budget, stop)? else {
            off(true);
            continue;
        };
        let least = least_climb([&low_a, &low_b], reach);
        off(least > SQUARE);
        let sides = [(a, low_a, up), (b, low_b, -up)];
        let near = parted(sides, o, (reach, least), known, budget, stop)?;
        if near.is_some() {
            return Ok(near);
        }
    }
    if beside.is_empty() {
        return Ok(None);
    }
    // ids of two bodies can be equal: only here is it told that they share an edge
    let Some(rims) = over_rim::Rims::of(on_a, on_b, budget, stop)? else {
        return Ok(None);
    };
    let sides = [(a, on_a), (b, on_b)];
    for level in beside {
        if over_rim::parted_by_rim(sides, &rims, level, reach, budget, stop)? {
            return Ok(Some((reach, None)));
        }
    }
    Ok(None)
}

/// The least climb that can do, by what is told of the rims so far: a wall without it is not
/// proved, however near its images are to the edges, and those are dear to tell.
fn least_climb([a, b]: [&RimLow<'_>; 2], reach: f64) -> f64 {
    (a.top + b.top) / 2.0 / (reach - a.image.max(b.image))
}

/// [`asked`] for one plane through `o`: each face with what is told of its rim and the way from it over the
/// plane. `least` is their [`least_climb`].
fn parted(
    [(a, low_a, up_a), (b, low_b, up_b)]: [(Face<'_>, RimLow<'_>, UnitVec3); 2],
    o: Point3,
    (reach, least): (f64, f64),
    known: Option<(RimsKnown<'_>, SpanOf<'_>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Near>, BodyqError> {
    // Two tori that one cut left: their exposed arcs can show what the whole rims do not.
    let ends = known.filter(|(known, _)| {
        !known.cuts.is_empty()
            && matches!(
                (a.surface(), b.surface()),
                (Surface::Torus(_), Surface::Torus(_))
            )
    });
    if least > SQUARE
        && let Some((known, span)) = ends
    {
        let sides = [(a, low_a, up_a), (b, low_b, up_b)];
        return tube_ends(sides, o, reach, (known.cuts, span), budget, stop);
    }
    if least.is_nan()
        || least < 0.0
        || least > SQUARE
        || low_a.stands_flat(-low_b.top, least)
        || low_b.stands_flat(-low_a.top, least)
    {
        return Ok(None);
    }
    // what the caller knows costs less than the climb, and most pairs have none of it
    let hope = match known {
        None => None,
        Some((known, _)) => {
            let hope = hoped([&low_a, &low_b], reach, known, budget, stop)?;
            if hope.gap.is_none() && !hope.cut {
                // the rims lie on the other wall only as far as they reach over it
                let Some((known, span)) = ends else {
                    return Ok(None);
                };
                let sides = [(a, low_a, up_a), (b, low_b, up_b)];
                return tube_ends(sides, o, reach, (known.cuts, span), budget, stop);
            }
            Some(hope)
        }
    };
    if !climbs(a, (o, up_a), -low_b.top, least, budget, stop)?
        || !climbs(b, (o, up_b), -low_a.top, least, budget, stop)?
    {
        return Ok(None);
    }
    let Some(rim_a) = rim_top((a, low_a), reach, budget, stop)? else {
        return Ok(None);
    };
    let Some(rim_b) = rim_top((b, low_b), reach, budget, stop)? else {
        return Ok(None);
    };
    let half = (Ivl::from(rim_a.top) + Ivl::from(rim_b.top)).hi / 2.0;
    // the farthest an image is from its edge
    let room = (Ivl::from(reach) - Ivl::from(rim_a.image.max(rim_b.image))).lo;
    if room.is_nan() || room <= 0.0 {
        return Ok(None);
    }
    // the climb that brings a common point to within `room` of a rim, less what is spent already
    let climb_less = |spent: f64| {
        let left = (Ivl::from(room) - Ivl::from(spent)).lo;
        let climb = (Ivl::from(half) / Ivl::from(left)).hi;
        (left > 0.0 && climb <= SQUARE).then_some(climb)
    };
    let Some(mut climb) = climb_less(0.0) else {
        return Ok(None);
    };
    let shown = match hope {
        None => None,
        Some(hope) => {
            let rims = [(a, &rim_a), (b, &rim_b)];
            let Some((why, needs)) = shown(rims, reach, (climb, &climb_less), &hope, budget, stop)?
            else {
                return Ok(None);
            };
            climb = needs;
            Some(why)
        }
    };
    let held = climbs(a, (o, up_a), -rim_b.top, climb, budget, stop)?
        && climbs(b, (o, up_b), -rim_a.top, climb, budget, stop)?;
    Ok(held.then_some((reach, shown)))
}

/// The usual bound can use up the entire reach at a small corner (#753). On each torus
/// bound the distance only on the part above the plane. Every common point is on at least
/// one of those parts. Require one whole circular rim per end and a proved span on the
/// opposite wall wherever that rim can be reached.
fn tube_ends(
    sides: [(Face<'_>, RimLow<'_>, UnitVec3); 2],
    o: Point3,
    reach: f64,
    (cuts, span): (&[[FaceId; 2]], SpanOf<'_>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Near>, BodyqError> {
    let [(a, low_a, up_a), (b, low_b, up_b)] = sides;
    let (near_a, near_b) = (low_a.near(reach), low_b.near(reach));
    let ([ea], [eb]) = (near_a.as_slice(), near_b.as_slice()) else {
        return Ok(None);
    };
    let mut same_cut = false;
    for &[ca, cb] in cuts {
        one_read(budget, stop)?;
        if ends_on(&near_a, ca, budget, stop)? && ends_on(&near_b, cb, budget, stop)? {
            same_cut = true;
            break;
        }
    }
    if !same_cut {
        return Ok(None);
    }
    for (k, face, low, up, edge) in [(0, a, low_a, up_a, *ea), (1, b, low_b, up_b, *eb)] {
        one_read(budget, stop)?;
        let Some(held) = span(k, edge.id()) else {
            return Ok(None);
        };
        let level = (o, up);
        let Some(rim) = rim_top((face, low), reach, budget, stop)? else {
            return Ok(None);
        };
        if !close_to_circle(face.surface(), level, &rim, reach)
            || !covers_cap(edge, held, level, (reach, rim.image), budget, stop)?
            || !climbs(face, level, 0.0, SQUARE, budget, stop)?
        {
            return Ok(None);
        }
    }
    on_a_share(budget, |own| {
        let along = run_along(&near_a, b.surface(), reach, own, stop)?
            && run_along(&near_b, a.surface(), reach, own, stop)?;
        Ok(along.then_some((reach, Some(RimsShow::Along))))
    })
}

/// Above the plane a torus can be nearly square to it. Bound the rise and the sideways travel
/// separately. Adding the image gap to the length of the climb can spend the same height twice.
///
/// At a point C + (R + r cos v) D + r sin v Z, the wall normal is D cos v + Z sin v. So between
/// heights 0 and H the projection of D on the plane normal is at most
/// `(|height(C)| + H + r |Z.n|) / (R - r)`. Add the axis projection to bound the absolute
/// projection of the wall normal. This is the sine of the angle the steepest climb makes
/// with the plane normal. The climb drifts sideways by at most that sine times its length.
///
/// From a common point above the plane climb to the rim image and go to its edge. The height
/// gained is at most the edge's height, and the height lost at most the gap. A point below the
/// plane is handled on the other wall.
fn close_to_circle(surface: &Surface, (o, up): Level, rim: &RimTop<'_>, reach: f64) -> bool {
    let Surface::Torus(t) = surface else {
        return false;
    };
    let n = up.as_vec().map(Ivl::from);
    let frame = t.frame();
    let centre = (frame.origin().map(Ivl::from) - o.map(Ivl::from)).dot(n);
    let axis = Ivl::from(frame.z().as_vec().map(Ivl::from).dot(n).mag());
    let r = Ivl::from(t.minor().mm());
    let inner = Ivl::from(t.major().mm()) - r;
    if inner.lo <= 0.0 {
        return false;
    }
    let top = Ivl::from(rim.top) + Ivl::from(ROUND) * Ivl::from(rim.image);
    let radial = (Ivl::from(centre.mag()) + top + r * axis) / inner;
    let sine = (axis + radial) / n.norm() + Ivl::from(ROUND);
    let sideways = sine * top / Ivl::from(SQUARE) + Ivl::from(rim.image);
    let rise = Ivl::from((Ivl::from(rim.edge_top) / n.norm()).hi.max(rim.image));
    (rise.square() + sideways.square()).hi <= Ivl::from(reach).square().lo
}

/// A single span covers the exposed part of a closed circular edge. On the missing arc the
/// image stays below the plane, except possibly next to the ends. There a climb starts at
/// height >= 0 and ends below reach/4. Even with the image gap and the walk to the span's
/// endpoint this costs less than reach (climb >= SQUARE).
fn covers_cap(
    edge: Edge<'_>,
    [lo, hi]: [f64; 2],
    (o, up): Level,
    (reach, image): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    use core::f64::consts::TAU;

    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let Curve::Circle(circle) = curve else {
        return Ok(false);
    };
    if edge.start().id() != edge.end().id()
        || interval.length() != TAU
        || !(lo < hi && lo.is_finite() && hi.is_finite())
        || image > reach / 8.0
    {
        return Ok(false);
    }
    // the whole edge, vertex and all: no arc is missing
    if lo <= interval.min() && hi >= interval.max() {
        return Ok(true);
    }
    // Read the gap in one turn from the span's end, even when the span crosses the seam.
    // The upper end encloses the next copy of lo. Keep that copy inside the last short piece.
    let from = hi;
    let next = Ivl::from(lo) + Ivl::outward_ulp(TAU, TAU);
    let to = next.hi;
    if from >= to {
        return Ok(true);
    }
    let step = reach / (8.0 * circle.radius().mm());
    let (left, right) = (from + step, to - step);
    if left >= right || right > next.lo {
        return Ok(false);
    }
    for (a, b) in [(from, left), (right, to)] {
        one_read(budget, stop)?;
        let Some((_, r)) = curve.piece_ball(a, b) else {
            return Ok(false);
        };
        if 2.0 * r > reach / 4.0 {
            return Ok(false);
        }
    }
    let mut below = |x, y, limit| {
        one_read(budget, stop)?;
        let Some(range) = Extent1d::new(x, y) else {
            return Ok(false);
        };
        match curve.heights_over(range, o, up, reach * FINE, budget, stop) {
            Ok(Some(h)) => Ok(h.most.hi < limit),
            Err(CurveError::Exhausted(x)) => Err(BodyqError::of_budget(x)),
            Err(CurveError::Stopped) => Err(BodyqError::Cancelled),
            _ => Ok(false),
        }
    };
    Ok(below(from, to, reach / 8.0)? && below(left, right, -2.0 * image)?)
}

/// What the caller knows that can show every common point of two faces ([module](self), "What the rims
/// alone show").
struct Hope {
    /// Where every edge near the plane was found on the other face at both ends: the largest gap left.
    gap: Option<f64>,
    /// Whether one cut made both rims, whose curves stand on their own sides of the plane.
    cut: bool,
}

/// What `known` says of the edges near the plane. Nothing of the images is read.
fn hoped(
    rims: [&RimLow<'_>; 2],
    reach: f64,
    known: RimsKnown<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Hope, BodyqError> {
    let near = rims.map(|rim| rim.near(reach));
    let gap = on_a_share(budget, |own| {
        let mut gap = 0.0_f64;
        for (k, edges) in near.iter().enumerate() {
            for &edge in edges {
                one_read(own, stop)?;
                match (known.lies)(k, edge, own, stop)? {
                    Some(g) if g < reach => gap = gap.max(g),
                    _ => return Ok(None),
                }
            }
        }
        Ok(Some(gap))
    })?;
    let mut cut = false;
    if rims.iter().all(|rim| rim.under) {
        for &[cut_a, cut_b] in known.cuts {
            cut =
                ends_on(&near[0], cut_a, budget, stop)? && ends_on(&near[1], cut_b, budget, stop)?;
            if cut {
                break;
            }
        }
    }
    Ok(Hope { gap, cut })
}

/// Why the two rims show every common point where the faces climb as steeply as is said with it
/// ([module](self), "What the rims alone show"). `climb` is what brings a common point to within the
/// reach of a rim, and what brings it as much nearer as is asked. A common point is brought to a rim,
/// and from there to the nearest place that was found on the other face, both within the reach: what the
/// second way takes is taken off the first.
fn shown(
    [(a, on_a), (b, on_b)]: [(Face<'_>, &RimTop<'_>); 2],
    reach: f64,
    (climb, climb_less): (f64, &dyn Fn(f64) -> Option<f64>),
    hope: &Hope,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(RimsShow, f64)>, BodyqError> {
    if let Some(needs) = hope.gap.and_then(climb_less) {
        let along = on_a_share(budget, |own| {
            let along = run_along(&on_a.near, b.surface(), reach, own, stop)?
                && run_along(&on_b.near, a.surface(), reach, own, stop)?;
            Ok(along.then_some(needs))
        })?;
        if let Some(needs) = along {
            return Ok(Some((RimsShow::Along, needs)));
        }
    }
    Ok(hope.cut.then_some((RimsShow::ByCut, climb)))
}

/// `ask` on a share of its own, [`ALONG_WORK`]: at some places the search along the other face stands still,
/// and the cut may show it yet. `None` past that. A caller with less than that share left is out of work,
/// and is told so.
fn on_a_share<T>(
    budget: &mut Budget,
    ask: impl FnOnce(&mut Budget) -> Result<Option<T>, BodyqError>,
) -> Result<Option<T>, BodyqError> {
    let mut own = budget.part(ALONG_WORK);
    let answer = ask(&mut own);
    settled(answer, &own, budget)
}

/// Whether some of `edges` bound the face `cut`, and each of the others has an end on one that does.
fn ends_on(
    edges: &[Edge<'_>],
    cut: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut on = BTreeSet::new();
    let mut others = Vec::new();
    for edge in edges {
        let mut bounds = false;
        for f in edge.fins() {
            one_read(budget, stop)?;
            bounds |= f.face == cut;
        }
        if bounds {
            on.extend(edge.ends());
        } else {
            others.push(edge.ends());
        }
    }
    Ok(!on.is_empty()
        && others
            .iter()
            .all(|ends| ends.iter().any(|v| on.contains(v))))
}

/// The uses `face` ends at: all but those of its seams, which it uses on both sides. One unit a use and
/// each face at its edge.
fn rim<'a>(face: Face<'a>, budget: &mut Budget, stop: &Stop) -> Result<Vec<Use<'a>>, BodyqError> {
    let mut out = Vec::new();
    for u in face.uses() {
        one_read(budget, stop)?;
        let mut on = 0;
        for f in u.edge().fins() {
            one_read(budget, stop)?;
            on += usize::from(f.face == face.id());
        }
        if on < 2 {
            out.push(u);
        }
    }
    Ok(out)
}

/// One unit, and the stop asked.
fn one_read(budget: &mut Budget, stop: &Stop) -> Result<(), BodyqError> {
    reads(1, budget, stop)
}

/// The stop asked, and `units` paid, before what they are for is read.
fn reads(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), BodyqError> {
    stop.check().map_err(|_| BodyqError::Cancelled)?;
    budget.charge(units).map_err(BodyqError::of_budget)
}

/// The planes tried ([module](self), "Which faces"), each once, in the order of the rims' edges, and whether
/// each is that of an edge the two share, by the id of `b`: a guess where the faces are of two bodies. One
/// unit an edge and each face at it.
fn levels(
    b: Face<'_>,
    on_a: &[Use<'_>],
    on_b: &[Use<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Level, bool)>, BodyqError> {
    let mut out: Vec<(Level, bool)> = Vec::new();
    let mut held = BTreeSet::new();
    let mut add = |(o, n): Level, of_shared: bool| {
        let v = n.as_vec();
        if held.insert([o.x, o.y, o.z, v.x, v.y, v.z].map(f64::to_bits)) {
            out.push(((o, n), of_shared));
        }
    };
    let mut shared = Vec::new();
    for (uses, first) in [(on_a, true), (on_b, false)] {
        for u in uses {
            one_read(budget, stop)?;
            let edge = u.edge();
            let mut of_both = false;
            for f in edge.fins() {
                one_read(budget, stop)?;
                of_both |= first && f.face == b.id();
            }
            // only the faces are read, and no use is looked for in their loops
            let planes = |beside: Face<'_>| {
                if let Surface::Plane(p) = beside.surface() {
                    add((p.frame().origin(), p.frame().z()), false);
                }
                false
            };
            edge.uses_on(planes).for_each(drop);
            if of_both {
                shared.push(edge);
            }
        }
    }
    for edge in shared {
        one_read(budget, stop)?;
        if let Some(level) = level_of(edge) {
            add(level, true);
        }
    }
    Ok(out)
}

/// The plane an edge's curve bends in, through three points of it. A guess: the proof reads the heights
/// over it. `None` for a straight edge.
fn level_of(edge: Edge<'_>) -> Option<Level> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    // thirds, as a closed curve ends where it starts
    let at = |k: f64| curve.point(interval.min() + interval.length() * k / 3.0);
    let (first, second, third) = (at(0.0), at(1.0), at(2.0));
    let across = (second - first).cross(third - first);
    Some((first, across.normalized()?))
}

/// The largest coordinate of `p`.
fn largest(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// The origin of `face`'s surface, `None` for another kind than those read.
fn origin(face: Face<'_>) -> Option<Point3> {
    match face.surface() {
        Surface::Cylinder(s) => Some(s.frame().origin()),
        Surface::Cone(s) => Some(s.frame().origin()),
        Surface::Sphere(s) => Some(s.frame().origin()),
        Surface::Torus(s) => Some(s.frame().origin()),
        _ => None,
    }
}

/// The largest coordinate of the origin of `face`'s surface and of the ends and the middle of each edge
/// of its rim, one unit an edge. `None` for another kind of surface and a rim with an edge of no length.
fn farthest(
    face: Face<'_>,
    rim: &[Use<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let Some(mut most) = origin(face).map(largest) else {
        return Ok(None);
    };
    for u in rim {
        one_read(budget, stop)?;
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(None);
        };
        for t in [interval.min(), interval.mid(), interval.max()] {
            most = most.max(largest(curve.point(t)));
        }
    }
    Ok(Some(most))
}

/// The heights of the ends and the middle of each edge of a rim, least and greatest, one unit
/// an edge. `None` where they are past `reach` on both sides, read no further than that shows, and for a
/// rim with an edge of no length.
fn seen(
    rim: &[Use<'_>],
    (o, n): Level,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, BodyqError> {
    let mut held: Option<[f64; 2]> = None;
    for u in rim {
        one_read(budget, stop)?;
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(None);
        };
        for t in [interval.min(), interval.mid(), interval.max()] {
            let h = (curve.point(t) - o).dot(n.as_vec());
            held = Some(held.map_or([h, h], |[lo, hi]| [lo.min(h), hi.max(h)]));
        }
        if held.is_some_and(|[lo, hi]| lo < -reach && hi > reach) {
            return Ok(None);
        }
    }
    Ok(held)
}

/// The rim of a face against a plane ([`rim_top`]).
struct RimTop<'a> {
    /// Highest edge curve, without the image gap.
    edge_top: f64,
    /// How far over the plane it reaches at most, no less than 0: its edges' curves, and the pcurves'
    /// images.
    top: f64,
    /// How far an image is from its edge at most.
    image: f64,
    /// The edges that come near the plane.
    near: Vec<Edge<'a>>,
}

/// What a few points and the edges' heights tell of a rim against a plane: no more than [`RimTop`] holds.
struct RimLow<'a> {
    /// Each edge, its pcurve and how high the edge reaches.
    each: Vec<(Edge<'a>, &'a Curve2, f64)>,
    /// How far over the plane the rim reaches at least, by its enclosed heights and the images at the
    /// points read. No less than 0.
    top: f64,
    /// How far an image is from its edge at least.
    image: f64,
    /// Of each image read: its height, and the most that the face climbs there a unit of length.
    places: Vec<(f64, f64)>,
    /// Whether no edge's curve stands over the plane, as far as the coordinates tell it.
    under: bool,
}

impl<'a> RimLow<'a> {
    /// The edges that come near the plane. A way up from a common point ends no lower than the point, which
    /// is no lower than the other rim reaches: twice the reach, and here once more for an edge's image.
    fn near(&self, reach: f64) -> Vec<Edge<'a>> {
        let near = self.each.iter().filter(|(_, _, h)| *h >= -3.0 * reach);
        near.map(|&(edge, _, _)| edge).collect()
    }

    /// Whether the face climbs no more than `least` at one of the places that stand at `low` or higher.
    /// Every cell round it says so too, so [`climbs`] does not prove the face.
    fn stands_flat(&self, low: f64, least: f64) -> bool {
        self.places
            .iter()
            .any(|&(h, climb)| h >= low && climb <= least)
    }
}

/// The heights of `face`'s rim over the plane, and what a few of its points tell. `None` where a height is
/// not enclosed, or is past `reach`.
fn rim_low<'a>(
    (face, rim): (Face<'a>, &[Use<'a>]),
    (o, up): Level,
    (reach, told): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RimLow<'a>>, BodyqError> {
    let n = up.as_vec();
    let mut held = RimLow {
        each: Vec::new(),
        top: 0.0,
        image: 0.0,
        places: Vec::new(),
        under: true,
    };
    for u in rim {
        let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: own, .. }) =
            (u.edge().shape(), u.geom())
        else {
            return Ok(None);
        };
        one_read(budget, stop)?;
        let mut highest = |fine: f64| match curve.heights_over(*interval, o, up, fine, budget, stop)
        {
            Ok(Some(h)) => Ok(Some(h.most)),
            Err(CurveError::Exhausted(x)) => Err(BodyqError::of_budget(x)),
            Err(CurveError::Stopped) => Err(BodyqError::Cancelled),
            Ok(None) | Err(_) => Ok(None),
        };
        let Some(mut most) = highest(reach * FINE)? else {
            return Ok(None);
        };
        // Told finer only where that can say on which side of the plane it is, and to half of what the
        // coordinates tell: asked for much less, the pieces are halved until the work runs out.
        if held.under && most.lo <= told && most.hi > told {
            match highest(told / 2.0)? {
                Some(finer) => most = finer,
                None => return Ok(None),
            }
        }
        held.under &= most.hi <= told;
        if most.hi.is_nan() || most.hi > reach {
            return Ok(None);
        }
        held.each.push((u.edge(), own, most.hi));
        if most.hi < -reach {
            continue;
        }
        for k in 0..=4 {
            one_read(budget, stop)?;
            let t = interval.min() + interval.length() * f64::from(k) / 4.0;
            let uv = own.point(t);
            let image = face.surface().point(uv);
            let off = (image.distance(curve.point(t)) - told).max(0.0);
            held.top = held.top.max(most.hi + off);
            held.image = held.image.max(off);
            if let Some(across) = face.surface().normal(uv, [Approach::Above; 2]) {
                let climb = across.as_vec().cross(n).length();
                held.places.push(((image - o).dot(n), climb));
            }
        }
    }
    Ok(Some(held))
}

/// The rim of `face` with its images. `None` where one is not enclosed, or is past `reach`.
fn rim_top<'a>(
    (face, rim): (Face<'a>, RimLow<'a>),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RimTop<'a>>, BodyqError> {
    let mut held = RimTop {
        edge_top: 0.0,
        top: 0.0,
        image: 0.0,
        near: rim.near(reach),
    };
    for (edge, own, heights) in rim.each {
        let Some(off) = image_gap(face, edge, own, reach, budget, stop)? else {
            return Ok(None);
        };
        held.edge_top = held.edge_top.max(heights);
        held.top = held.top.max((Ivl::from(heights) + Ivl::from(off)).hi);
        held.image = held.image.max(off);
    }
    Ok(Some(held))
}

/// The farthest the image of `own` on `face` is from `edge`, told to [`FINE`] of `reach`. `None` where it is
/// not enclosed or is past `reach`. One unit and what the search takes.
fn image_gap(
    face: Face<'_>,
    edge: Edge<'_>,
    own: &Curve2,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    one_read(budget, stop)?;
    let aim = Aim::Width(reach * FINE);
    let gap = scx_surface::pcurve_edge_gap(face.surface(), own, curve, interval, aim, budget, stop);
    match gap {
        Ok(gap) => Ok(Some(gap.upper()).filter(|off| *off <= reach)),
        Err(GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        }) => Err(BodyqError::of_budget(x)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(BodyqError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Whether each of `edges` is within [`TOGETHER`] of `reach` of `surface` over its whole length.
fn run_along(
    edges: &[Edge<'_>],
    surface: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let aim = Aim::Decide {
        allowance: reach * TOGETHER,
        width: reach * FINE,
    };
    for edge in edges {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        match scx_surface::curve_surface_gap(curve, interval, surface, aim, budget, stop) {
            Ok(gap) if gap.upper() <= reach * TOGETHER => {}
            Err(GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            }) => return Err(BodyqError::of_budget(x)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(BodyqError::Cancelled),
            Ok(_) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether the height of `face` over the plane climbs by at least `least` a unit of length wherever
/// it is not proved lower than `low`, and never stands still there.
fn climbs(
    face: Face<'_>,
    (o, up): Level,
    low: f64,
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let (Some(over), surface) = (face.uv_box(), face.surface()) else {
        return Ok(false);
    };
    let n = up.as_vec();
    let dot = |v: Vec3<Ivl>| v.x * Ivl::from(n.x) + v.y * Ivl::from(n.y) + v.z * Ivl::from(n.z);
    let level = dot(Vec3::new(Ivl::from(o.x), Ivl::from(o.y), Ivl::from(o.z)));
    let mut sides = face.cell_sides();
    let mut cells = vec![over];
    let mut read = 0;
    while let Some(cell) = cells.pop() {
        read += 1;
        if read > MOST_CELLS {
            return Ok(false);
        }
        budget.charge(1).map_err(BodyqError::of_budget)?;
        stop.check().map_err(|_| BodyqError::Cancelled)?;
        let Some(height) = surface.range_along(n, cell) else {
            return Ok(false);
        };
        // the unit normal's length is one to a few ulps, and the plane's height is told from
        // `low` by more than that
        let room = ROUND * height.mag().max(level.mag()).max(1.0);
        if (height - level).hi < low - room {
            continue;
        }
        // (past a side on a crease: two cells that climb to a ridge from its two sides do not
        // climb on it, PF10912)
        let past = surface.past_steps(cell, over);
        let Some((su, sv)) = surface.partials_over(past.uv) else {
            return Ok(false);
        };
        let size = |s: Vec3<Ivl>| (s.x * s.x + s.y * s.y + s.z * s.z).sqrt();
        let (lu, lv) = (size(su), size(sv));
        let climb = |s: Vec3<Ivl>, l: Ivl| (Ivl::from(dot(s).mig()) / Ivl::from(l.hi)).lo;
        let regular = lu.lo > 0.0 && lv.lo > 0.0;
        // (at a cut the surface steps at the slope across it is no climb, PF11373)
        let [across_u, across_v] = past.open;
        let cu = if across_u { 0.0 } else { climb(su, lu) };
        let cv = if across_v { 0.0 } else { climb(sv, lv) };
        if regular && cu.max(cv) > least + ROUND {
            continue;
        }
        match sides.side_of(cell) {
            Some(UvSide::Outside) => continue,
            // a place of the face that says no by itself
            Some(UvSide::Inside) => {
                let mid = cell.mid();
                let steep = surface.normal(mid, [Approach::Above; 2]);
                let steep = steep.map(|across| across.as_vec().cross(n).length());
                let over = (surface.point(mid) - o).dot(n);
                if over >= low && steep.is_some_and(|s| s <= least) {
                    return Ok(false);
                }
            }
            _ => {}
        }
        let Some(halves) = halved(cell, lu.hi * cell.x_length() >= lv.hi * cell.y_length()) else {
            return Ok(false);
        };
        cells.extend(halves);
    }
    Ok(true)
}

/// `cell` in two, across `u` or across `v`; `None` where it is too small to halve.
fn halved(cell: Extent2d, across_u: bool) -> Option<[Extent2d; 2]> {
    let (lo, hi, mid) = (cell.min(), cell.max(), cell.mid());
    let (one, other) = if across_u {
        (Point2::new(mid.x, hi.y), Point2::new(mid.x, lo.y))
    } else {
        (Point2::new(hi.x, mid.y), Point2::new(lo.x, mid.y))
    };
    let halves = [
        Extent2d::from_corners(lo, one)?,
        Extent2d::from_corners(other, hi)?,
    ];
    let smaller = |h: &Extent2d| h.x_length() < cell.x_length() || h.y_length() < cell.y_length();
    halves.iter().all(smaller).then_some(halves)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::{ALONG_WORK, MOST_WORK, covers_cap, on_a_share, reads, settled};
    use crate::error::BodyqError;
    use core::f64::consts::{FRAC_PI_2, PI, TAU};
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::cylinder;

    /// A proof that its own limit ends takes that limit from the caller and no more, however large the charge
    /// that failed; a caller with less than the limit hears that it ran out, and of a stop either way.
    #[test]
    fn a_failed_charge_is_not_taken_from_a_caller_with_more_to_give() {
        let ask = |left: u64, first: u64, next: u64, stop: &Stop| {
            let (mut budget, free) = (Budget::new(left), Stop::new());
            let mut own = budget.part(MOST_WORK);
            let answer = reads(first, &mut own, &free)
                .and_then(|()| reads(next, &mut own, stop))
                .map(Some);
            (settled(answer, &own, &mut budget), budget.remaining())
        };
        let go = Stop::new();
        assert!(matches!(ask(10_050, 9_900, 250, &go), (Ok(None), 50)));
        assert!(matches!(ask(10_050, 9_900, 100, &go), (Ok(Some(())), 50)));
        assert!(matches!(ask(30_000, 1, 20_000, &go), (Ok(None), 20_000)));
        // with just the limit left it is the proof's own end, as with more (row PF13345); with less,
        // the caller's
        assert!(matches!(ask(MOST_WORK, 9_900, 250, &go), (Ok(None), 0)));
        for left in [9_950, MOST_WORK - 1] {
            let (answer, rest) = ask(left, 9_900, 250, &go);
            assert!(matches!(answer, Err(BodyqError::Exhausted { limit }) if limit == left));
            assert_eq!(rest, 0);
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            ask(10_050, 9_900, 250, &stop),
            (Err(BodyqError::Cancelled), 150)
        ));
        // the share of the search along the other face is settled the same way
        let along = |left: u64| {
            let mut budget = Budget::new(left);
            let answer = on_a_share(&mut budget, |own| reads(20_000, own, &go).map(Some));
            (answer, budget.remaining())
        };
        assert!(matches!(along(ALONG_WORK + 50), (Ok(None), 50)));
        assert!(matches!(
            along(ALONG_WORK - 1),
            (Err(BodyqError::Exhausted { .. }), 0)
        ));
        assert!(matches!(along(ALONG_WORK), (Ok(None), 0)));
    }

    /// A plane through the rim's centre exposes half the circle. A span over the
    /// wrong half or one that stops short of the exposed end cannot stand for it.
    #[test]
    fn a_span_must_cover_the_exposed_arc_even_across_the_seam() {
        let mm = Length::from_mm;
        let rod = cylinder(&Frame::WORLD, mm(2.0), mm(3.0), &Document::default()).unwrap();
        let base = rod.body.face(rod.faces.bottom).unwrap();
        let edge = base.uses().next().unwrap().edge();
        let covers = |direction: Vec3, span| {
            let up = (Vec3::Z + direction * 5e-6).normalized().unwrap();
            covers_cap(
                edge,
                span,
                (Point3::ORIGIN, up),
                (1e-5, 0.0),
                &mut Budget::new(1_000),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(covers(Vec3::Y, [0.0, PI]));
        assert!(!covers(Vec3::Y, [PI, TAU]));
        assert!(!covers(Vec3::Y, [0.0, PI - 1e-3]));
        // a span of the whole edge has no arc missing, whichever half is exposed
        for direction in [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y] {
            assert!(covers(direction, [0.0, TAU]));
        }
        assert!(covers(Vec3::X, [TAU - FRAC_PI_2, TAU + FRAC_PI_2]));
        assert!(!covers(-Vec3::X, [TAU - FRAC_PI_2, TAU + FRAC_PI_2]));
    }
}
