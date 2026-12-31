// Written for solidcorex. Apache-2.0.
//! A loop's offset through lines, arcs and free curves (row `KC-16`: SolidCraft's kernel
//! `build.rs` `offset_loop`, `offset_segments`, `arc_corners`, `meet`, `with_end` and
//! `with_start`, which the swap moves into scx).
//!
//! [`offset_loop`] moves every segment of a loop `distance` to its right: outward for a
//! region's loops (the outer counter-clockwise, the holes clockwise), so a positive distance
//! grows the region. Each segment moves as itself where it can:
//!
//! - a line `distance` along its right normal;
//! - an arc about its centre, its radius changed by `distance` (grown counter-clockwise);
//! - a free curve (a cubic, a conic or a Bézier) by its planar offset
//!   ([`scx_curve::Curve::planar_offset`], certified within the resolution's approximation),
//!   read back as the segments of its spans ([`crate::nurbs_segments`]).
//!
//! At each joint, decided from the geometry:
//!
//! - a smooth joint ([`crate::smooth_joint`]) moves along the common normal, so both moved
//!   ends meet there;
//! - a corner the offset goes round (the moved segments part) is closed by carrying both on
//!   along their end tangents to where those meet: a line's end moves there, a free curve gains
//!   the straight piece from its moved end;
//! - a corner the offset goes into (the moved segments run into each other) cuts both where
//!   they cross nearest the corner, the crossing found exactly ([`scx_curve::Curve::pair_zeros`],
//!   proved unique in its ranges); pieces that are proved not to cross meet where their end
//!   tangents do;
//! - a line shorter than the offset turns around between its moved neighbours: it goes, its
//!   neighbours meet, and the joints are decided again (each round takes at least one line
//!   away, so there are at most as many rounds as lines: an event update, not a retry);
//! - an arc must meet its neighbours smoothly, unless every segment of the loop is an arc: there
//!   the moved circles at a sharp corner are cut where they cross nearest the old corner.
//!   The two walls there meet in a conic, so the pin's refuses it too; where the moved arc and
//!   line meet at one height is a section, [`crate::offset`]'s (the pin's `section_loop`).
//!
//! | SolidCraft's kernel at the pin | here |
//! |---|---|
//! | a free curve's offset fitted to 16 samples as one curve of its kind, its control polygon moved | the certified planar offset, as the segments of its spans |
//! | a parting corner carries a free curve's end control point to the tangents' meet | the free curve keeps its offset end and gains the straight piece to the meet |
//! | crossings found on 48 samples per free curve (`MEET_SAMPLES`), a miss taking the tangents' meet | the crossing proved; a pair not decided is refused ([`LoopOffsetError::Undecided`]) |
//! | an ellipse arc is no kind of `Seg2` | refused by name ([`LoopOffsetError::Ellipse`]) |

use core::f64::consts::TAU;
use core::fmt;
use std::collections::BTreeSet;

use scx_curve::{Curve, CurveError, PairEquations, PropertyError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::certified::Verdict;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::cert::IP;
use crate::contact::{Contact, Shape, Zone, point_apart};
use crate::cross::CrossError;
use crate::error::LoopId;
use crate::loop_corner::circles_cross;
use crate::loop_crossing::{LoopCrossing, loop_crossing};
use crate::nurbs_segments::{NurbsSegmentsError, nurbs_segments};
use crate::region::{Pending, Walls, check_numbers, contacts_until};
use crate::segment::Segment;
use crate::sketch_geom::Circle;

/// Why [`offset_loop`] gives no offset.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LoopOffsetError {
    /// The distance is not finite.
    Distance {
        /// The distance given.
        distance: f64,
    },
    /// The offset closes the loop: an arc's radius reaches zero, two sides running back
    /// towards each other meet across a gone tip, fewer than two segments are left, or the
    /// moved loop turns the other way or encloses nothing.
    Closes,
    /// Two segments of the moved loop are proved to cross ([`crate::loop_crossing`]): the offset
    /// pinches the loop, as the waist of a dumbbell moved inward past its half width, or its sides
    /// grow into each other, as a slot narrower at its mouth.
    Crosses {
        /// The segments of the loop given that the two came from, the lesser first.
        segments: [usize; 2],
        /// Where they cross.
        at: Point2,
    },
    /// The moved loop is proved to go round a point twice or the wrong way, so it is not simple,
    /// though no two of its segments are proved to cross: the sides of a neck have changed places
    /// and the shoulders at its ends lie on each other.
    Folds {
        /// The point, more than the resolution from the whole loop. It tells of no one segment.
        at: Point2,
    },
    /// An arc meets a segment that is not an arc at a corner that is not smooth (the pin's
    /// "not supported yet: tapered profiles where an arc meets another edge at a corner").
    ArcAtCorner {
        /// The segment after the corner.
        at: usize,
    },
    /// In a loop of arcs, the moved circles at a sharp corner no longer cross.
    ArcsPart {
        /// The segment after the corner.
        at: usize,
    },
    /// An ellipse arc, which this offset does not move.
    Ellipse {
        /// The segment.
        at: usize,
    },
    /// A free curve's planar offset is refused.
    Offset {
        /// The segment.
        at: usize,
        /// Why.
        cause: CurveError,
    },
    /// A free curve's moved spans are no segments.
    Pieces {
        /// The segment.
        at: usize,
        /// Why.
        cause: NurbsSegmentsError,
    },
    /// The crossing of the two moved segments at a corner the offset goes into, which the offset
    /// needs to cut them, is not decided. A last test of the moved loop that cannot tell whether it
    /// crosses itself is not this: the segments are returned then.
    Undecided {
        /// The segment after the corner.
        at: usize,
    },
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
}

impl LoopOffsetError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Distance { .. } | Self::Closes | Self::Crosses { .. } | Self::Folds { .. } => {
                ErrorKind::Refused
            }
            Self::ArcAtCorner { .. }
            | Self::ArcsPart { .. }
            | Self::Ellipse { .. }
            | Self::Undecided { .. } => ErrorKind::Unsupported,
            Self::Offset { cause, .. } => cause.kind(),
            Self::Pieces { cause, .. } => cause.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }
}

impl fmt::Display for LoopOffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance { distance } => write!(f, "offset distance {distance} is not finite"),
            Self::Closes => f.write_str("the offset closes the loop"),
            Self::Crosses {
                segments: [a, b],
                at,
            } => write!(
                f,
                "the moved segments {a} and {b} cross at ({}, {})",
                at.x, at.y
            ),
            Self::Folds { at } => write!(
                f,
                "the moved loop is folded over itself about ({}, {})",
                at.x, at.y
            ),
            Self::ArcAtCorner { at } => {
                write!(
                    f,
                    "segment {at} meets an arc at a corner that is not smooth"
                )
            }
            Self::ArcsPart { at } => {
                write!(
                    f,
                    "the moved circles at the corner before segment {at} part"
                )
            }
            Self::Ellipse { at } => write!(f, "segment {at} is an ellipse arc"),
            Self::Offset { at, cause } => write!(f, "segment {at} has no offset: {cause}"),
            Self::Pieces { at, cause } => {
                write!(f, "segment {at}'s offset is no segments: {cause}")
            }
            Self::Undecided { at } => {
                write!(
                    f,
                    "the crossing at the corner before segment {at} is not decided"
                )
            }
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl core::error::Error for LoopOffsetError {}

impl LoopOffsetError {
    /// Segment `at`'s offset refused by `e`: the budget's and the stop's as this one's own.
    const fn offset(at: usize, e: CurveError) -> Self {
        match e {
            CurveError::Exhausted(x) => Self::Exhausted(x),
            CurveError::Stopped => Self::Stopped,
            cause => Self::Offset { at, cause },
        }
    }
}

/// Each segment of the closed loop `segs` moved `distance` to its right (module docs), as the segments it
/// becomes, in the loop's order: one for a line or an arc, a free curve's spans (with the
/// straight piece carrying it to a corner it goes round), none for a line the offset
/// swallows (its neighbours then meet at one point). A zero distance gives every segment as
/// it is.
///
/// A successful offset can still touch or overlap itself. The fold test needs a point more than the
/// resolution from every side and joint. It can miss folds up to twice the resolution wide, which is
/// a limit of that point and no allowance, and wider folds away from its probes; a crossing its
/// numbers do not settle is not refused either. Check the returned loop before relying on it as a
/// simple boundary.
///
/// # Errors
///
/// [`LoopOffsetError::Distance`] for a distance not finite; [`LoopOffsetError::Closes`] where
/// the offset closes the loop, and for no segments; [`LoopOffsetError::Crosses`] where two
/// segments of the moved loop are proved to cross, and [`LoopOffsetError::Folds`] where it is
/// proved to lie folded over itself though no two are; [`LoopOffsetError::ArcAtCorner`] and
/// [`LoopOffsetError::ArcsPart`] for a corner of arcs it does not move;
/// [`LoopOffsetError::Ellipse`] for an ellipse arc; [`LoopOffsetError::Offset`] and
/// [`LoopOffsetError::Pieces`] for a free curve whose offset is refused;
/// [`LoopOffsetError::Undecided`] for a corner whose cut is needed and not decided (never for the
/// moved loop's own crossings: where that test cannot tell, the segments are returned); the budget's
/// and the stop's.
pub fn offset_loop(
    segs: &[Segment],
    distance: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Segment>>, LoopOffsetError> {
    if !distance.is_finite() {
        return Err(LoopOffsetError::Distance { distance });
    }
    if distance == 0.0 {
        return Ok(segs.iter().map(|s| vec![*s]).collect());
    }
    if segs.is_empty() {
        return Err(LoopOffsetError::Closes);
    }
    let one = |v: Vec<Segment>| v.into_iter().map(|s| vec![s]).collect();
    let out: Vec<Vec<Segment>> = if segs
        .iter()
        .all(|s| matches!(s, Segment::Arc { .. } | Segment::Circle { .. }))
    {
        arc_loop(segs, distance, res).map(one)?
    } else {
        mixed_loop(segs, distance, res, budget, stop)?
    };
    uncrossed(&out, res, budget, stop)?;
    Ok(out)
}

/// Refuses a moved loop two of whose segments are proved to cross ([`loop_crossing`]), or that
/// is proved folded over itself ([`folded`]). The sign of its area does not tell: a waist that
/// has crossed encloses a small part the other way round, and the rest outweighs it.
// perf: the box pairs of the moved loop, twice, and the certified crossings of those that are
// near: a square 0.6 to 6 us, four arcs of a ring 2 to 120 us, 4,000 lines 7 to 15 ms, one core.
fn uncrossed(
    out: &[Vec<Segment>],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoopOffsetError> {
    let of: Vec<(usize, Segment)> = out
        .iter()
        .enumerate()
        .flat_map(|(i, v)| v.iter().map(move |s| (i, *s)))
        .collect();
    let flat: Vec<Segment> = of.iter().map(|&(_, s)| s).collect();
    let from = |k: usize| of.get(k).map_or(k, |&(i, _)| i);
    match loop_crossing(&flat, res, budget, stop) {
        Ok(LoopCrossing::Crosses { segments, at }) => Err(LoopOffsetError::Crosses {
            segments: segments.map(from),
            at,
        }),
        Err(CrossError::Exhausted(e)) => Err(LoopOffsetError::Exhausted(e)),
        Err(CrossError::Stopped(_)) => Err(LoopOffsetError::Stopped),
        // A touch is no crossing, and a doubt no proof of one.
        Ok(
            LoopCrossing::NoneFound
            | LoopCrossing::Undecided { .. }
            | LoopCrossing::Unresolved { .. },
        )
        | Err(_) => match folded(flat, res, budget, stop)? {
            Some(at) => Err(LoopOffsetError::Folds { at }),
            None => Ok(()),
        },
    }
}

/// A point more than the resolution from the whole of the closed loop `flat` that it is proved to
/// go round twice, or the other way about; `None` where none is found.
///
/// The sides of a neck drawn alike change places without one crossing: the shoulders at its two
/// ends come to lie on each other. A loop that does not cross itself goes round every point once
/// in its own sense or not at all, so any other number is a proof that it does, but not of where.
/// Two segments that lie on each other only say where to ask: beside their middles and those of
/// the segments next to them, a hair over the resolution off on each side.
///
/// An answer counts only at a point proved more than the resolution from every segment, which
/// [`crate::winding::winding`] asks for: one beside a segment can lie on another. The loop is
/// closed for it by the chords of its joints, each within the resolution. Its own sense is taken
/// from its area only where that is more than its rounding; else only twice round is a proof. So
/// a fold with no room for such a point, up to two resolutions wide, is missed, and so is a wider one
/// away from the points asked: a limit of this proof, not a fold that is allowed.
fn folded(
    flat: Vec<Segment>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, LoopOffsetError> {
    let n = flat.len();
    let zone = res.zone().mm();
    let whole = Pending {
        id: LoopId::Outer,
        segments: flat,
        open: false,
    };
    if n < 3 || check_numbers(&whole, true).is_err() {
        return Ok(None);
    }
    let mut spend = |work: usize| {
        budget
            .charge(work as u64)
            .map_err(LoopOffsetError::Exhausted)?;
        stop.check().map_err(|_| LoopOffsetError::Stopped)
    };
    let near = contacts_until(
        core::slice::from_ref(&whole),
        zone,
        Walls::Closed,
        &[],
        || spend(1),
    )?;
    let flat = &whole.segments;
    let mut closed = flat.clone();
    for (s, next) in flat.iter().zip(flat.iter().cycle().skip(1)) {
        let (end, start) = (s.end(), next.start());
        if end.distance(start) > zone {
            return Ok(None);
        }
        if end != start {
            closed.push(Segment::line(end, start));
        }
    }
    let (area, rounding) = crate::winding::signed_area(&closed);
    let wrong =
        |w: i64| w.abs() > 1 || (w == 1 && area < -rounding) || (w == -1 && area > rounding);
    let sharp = Zone::sharp(zone);
    let clear = |q: Point2| {
        let at = IP::exact(q);
        let apart = |s: &Segment| point_apart(at, &Shape::new(s), &sharp) == Verdict::Yes;
        closed.iter().all(apart)
    };
    let beside = zone * (1.0 + 1.0 / 1024.0);
    let mut asked = BTreeSet::new();
    for (_, a, b) in near.iter().filter(|(c, ..)| *c != Contact::Apart) {
        spend(1)?;
        for k in [a.segment, b.segment]
            .into_iter()
            .flat_map(|k| [k + n - 1, k, k + 1])
        {
            let k = k % n;
            let Some(s) = flat.get(k).filter(|_| asked.insert(k)) else {
                continue;
            };
            let Some(t) = unit(s.derivative_at(0.5)) else {
                continue;
            };
            for off in [beside, -beside] {
                spend(closed.len())?;
                let q = s.point_at(0.5) + right(t) * off;
                if !crate::winding::winding(&closed, q).is_some_and(wrong) {
                    continue;
                }
                // perf: the point is proved clear only where its number would count.
                spend(closed.len())?;
                if clear(q) {
                    return Ok(Some(q));
                }
            }
        }
    }
    Ok(None)
}

/// The right normal of `t`.
const fn right(t: Vec2) -> Vec2 {
    Vec2::new(t.y, -t.x)
}

/// `t` of unit length, `None` for no length.
fn unit(t: Vec2) -> Option<Vec2> {
    let l = fmath::hypot(t.x, t.y);
    (l > 0.0 && l.is_finite()).then(|| Vec2::new(t.x / l, t.y / l))
}

const fn dot(a: Vec2, b: Vec2) -> f64 {
    a.x * b.x + a.y * b.y
}

/// The unit tangent at the end (`at_end`) or start of `s`.
fn tangent(s: &Segment, at_end: bool) -> Option<Vec2> {
    unit(s.derivative_at(if at_end { 1.0 } else { 0.0 }))
}

/// Where the line through `p` along `tin` and the one through `q` along `tout` meet once
/// each has moved `d` to its right (`q` moved, where they run on together): the pin's
/// `mitre`, its parallel cut-off `1e-12` the pin's.
fn mitre(p: Point2, tin: Vec2, q: Point2, tout: Vec2, d: f64) -> Point2 {
    let (p0, p1) = (p + right(tin) * d, q + right(tout) * d);
    let den = tin.cross(tout);
    if den.abs() < 1e-12 {
        p1
    } else {
        p0 + tin * ((p1 - p0).cross(tout) / den)
    }
}

/// An arc's moved radius: grown by `d` counter-clockwise, shrunk clockwise.
fn moved_radius(r: f64, sense: Sense, d: f64, zone: f64) -> Result<f64, LoopOffsetError> {
    let m = r + sense.sign() * d;
    if m > zone {
        Ok(m)
    } else {
        Err(LoopOffsetError::Closes)
    }
}

/// `p` moved along its radius from `centre` to radius `r`.
fn on_circle(centre: Point2, p: Point2, r: f64) -> Point2 {
    let v = p - centre;
    let l = fmath::hypot(v.x, v.y);
    centre + v * (r / l)
}

/// An arc's centre, radius (the mean of its ends') and sense.
fn arc_parts(s: &Segment) -> Option<(Point2, f64, Sense)> {
    let Segment::Arc {
        centre,
        start,
        end,
        sense,
    } = *s
    else {
        return None;
    };
    Some((
        centre,
        0.5 * (start.distance(centre) + end.distance(centre)),
        sense,
    ))
}

/// How much farther apart than an outer touch, or nearer than an inner one, two moved circles
/// still touch (the pin's).
const TOUCH: f64 = 1e-9;

/// The angle of `p` about `c`.
fn angle(c: Point2, p: Point2) -> f64 {
    fmath::atan2(p.y - c.y, p.x - c.x)
}

/// `x` wrapped into `(-π, π]`.
fn wrapped(x: f64) -> f64 {
    let mut y = x % TAU;
    if y > core::f64::consts::PI {
        y -= TAU;
    } else if y <= -core::f64::consts::PI {
        y += TAU;
    }
    y
}

/// The least sweep a moved arc keeps (the pin's `1e-9`).
const LEAST_SWEEP: f64 = 1e-9;

/// [`offset_loop`] for a loop of arcs (the pin's `offset_loop` all-arc branch and
/// `arc_corners`): each arc moved about its centre; at a sharp corner the moved circles no
/// longer cross at the old ends, so the corner goes where they cross nearest the old corner.
fn arc_loop(segs: &[Segment], d: f64, res: Resolution) -> Result<Vec<Segment>, LoopOffsetError> {
    let zone = res.zone().mm();
    if let [
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        },
    ] = *segs
    {
        let r = moved_radius(radius, sense, d, zone)?;
        return Ok(vec![Segment::circle_from(centre, r, seam, sense)]);
    }
    let n = segs.len();
    // each arc's centre, moved radius, sense, and its moved ends
    let mut arcs = Vec::with_capacity(n);
    for s in segs {
        let (c, r, sense) = arc_parts(s).ok_or(LoopOffsetError::Closes)?;
        let m = moved_radius(r, sense, d, zone)?;
        arcs.push((
            c,
            m,
            sense,
            on_circle(c, s.start(), m),
            on_circle(c, s.end(), m),
        ));
    }
    for i in 0..n {
        let k = (i + n - 1) % n;
        let (Some(prev), Some(this)) = (segs.get(k), segs.get(i)) else {
            return Err(LoopOffsetError::Closes);
        };
        if crate::smooth_joint(prev, this) {
            continue;
        }
        let (Some(&(c1, r1, ..)), Some(&(c2, r2, ..))) = (arcs.get(k), arcs.get(i)) else {
            return Err(LoopOffsetError::Closes);
        };
        let circle = |centre, radius| Circle { centre, radius };
        let x = circles_cross(circle(c1, r1), circle(c2, r2), TOUCH, this.start())
            .ok_or(LoopOffsetError::ArcsPart { at: i })?;
        if let Some(a) = arcs.get_mut(k) {
            a.4 = x;
        }
        if let Some(a) = arcs.get_mut(i) {
            a.3 = x;
        }
    }
    let out: Vec<Segment> = segs
        .iter()
        .zip(&arcs)
        .map(|(s, &(c, _, sense, a, b))| {
            // the same turning sense: the old sweep plus how far each end moved round
            let old = crate::general::sweep(angle(c, s.start()), angle(c, s.end()), sense);
            let ds = wrapped(angle(c, a) - angle(c, s.start()));
            let de = wrapped(angle(c, b) - angle(c, s.end()));
            let new = old + de - ds;
            if new * old <= 0.0 || new.abs() < LEAST_SWEEP {
                return Err(LoopOffsetError::Closes);
            }
            Ok(Segment::arc(c, a, b, sense))
        })
        .collect::<Result<_, _>>()?;
    keeps_area(segs, &out, zone)?;
    Ok(out)
}

/// Refuses a moved loop whose signed area turned sign or shrank below `zone^2`.
fn keeps_area(before: &[Segment], after: &[Segment], zone: f64) -> Result<(), LoopOffsetError> {
    let (area, _) = crate::winding::signed_area(after);
    let (was, _) = crate::winding::signed_area(before);
    // the pin's `1e-9` of area: the moved loop encloses nothing
    if area.signum() != was.signum() || area.abs() < zone * zone {
        return Err(LoopOffsetError::Closes);
    }
    Ok(())
}

/// A free curve's offset, as moved before the corners cut or carry it on.
struct Free {
    /// The moved curve (in the plane `z = 0`) and its whole range.
    curve: Curve,
    over: Extent1d,
}

/// The NURBS form, in the plane `z = 0`, of a free curve: a cubic, a conic or a Bézier.
fn free_nurbs(s: &Segment) -> Option<NurbsCurve<3>> {
    let lift = |p: Point2| [p.x, p.y, 0.0];
    let bezier = |pts: &[Point2], weights: Option<Vec<f64>>| {
        let n = pts.len().checked_sub(1)?;
        let mut knots = vec![0.0; n + 1];
        knots.extend(vec![1.0; n + 1]);
        let kv = KnotVector::new(n, knots).ok()?;
        NurbsCurve::new(kv, pts.iter().map(|&p| lift(p)).collect(), weights).ok()
    };
    match *s {
        Segment::Cubic { start, c1, c2, end } => bezier(&[start, c1, c2, end], None),
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => bezier(&[start, apex, end], Some(vec![1.0, weight, 1.0])),
        Segment::Bezier(b) => bezier(b.controls(), None),
        _ => None,
    }
}

/// `s` starting at `x` (its first control point moved there): the pin's `with_start`;
/// `None` where the moved control point makes no segment of its kind.
fn with_start(s: Segment, x: Point2) -> Option<Segment> {
    match s {
        Segment::Line { end, .. } => Some(Segment::line(x, end)),
        Segment::Cubic { c1, c2, end, .. } => Some(Segment::cubic(x, c1, c2, end)),
        Segment::Conic {
            apex, end, weight, ..
        } => Segment::rational(x, apex, end, weight),
        Segment::Bezier(b) => {
            let mut c = b.controls().to_vec();
            if let Some(first) = c.first_mut() {
                *first = x;
            }
            Segment::bezier(&c)
        }
        other => Some(other),
    }
}

/// `s` ending at `x` (its last control point moved there): the pin's `with_end`; `None`
/// where the moved control point makes no segment of its kind.
fn with_end(s: Segment, x: Point2) -> Option<Segment> {
    match s {
        Segment::Line { start, .. } => Some(Segment::line(start, x)),
        Segment::Cubic { start, c1, c2, .. } => Some(Segment::cubic(start, c1, c2, x)),
        Segment::Conic {
            start,
            apex,
            weight,
            ..
        } => Segment::rational(start, apex, x, weight),
        Segment::Bezier(b) => {
            let mut c = b.controls().to_vec();
            if let Some(last) = c.last_mut() {
                *last = x;
            }
            Segment::bezier(&c)
        }
        other => Some(other),
    }
}

/// How a moved free curve ends at a joint.
#[derive(Debug, Clone, Copy, PartialEq)]
enum End {
    /// At its own moved end, met there (a smooth joint).
    Own,
    /// Carried on along its end tangent to the joint by a straight piece.
    Carried,
    /// Cut where it crosses its neighbour, at this parameter of the moved curve.
    Cut(f64),
}

/// One round's moved pieces: each kept segment's joints, and how a free curve ends at them.
struct Round {
    starts: Vec<Point2>,
    ends: Vec<Point2>,
    head: Vec<End>,
    tail: Vec<End>,
}

/// The two sides of a corner as curves to cross: the curve, its range, and whether the
/// corner is at its end.
fn side(s: &Segment, free: Option<&Free>, a: Point2, b: Point2) -> Option<(Curve, Extent1d)> {
    match (s, free) {
        (_, Some(f)) => Some((f.curve.clone(), f.over)),
        (Segment::Line { .. }, None) => {
            let line =
                scx_curve::Line::through(Point3::new(a.x, a.y, 0.0), Point3::new(b.x, b.y, 0.0))
                    .ok()?;
            Some((Curve::Line(line), Extent1d::new(0.0, 1.0)?))
        }
        _ => None,
    }
}

/// Where the moved `p` (the corner at its end) crosses the moved `q` (the corner at its
/// start), nearest the corner: the parameters on each (as fractions of their ranges) and
/// the point. Every crossing is proved unique in its ranges ([`Curve::pair_zeros`]); the one
/// leaving least of `p` behind it and of `q` before it is taken (the pin's `meet`, which
/// sampled instead). `None` where none crosses but at an end (a piece cut to nothing has no
/// length left, the pin's `1e-9`).
fn meet(
    p: (&Curve, Extent1d),
    q: (&Curve, Extent1d),
    zone: f64,
    at: usize,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<([f64; 2], Point2)>, LoopOffsetError> {
    let zeros = match p.0.pair_zeros(
        p.1,
        q.0,
        q.1,
        PairEquations::Crossing { view: Vec3::Z },
        zone,
        budget,
        stop,
    ) {
        Ok(z) => z,
        Err(PropertyError::Exhausted(e)) => return Err(LoopOffsetError::Exhausted(e)),
        Err(PropertyError::Stopped) => return Err(LoopOffsetError::Stopped),
        Err(_) => return Err(LoopOffsetError::Undecided { at }),
    };
    if zeros.iter().any(|z| !z.proved || z.to.is_some()) {
        return Err(LoopOffsetError::Undecided { at });
    }
    let frac = |r: Extent1d, t: f64| (t - r.min()) / r.length();
    let best = zeros
        .iter()
        .map(|z| (z.at, frac(p.1, z.at[0]), frac(q.1, z.at[1])))
        .min_by(|a, b| ((1.0 - a.1) + a.2).total_cmp(&((1.0 - b.1) + b.2)));
    let Some((at_, tp, tq)) = best else {
        return Ok(None);
    };
    if tp <= 1e-9 || tq >= 1.0 - 1e-9 {
        return Ok(None);
    }
    // on a line where one meets it, so a line stays on its line
    let (xp, xq) = (p.0.point(at_[0]), q.0.point(at_[1]));
    let x = match (p.0, q.0) {
        (Curve::Line(_), _) => xp,
        (_, Curve::Line(_)) => xq,
        _ => Point3::new(0.5 * (xp.x + xq.x), 0.5 * (xp.y + xq.y), 0.0),
    };
    Ok(Some((at_, Point2::new(x.x, x.y))))
}

/// [`offset_loop`] for a loop of lines, arcs and free curves (the pin's `offset_segments`).
fn mixed_loop(
    segs: &[Segment],
    d: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Segment>>, LoopOffsetError> {
    let zone = res.zone().mm();
    let n = segs.len();
    // each arc's moved form and each free curve's offset, once
    let mut arcs: Vec<Option<Segment>> = vec![None; n];
    let mut frees: Vec<Option<Free>> = Vec::with_capacity(n);
    for (i, s) in segs.iter().enumerate() {
        frees.push(None);
        match *s {
            Segment::Line { .. } => {}
            Segment::Arc { centre, sense, .. } => {
                let (_, r, _) = arc_parts(s).ok_or(LoopOffsetError::Closes)?;
                let m = moved_radius(r, sense, d, zone)?;
                if let Some(slot) = arcs.get_mut(i) {
                    *slot = Some(Segment::arc(
                        centre,
                        on_circle(centre, s.start(), m),
                        on_circle(centre, s.end(), m),
                        sense,
                    ));
                }
            }
            Segment::Ellipse { .. } | Segment::Circle { .. } => {
                return Err(LoopOffsetError::Ellipse { at: i });
            }
            _ => {
                let form = free_nurbs(s).ok_or(LoopOffsetError::Ellipse { at: i })?;
                let over = form.domain();
                // perf: the certified fit of the offset costs about 0.9-2.0G instructions for one
                // cubic (tests `a_cubic_side_*`), against the app's 16-sample fit; SD row asked of main
                let moved = Curve::Nurbs(std::sync::Arc::new(form))
                    .planar_offset(over, UnitVec3::Z, d, res.approx().mm(), budget, stop)
                    .map_err(|e| LoopOffsetError::offset(i, e))?;
                if let Some(slot) = frees.last_mut() {
                    *slot = Some(Free {
                        curve: moved.curve,
                        over: moved.over,
                    });
                }
            }
        }
    }
    let mut gone = vec![false; n];
    // each round takes at least one line away, or ends
    let round = loop {
        let kept: Vec<usize> = (0..n)
            .filter(|&i| !gone.get(i).copied().unwrap_or(true))
            .collect();
        if kept.len() < 2 {
            return Err(LoopOffsetError::Closes);
        }
        let mut r = Round {
            starts: vec![Point2::new(0.0, 0.0); n],
            ends: vec![Point2::new(0.0, 0.0); n],
            head: vec![End::Own; n],
            tail: vec![End::Own; n],
        };
        let mut into: Vec<(usize, usize)> = Vec::new();
        for (j, &i) in kept.iter().enumerate() {
            let k = kept
                .get((j + kept.len() - 1) % kept.len())
                .copied()
                .ok_or(LoopOffsetError::Closes)?;
            let (Some(prev), Some(s)) = (segs.get(k), segs.get(i)) else {
                return Err(LoopOffsetError::Closes);
            };
            let (Some(tin), Some(tout)) = (tangent(prev, true), tangent(s, false)) else {
                return Err(LoopOffsetError::Closes);
            };
            let adjacent = (k + 1) % n == i;
            let turn = tin.cross(tout);
            let smooth = adjacent && crate::smooth_joint(prev, s);
            let arc = |x: usize| arcs.get(x).copied().flatten();
            let (end, start) = match (arc(k), arc(i)) {
                (Some(a), _) if smooth => (a.end(), a.end()),
                (None, Some(b)) if smooth => (b.start(), b.start()),
                (Some(_), _) | (_, Some(_)) => {
                    return Err(LoopOffsetError::ArcAtCorner { at: i });
                }
                // two sides running back towards each other across a gone tip: the stroke is
                // thinner than the offset (the pin's `1e-9`)
                (None, None) if !adjacent && turn.abs() < 1e-9 => {
                    return Err(LoopOffsetError::Closes);
                }
                // running on smoothly: both move to the same point on the common normal
                (None, None) if smooth => {
                    let m = s.start() + right(tout) * d;
                    (m, m)
                }
                // a corner the offset goes into: cut where they cross, below
                (None, None) if turn * d < 0.0 => {
                    into.push((k, i));
                    (prev.end() + right(tin) * d, s.start() + right(tout) * d)
                }
                // a corner the offset goes round: carried on to the tangents' meet
                (None, None) => {
                    let m = mitre(prev.end(), tin, s.start(), tout, d);
                    if let Some(t) = r.tail.get_mut(k) {
                        *t = End::Carried;
                    }
                    if let Some(h) = r.head.get_mut(i) {
                        *h = End::Carried;
                    }
                    (m, m)
                }
            };
            if let (Some(e), Some(st)) = (r.ends.get_mut(k), r.starts.get_mut(i)) {
                (*e, *st) = (end, start);
            }
        }
        for &(k, i) in &into {
            let (Some(sp), Some(sq)) = (segs.get(k), segs.get(i)) else {
                return Err(LoopOffsetError::Closes);
            };
            let fp = frees.get(k).and_then(Option::as_ref);
            let fq = frees.get(i).and_then(Option::as_ref);
            let get = |v: &[Point2], x: usize| v.get(x).copied().unwrap_or(Point2::new(0.0, 0.0));
            let (Some(cp), Some(cq)) = (
                side(sp, fp, get(&r.starts, k), get(&r.ends, k)),
                side(sq, fq, get(&r.starts, i), get(&r.ends, i)),
            ) else {
                return Err(LoopOffsetError::Undecided { at: i });
            };
            if let Some((at, x)) = meet((&cp.0, cp.1), (&cq.0, cq.1), zone, i, (budget, stop))? {
                if let Some(e) = r.ends.get_mut(k) {
                    *e = x;
                }
                if let Some(st) = r.starts.get_mut(i) {
                    *st = x;
                }
                if fp.is_some()
                    && let Some(t) = r.tail.get_mut(k)
                {
                    *t = End::Cut(at[0]);
                }
                if fq.is_some()
                    && let Some(h) = r.head.get_mut(i)
                {
                    *h = End::Cut(at[1]);
                }
            } else {
                // proved not to cross: they meet where their end tangents do
                let (Some(tp), Some(tq)) = (tangent(sp, true), tangent(sq, false)) else {
                    return Err(LoopOffsetError::Closes);
                };
                let x = mitre(get(&r.ends, k), tp, get(&r.starts, i), tq, 0.0);
                if let Some(e) = r.ends.get_mut(k) {
                    *e = x;
                }
                if let Some(st) = r.starts.get_mut(i) {
                    *st = x;
                }
                if let Some(t) = r.tail.get_mut(k) {
                    *t = End::Carried;
                }
                if let Some(h) = r.head.get_mut(i) {
                    *h = End::Carried;
                }
            }
        }
        let mut more = false;
        for &i in &kept {
            // a line that turned around has been swallowed by its neighbours
            if let Some(Segment::Line { start, end }) = segs.get(i)
                && let (Some(&a), Some(&b)) = (r.starts.get(i), r.ends.get(i))
                && dot(b - a, *end - *start) <= 0.0
                && let Some(g) = gone.get_mut(i)
            {
                *g = true;
                more = true;
            }
        }
        if !more {
            break r;
        }
    };
    let mut out: Vec<Vec<Segment>> = Vec::with_capacity(n);
    for (i, s) in segs.iter().enumerate() {
        if gone.get(i).copied().unwrap_or(true) {
            out.push(Vec::new());
            continue;
        }
        let (Some(&a), Some(&b)) = (round.starts.get(i), round.ends.get(i)) else {
            return Err(LoopOffsetError::Closes);
        };
        out.push(match (*s, arcs.get(i).copied().flatten(), frees.get(i)) {
            (Segment::Line { .. }, ..) => vec![Segment::line(a, b)],
            (_, Some(arc), _) => vec![arc],
            (_, None, Some(Some(f))) => {
                let head = round.head.get(i).copied().unwrap_or(End::Own);
                let tail = round.tail.get(i).copied().unwrap_or(End::Own);
                free_pieces(f, (a, head), (b, tail), i)?
            }
            _ => return Err(LoopOffsetError::Closes),
        });
    }
    let flat: Vec<Segment> = out.iter().flatten().copied().collect();
    keeps_area(segs, &flat, zone)?;
    Ok(out)
}

/// A moved free curve as segments, from joint `a` to joint `b`: its spans over the range the
/// corners leave it ([`End::Cut`]), its ends met at the joints ([`End::Own`], [`End::Cut`]:
/// within the offset's bound and the crossing's tolerance) or carried on to them by a
/// straight piece ([`End::Carried`]).
fn free_pieces(
    f: &Free,
    (a, head): (Point2, End),
    (b, tail): (Point2, End),
    at: usize,
) -> Result<Vec<Segment>, LoopOffsetError> {
    let Curve::Nurbs(form) = &f.curve else {
        return Err(LoopOffsetError::Undecided { at });
    };
    let lo = if let End::Cut(t) = head {
        t
    } else {
        f.over.min()
    };
    let hi = if let End::Cut(t) = tail {
        t
    } else {
        f.over.max()
    };
    let range = Extent1d::new(lo, hi).ok_or(LoopOffsetError::Closes)?;
    let cut = if range == form.domain() {
        (**form).clone()
    } else {
        form.trimmed(range).map_err(|_| LoopOffsetError::Closes)?
    };
    let flat = NurbsCurve::new(
        cut.knot_vector().clone(),
        cut.points().iter().map(|p| [p[0], p[1]]).collect(),
        cut.weights().map(<[f64]>::to_vec),
    )
    .map_err(|_| LoopOffsetError::Closes)?;
    let mut spans = nurbs_segments(&flat).map_err(|cause| LoopOffsetError::Pieces { at, cause })?;
    let snap = LoopOffsetError::Pieces {
        at,
        cause: NurbsSegmentsError::Span { index: 0 },
    };
    let mut out = Vec::with_capacity(spans.len() + 2);
    if head == End::Carried {
        if let Some(first) = spans.first() {
            out.push(Segment::line(a, first.start()));
        }
    } else if let Some(first) = spans.first_mut() {
        *first = with_start(*first, a).ok_or(snap)?;
    }
    let carried_end = if tail == End::Carried {
        spans.last().map(|last| Segment::line(last.end(), b))
    } else {
        if let Some(last) = spans.last_mut() {
            *last = with_end(*last, b).ok_or(snap)?;
        }
        None
    };
    out.extend(spans);
    out.extend(carried_end);
    Ok(out)
}
