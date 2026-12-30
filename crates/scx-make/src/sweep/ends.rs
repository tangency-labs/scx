// Written for solidcorex. Apache-2.0.
//! A plain sweep whose path comes back onto the plane it left (the pin's
//! `sections_back_to_back`, solidcore `prism/profile.rs`, and the app's `swept_open`, #25022).
//!
//! An open path that comes back onto the profile's plane, heading the way it set out, less
//! than the profile's width from where it started, leaves the two caps in one plane facing
//! opposite ways. Where they share area the solid goes on through the plane: swept in one
//! piece, two faces would bound nothing there. [`ends_share_area`] decides it: the end's
//! normal points the start's way, every corner of the profile's box placed at the end lies
//! within the zone of the start's plane, and the profile carried into the start's plane by
//! the end's placement meets the profile in area (`scx_planar::regions_overlap`, exact for the lines,
//! arcs and circles the plain sweep takes). Then [`plain`] sweeps the path in two stretches,
//! cut at the joint in its middle (each stretch the same way, so a stretch that again ends
//! back to back is cut again), and unites them: the union drops what the caps share. A
//! closed path has no caps, a path of one piece no joint, and a path with a corner keeps
//! the one-piece sweep (the pin's corner route mitres runs it then joins).
//!
//! The same split takes a smooth open path that comes back near itself anywhere (PF4127): a
//! section square to the path carried through the tube it swept before (a U-turn's leg
//! running back past the start, an arc of over half a turn with a line after it) makes walls
//! that cross each other. The self-clearance guard of the oblique sweep (PF2805, module
//! `clear`), read with the profile's box for its hull ([`sections_apart`]), decides it up
//! front: where it does not prove every two parts of the path apart, the path is swept in
//! halves and united, each half held to the guard again; a half of one piece the guard does
//! not prove clear is refused [`Refusal::MeetsItself`]. The pin builds such a sweep in one
//! piece, its walls through each other (`docs/12` `sweep-overlaps-itself`).

use core::ops::Range;

use scx_boolean::{BooleanError, BooleanOp, boolean_with};
use scx_brep::op::Cx;
use scx_brep::op::MergeFaces;
use scx_brep::{Brep, Changes, FaceId, Origin, VertexId};
use scx_num::budget::{Budget, Stop as Stopping, Stopped};
use scx_num::certified::gamma;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_planar::{Region, RegionBooleanError, Segment};

use super::cornered::{Every, left_of};
use super::ring::Ring;
use super::walls::crossing::{Asks, Swept, charge, clear};
use super::walls::{self, SweepFaces};
use super::within::{Within, part};
use super::{PathFrame, Placement, Shape, placements};
use crate::Made;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::frames::{Path, Piece, Stop, frames};
use crate::revolve::Wall;

/// The plain sweep of `profile`, placed in `plane`, along `path` (module docs), with the runs
/// `joins` asks for joined ([`sweep_joined`](crate::sweep_joined)).
pub(super) fn plain(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    halves(profile, joins, plane, path, false, cx)
}

/// The plain sweep along `path`, one with a corner or closed, its runs cut at their corners
/// (`cut`, with what the path is to the section, where that was read) or its walls in one piece. Two pieces found to meet are one volume of the union of
/// the runs between their corners (issue 638); most paths have none. An error is no such finding
/// and ends the sweep. `asks` is one allowance for all that is asked of the pieces that come back
/// to each other, over every run and both ways of building.
pub(super) fn legs(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    (path, (cut, ring)): (&Path, (bool, Option<Ring>)),
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let swept = if cut {
        super::cornered::plain(profile, joins, plane, (path, ring), asks, cx)?
    } else {
        let made = walls::build(profile, joins, plane, path, *cx.doc)?;
        clear(made, profile, plane, path, asks, cx)?
    };
    match swept {
        Swept::Made(made) => Ok(made),
        Swept::Meet(met) => {
            super::cornered::parted(profile, joins, plane, (path, ring), met, asks, cx)
        }
    }
}

/// [`plain`] past its bent and cornered routes: the walls in one piece, or (a smooth open path
/// whose ends lie back to back, or whose sections are not proved apart) two halves cut at the
/// middle joint and united (module docs). `half` is whether `path` is such a half: a half of
/// one piece is held to the guard too, and refused [`Refusal::MeetsItself`] where it is not
/// proved clear, so a split never stands on a piece it assumed clear.
fn halves(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    half: bool,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    // a closed path started inside a piece is swept as from its first corner, the piece
    // whole, before any route is chosen: the route and its result do not depend on where the
    // path starts (PF4039, module `started`)
    if let Some(r) = super::started::restarted(path, plane, res)? {
        let made = plain(profile, joins, &r.plane, &r.path, cx).map_err(|e| r.error(e))?;
        return Ok(Made {
            body: made.body,
            faces: r.named(made.faces),
        });
    }
    let closed = path.is_closed(res);
    if super::bent::takes(profile, plane, path, res.zone().mm(), closed)? {
        // round a closed path (no corner, no hole: [`super::bent::takes`]) the parts are the
        // swept point set, so its stretches' walls may be buried; on an open path the unions
        // are strict
        let axes = (plane.x().as_vec(), plane.y().as_vec());
        let mut budget = cx.budget();
        let mut asks = Asks::new(&mut budget);
        let right =
            super::cornered::flat_cuts_right(path, profile, axes, (&[], &[]), &mut asks, cx);
        cx.scratch.note_charged(budget.used().min(budget.limit()));
        let flat = right?;
        // the parts are built of what that left; what they charge is noted as they do
        let mut rest = Budget::new(budget.remaining());
        let mut made = cx.metered(&mut rest, |cx| {
            super::bent::plain(profile, joins, plane, path, closed, cx)
        })?;
        super::cornered::cut_flat(&made.body, flat, &mut made.faces.warnings);
        return Ok(made);
    }
    let mut budget = cx.budget();
    let mut asks = Asks::new(&mut budget);
    let mut pay = |n: usize| charge(&mut asks, n as u64, cx.stop);
    let made = match super::cornered::takes_region(profile, plane, path, res, &mut pay) {
        Ok(cut) if cut.0 || closed || path.corners().next().is_some() => {
            Some(legs(profile, joins, plane, (path, cut), &mut asks, cx))
        }
        Ok(_) => None,
        Err(e) => Some(Err(e)),
    };
    cx.scratch.note_charged(budget.used().min(budget.limit()));
    if let Some(made) = made {
        return made;
    }
    let pieces: Vec<Piece> = path.joints().map(|(p, _, _)| *p).collect();
    if pieces.len() < 2 {
        if half {
            sections_apart(profile, plane, path, res.zone().mm())?.map_err(MakeError::Refused)?;
        }
        return walls::build(profile, joins, plane, path, doc);
    }
    let end = place_end(path, plane, doc)?;
    // PF4127: a path that comes back near itself carries the section through the tube it
    // swept before (the pin builds that body overlapping itself, `docs/12`
    // `sweep-overlaps-itself`); where the guard does not prove the sections apart, the halves
    // are united, which keeps the swept set. Decided up front from the guard's verdict. Only
    // a path whose tangent turns past half a turn is read: below it the tangents lie in an open
    // hemisphere, the path runs on along its middle direction and never turns back into the
    // tube behind it, and the sections the guard cannot part there are the walls' own folds
    // at an axis (`TightArc`, module `bent`), which the one-piece walls build.
    // perf: the guard (PF2805, module `clear`) runs only on smooth open paths turning past half
    // a turn whose ends do not lie back to back
    if !ends_share_area(profile, plane, &end, cx)?
        && (path.tangent_turn() <= core::f64::consts::PI * (1.0 + gamma(4))
            || sections_apart(profile, plane, path, res.zone().mm())?.is_ok())
    {
        return walls::build(profile, joins, plane, path, doc);
    }
    let middle = pieces.len() / 2;
    let (head, tail) = pieces.split_at(middle);
    let head = part(path, head, |q| q, res)?;
    let tail = part(path, tail, |q| middle + q, res)?;
    let joint = place_end(&head, plane, doc)?;
    let tail_plane = Frame::new(
        joint.at,
        joint.apply(plane.z().as_vec()),
        joint.apply(plane.x().as_vec()),
    )
    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let halved = |half: &Path, from: Range<usize>, pose: &Frame, cx: &mut Cx<'_>| {
        let within = Within::new(path, half, from);
        halves(profile, joins, pose, half, true, cx).map_err(|e| within.error(e))
    };
    let first = halved(&head, 0..middle, plane, cx)?;
    let second = halved(&tail, middle..pieces.len(), &tail_plane, cx)?;
    // both halves are the sweep's own: merge across their construction edges
    let joined = boolean_with(
        &first.body,
        &second.body,
        BooleanOp::Union,
        MergeFaces::AcrossOperandEdges,
        cx,
    )
    .map_err(|e| match e {
        BooleanError::Cancelled => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::EndsJoin(e)),
    })?;
    let mut budget = cx.budget();
    let mut asks = Asks::new(&mut budget);
    let union = (&joined.body, &joined.changes);
    let faces = carried(
        [&first, &second],
        union,
        res.zone().mm(),
        &mut asks,
        cx.stop,
    );
    cx.scratch.note_charged(budget.used().min(budget.limit()));
    let mut faces = faces?;
    // what the union itself left out, already on its body's entities (PF3374)
    faces
        .warnings
        .extend(joined.report.warnings.iter().copied());
    Ok(Made {
        body: joined.body,
        faces,
    })
}

/// The self-clearance guard (PF2805, module `clear`) read for `profile` square to `path` at its
/// start in `plane` (PF4127): the profile's box corners (lines by their ends, arcs and
/// circles by their whole circle's box, [`extent`]; any other loop the square about the
/// origin of its farthest point's distance, [`walls::farthest`]) stand for its hull: every
/// quantity the guard reads of the hull (distance from the start, in-plane width, spread
/// along the plane's axes) is convex, so the box's corners bound the profile's.
/// `Ok(Err(MeetsItself))` where two parts of the path are not proved apart.
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
fn sections_apart(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> Result<Result<(), Refusal>, MakeError> {
    let drawn = walls::farthest(profile.outer().segments());
    // a loop with other segment kinds: the square of its farthest point (a bound, not a retry)
    let (lo, hi) = match extent(profile) {
        Some(b) => b,
        None => (Point2::new(-drawn, -drawn), Point2::new(drawn, drawn)),
    };
    let (o, x, y) = (plane.origin(), plane.x().as_vec(), plane.y().as_vec());
    let hull: Vec<Point3> = [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)]
        .into_iter()
        .map(|q| o + x * q.x + y * q.y)
        .collect();
    let [first] = *frames(path, &[Stop::At(0.0)])
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
        .as_slice()
    else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    super::along::sections_apart(path, plane, &first, (drawn, &hull, &[]), zone, true)
}

/// The plain sweep's placement at `path`'s end.
fn place_end(path: &Path, plane: &Frame, doc: scx_brep::Document) -> Result<Placement, MakeError> {
    let placed = placements(
        path,
        plane.z(),
        &PathFrame::Shaped(Shape::PLAIN),
        &[Stop::At(1.0)],
        &doc,
    )?;
    placed
        .first()
        .copied()
        .ok_or(MakeError::Defect(Defect::PlaneFrame))
}

/// Whether `profile` drawn in `plane` and drawn where `end` places it lie back to back in one
/// plane and share area there (the pin's `sections_back_to_back` at the zone, module docs).
pub(super) fn ends_share_area(
    profile: &Region,
    plane: &Frame,
    end: &Placement,
    cx: &mut Cx<'_>,
) -> Result<bool, MakeError> {
    let res = profile.resolution();
    let zone = res.zone().mm();
    let (o, x, y, n) = (
        plane.origin(),
        plane.x().as_vec(),
        plane.y().as_vec(),
        plane.z().as_vec(),
    );
    if end.apply(n).dot(n).partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return Ok(false);
    }
    let Some((lo, hi)) = extent(profile) else {
        return Ok(false);
    };
    let world = |q: Point2| o + x * q.x + y * q.y;
    for c in [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)] {
        if (end.place(world(c)) - o).dot(n).abs() > zone {
            return Ok(false);
        }
    }
    // the end's placement within the plane: a turn by the angle of the placed x axis and a
    // shift to the placed origin
    let xe = end.apply(x);
    let (c, s) = (xe.dot(x), xe.dot(y));
    let len = scx_num::fmath::hypot(c, s);
    if len.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return Ok(false);
    }
    let (c, s) = (c / len, s / len);
    let shift = end.place(o) - o;
    let (dx, dy) = (shift.dot(x), shift.dot(y));
    let moved = |segs: &[Segment]| turned(segs, (c, s), (dx, dy));
    let (Some(outer), Some(holes)) = (
        moved(profile.outer().segments()),
        profile
            .holes()
            .iter()
            .map(|h| moved(h.segments()))
            .collect::<Option<Vec<_>>>(),
    ) else {
        // a segment the plain sweep does not take: its walls refuse it
        return Ok(false);
    };
    let placed = Region::new(outer, holes, res)?;
    let mut budget = cx.budget();
    scx_planar::regions_overlap(profile, &placed, res, &mut budget, cx.stop).map_err(|e| match e {
        RegionBooleanError::Stopped => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::EndsOverlap(e)),
    })
}

/// The box of the profile's outer loop: lines by their ends, arcs and circles by their whole
/// circle's box (a box that holds the profile is all the plane test needs).
fn extent(profile: &Region) -> Option<(Point2, Point2)> {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut add = |p: Point2, r: f64| {
        lo = Point2::new(lo.x.min(p.x - r), lo.y.min(p.y - r));
        hi = Point2::new(hi.x.max(p.x + r), hi.y.max(p.y + r));
    };
    for g in profile.outer().segments() {
        match *g {
            Segment::Line { start, end } => {
                add(start, 0.0);
                add(end, 0.0);
            }
            Segment::Arc { centre, start, .. } => add(centre, centre.distance(start)),
            Segment::Circle { centre, radius, .. } => add(centre, radius),
            _ => return None,
        }
    }
    (lo.x <= hi.x && lo.y <= hi.y).then_some((lo, hi))
}

/// The roles of the united body's faces: the head's (operand 0) and the tail's (operand 1)
/// carried through the union's changes, each wall and cap to every face left of it: the other
/// stretch may run through it, and what it leaves may be one face with a wall beside it. The
/// start cap is the head's, the end cap the tail's; a cap the other covers entirely is gone.
///
/// # Errors
///
/// [`Unsupported::EndsWallLost`] for a wall no face is left of; [`Unsupported::CrossingWork`] where
/// `asks`, which pays for each change and each wall before it is read, is spent.
fn carried(
    [head, tail]: [&Made<SweepFaces>; 2],
    (body, changes): (&Brep, &Changes),
    zone: f64,
    asks: &mut Asks<'_>,
    stop: &Stopping,
) -> Result<SweepFaces, MakeError> {
    // where operand `k`'s vertex went: as the union says, else the united body's vertex within
    // the zone of it (one vertex under the resolution; the union does not say so when the
    // tool's vertex lands on the other half's)
    let vertex = |k: usize, v: VertexId| {
        super::cornered::vertex_taken(body, changes, k, v).or_else(|| {
            let at = if k == 0 { head } else { tail }.body.vertex(v)?.point();
            body.vertices()
                .map(|u| (u.point().distance(at), u.id()))
                .filter(|(d, _)| *d <= zone)
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|(_, u)| u)
        })
    };
    let (head, tail) = (&head.faces, &tail.faces);
    let every = Every::of(&changes.faces, asks, stop)?;
    let first = |f: FaceId| every.left(f);
    let second = |g: FaceId| every.right(g);
    let sides = head
        .walls
        .iter()
        .map(|w| (w, &first as &dyn Fn(FaceId) -> Vec<FaceId>))
        .chain(
            tail.walls
                .iter()
                .map(|w| (w, &second as &dyn Fn(FaceId) -> Vec<FaceId>)),
        );
    let mut walls = Vec::with_capacity(head.walls.len() + tail.walls.len());
    for (k, (side, map)) in sides.enumerate() {
        let lost = || MakeError::Unsupported(Unsupported::EndsWallLost { piece: k });
        let mut left = |w: &Wall| {
            charge(asks, w.count().max(1) as u64, stop)?;
            left_of(w, map).ok_or_else(lost)
        };
        let loops = side.iter().map(|lp| lp.iter().map(&mut left).collect());
        walls.push(loops.collect::<Result<Vec<Vec<Wall>>, MakeError>>()?);
    }
    Ok(SweepFaces {
        start: every.capped(&head.start, &[]),
        end: every.capped(&[], &tail.end),
        walls,
        corners: Vec::new(),
        basis: None,
        // each warning once, on what the union made of its entity (its first face, the vertex
        // it went to or lies within the zone of), else on the union's first solid region: what
        // a half left out stays said (PF3374)
        warnings: {
            let solid = super::cornered::solid_of(body);
            let mut w =
                super::cornered::warned(head.warnings.clone(), &first, &|v| vertex(0, v), solid);
            w.extend(super::cornered::warned(
                tail.warnings.clone(),
                &second,
                &|v| vertex(1, v),
                solid,
            ));
            w
        },
    })
}

/// Where face `f` of a Boolean's left operand (operand 0, the body it was built in) went:
/// itself where the body keeps it, else the face it merged into, else the new face made
/// from it (merged with another into a new one).
pub(super) fn kept(body: &Brep, changes: &Changes, f: FaceId) -> Option<FaceId> {
    if body.face(f).is_some() {
        return Some(f);
    }
    changes
        .faces
        .merged
        .iter()
        .find(|m| m.absorbed.contains(&f))
        .map(|m| m.survivor)
        .or_else(|| {
            // merged with another into a new face (a lead's wall the cut leaves on it)
            changes
                .faces
                .created
                .iter()
                .find(|(_, os)| os.contains(Origin::Face(f)))
                .map(|(id, _)| *id)
        })
}

/// `segs` turned by the rotation `(cos, sin)` and then moved by `(dx, dy)`, every point,
/// centre and seam as the plane's points are; `None` for a kind other than a line, an arc
/// or a circle.
pub(super) fn turned(
    segs: &[Segment],
    (c, s): (f64, f64),
    (dx, dy): (f64, f64),
) -> Option<Vec<Segment>> {
    let map = |p: Point2| Point2::new(dx + c * p.x - s * p.y, dy + s * p.x + c * p.y);
    segs.iter()
        .map(|g| match *g {
            Segment::Line { start, end } => Some(Segment::Line {
                start: map(start),
                end: map(end),
            }),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Some(Segment::Arc {
                centre: map(centre),
                start: map(start),
                end: map(end),
                sense,
            }),
            Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            } => Some(Segment::Circle {
                centre: map(centre),
                radius,
                seam: Vec2::new(c * seam.x - s * seam.y, s * seam.x + c * seam.y).normalized()?,
                sense,
            }),
            _ => None,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    //! The pin's `a_section_drawn_twice_in_one_plane_lies_back_to_back_where_the_two_share_area`
    //! (#25022): a triangle with legs 0.3 and 0.7 drawn on the plane x = 0 and again where a
    //! placement carries it.

    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::vector3d::{Point3, UnitVec3, Vec3};

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// The plane x = 0 through (0, 1.25, 12), heading -x, its x axis +y and y axis -z.
    fn start() -> Frame {
        Frame::new(
            Point3::new(0.0, 1.25, 12.0),
            v(-1.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
        )
        .unwrap()
    }

    /// The placement taking `start()` to the frame at `origin` with axes `x`, `z`.
    fn to(origin: Point3, z: Vec3, x: Vec3) -> Placement {
        let (s, e) = (start(), Frame::new(origin, z, x).unwrap());
        let (sx, sy, sz) = (s.x().as_vec(), s.y().as_vec(), s.z().as_vec());
        let (ex, ey, ez) = (e.x().as_vec(), e.y().as_vec(), e.z().as_vec());
        // m = E S^T, by its columns: the images of the world axes
        let col = |w: Vec3| ex * sx.dot(w) + ey * sy.dot(w) + ez * sz.dot(w);
        Placement {
            from: s.origin(),
            at: e.origin(),
            m: [
                col(v(1.0, 0.0, 0.0)),
                col(v(0.0, 1.0, 0.0)),
                col(v(0.0, 0.0, 1.0)),
            ],
        }
    }

    fn polygon(points: &[Point2]) -> Region {
        let segs = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        Region::new(segs, vec![], Document::default().resolution()).unwrap()
    }

    fn tri() -> Region {
        polygon(&[
            Point2::new(0.0, 0.0),
            Point2::new(-0.3, 0.0),
            Point2::new(0.0, 0.7),
        ])
    }

    fn shares(profile: &Region, end: &Placement) -> bool {
        let d = Document::default();
        ends_share_area(profile, &start(), end, &mut PlainCx::new().cx(&d)).unwrap()
    }

    fn along(by: f64) -> Placement {
        to(
            Point3::new(0.0, 1.25 + by, 12.0),
            v(-1.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
        )
    }

    /// A bar reaching past the axis of the bend its path ends with, a corner before that: what the
    /// corner's reading took is out of what the parts may take, and is counted once, whether it
    /// answers or not.
    #[test]
    fn the_corners_reading_and_the_parts_share_one_allowance() {
        let q = Point3::new;
        let pieces = [
            Piece::Line {
                from: q(-30.0, 0.0, 0.0),
                to: Point3::ORIGIN,
            },
            Piece::Line {
                from: Point3::ORIGIN,
                to: q(0.0, 30.0, 0.0),
            },
            Piece::Arc {
                centre: q(-2.0, 30.0, 0.0),
                axis: UnitVec3::Z,
                start: q(0.0, 30.0, 0.0),
                angle: core::f64::consts::FRAC_PI_2,
            },
        ];
        let doc = Document::default();
        let path = Path::new(&pieces, doc.resolution()).unwrap();
        let plane = Frame::new(q(-30.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let bar = polygon(&[
            Point2::new(-1.0, 0.0),
            Point2::new(3.0, 0.0),
            Point2::new(3.0, 1.0),
            Point2::new(-1.0, 1.0),
        ]);
        let joins = [vec![false; 4]];
        let zone = doc.resolution().zone().mm();
        assert!(crate::sweep::bent::takes(&bar, &plane, &path, zone, false).unwrap());
        let swept = |limit: u64| {
            let mut own = PlainCx::with_budget(limit);
            let mut cx = own.cx(&doc);
            let made = halves(&bar, &joins, &plane, &path, false, &mut cx);
            (made.map(|_| ()), cx.scratch.charged())
        };
        let (made, all) = swept(u64::MAX);
        made.unwrap();
        // the reading alone, and the parts alone
        let mut budget = Budget::unlimited();
        let axes = (plane.x().as_vec(), plane.y().as_vec());
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let mut asks = Asks::new(&mut budget);
        crate::sweep::cornered::flat_cuts_right(&path, &bar, axes, (&[], &[]), &mut asks, &cx)
            .unwrap();
        let reading = budget.used();
        crate::sweep::bent::plain(&bar, &joins, &plane, &path, false, &mut cx).unwrap();
        let parts = cx.scratch.charged();
        assert_eq!(all, reading + parts);
        // the least the parts build with, alone
        let enough = |limit: u64| {
            let mut own = PlainCx::with_budget(limit);
            let mut cx = own.cx(&doc);
            crate::sweep::bent::plain(&bar, &joins, &plane, &path, false, &mut cx).is_ok()
        };
        let (mut short, mut least) = (0, all.max(1));
        while !enough(least) {
            (short, least) = (least, 2 * least);
        }
        while least - short > 1 {
            let mid = short + (least - short) / 2;
            if enough(mid) {
                least = mid;
            } else {
                short = mid;
            }
        }
        let (made, used) = swept(reading + least);
        assert!(
            made.is_ok(),
            "{made:?}: {used}, {reading} and {least} of {parts}"
        );
        // enough for either, not for both
        let (made, used) = swept(reading + least - 1);
        assert!(made.is_err());
        assert!(used >= reading && used <= reading + parts, "{used}");
        let (made, used) = swept(reading.max(least));
        assert!(made.is_err(), "{reading} {least}");
        assert!(used >= reading, "{used}");
        // the reading itself short: counted once
        let (made, used) = swept(reading - 1);
        assert!(
            matches!(
                made,
                Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))
            ),
            "{made:?}"
        );
        assert_eq!(used, reading - 1);
    }

    #[test]
    fn a_section_drawn_twice_in_one_plane_lies_back_to_back_where_the_two_share_area() {
        assert!(shares(&tri(), &along(-0.22)));
        // a rounding off the plane, as a sweep's end reports it
        let rounded = to(
            Point3::new(7e-17, 1.03, 12.0),
            v(-1.0, 1e-16, 0.0),
            v(1.2e-16, 1.0, 0.0),
        );
        assert!(shares(&tri(), &rounded));
        // a whole leg along the two share a corner point alone; farther along they are apart
        assert!(!shares(&tri(), &along(-0.3)));
        assert!(!shares(&tri(), &along(-0.5)));
        // the same place: every point shared
        assert!(shares(&tri(), &along(0.0)));
        // off the plane by a thousandth
        let lifted = to(
            Point3::new(1e-3, 1.03, 12.0),
            v(-1.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
        );
        assert!(!shares(&tri(), &lifted));
        // facing the other way: the path came back heading against its start
        let facing = to(
            Point3::new(0.0, 1.03, 12.0),
            v(1.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
        );
        assert!(!shares(&tri(), &facing));
        // leaning one degree about the plane's line through the section: about 0.01 off it
        let (sin, cos) = scx_num::fmath::sin_cos(PI_180);
        let leaning = to(
            Point3::new(0.0, 1.03, 12.0),
            v(-cos, sin, 0.0),
            v(sin, cos, 0.0),
        );
        assert!(!shares(&tri(), &leaning));
        // turned in the plane: a square a quarter turn about its own centre covers itself
        let sq = polygon(&[
            Point2::new(-1.0, -1.0),
            Point2::new(1.0, -1.0),
            Point2::new(1.0, 1.0),
            Point2::new(-1.0, 1.0),
        ]);
        let turned = to(
            Point3::new(0.0, 1.25, 12.0),
            v(-1.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
        );
        assert!(shares(&sq, &turned));
        // a bar 4 by 1 turned a quarter turn and moved 5 across itself: clear of where it was
        let bar = polygon(&[
            Point2::new(-2.0, -0.5),
            Point2::new(2.0, -0.5),
            Point2::new(2.0, 0.5),
            Point2::new(-2.0, 0.5),
        ]);
        let away = to(
            Point3::new(0.0, 6.25, 12.0),
            v(-1.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
        );
        assert!(!shares(&bar, &away));
    }

    const PI_180: f64 = core::f64::consts::PI / 180.0;
}
