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

use scx_boolean::{BooleanError, BooleanOp, boolean_with};
use scx_brep::op::Cx;
use scx_brep::op::MergeFaces;
use scx_brep::{Brep, Changes, Entity, FaceId, Operand, Origin};
use scx_num::budget::Stopped;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, RegionBooleanError, Segment};

use super::walls::{self, SweepFaces};
use super::{PathFrame, Placement, Shape, placements};
use crate::Made;
use crate::error::{Defect, JoinedRoute, MakeError, Unsupported};
use crate::frames::{Path, Piece, Stop};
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
    let doc = *cx.doc;
    let res = doc.resolution();
    if super::bent::takes(profile, plane, path, res.zone().mm(), path.is_closed(res))? {
        if walls::Profile::Region(profile).has_run(joins) {
            return Err(MakeError::Unsupported(Unsupported::JoinedRun {
                route: JoinedRoute::Bent,
            }));
        }
        return super::bent::plain(profile, plane, path, cx);
    }
    if super::cornered::takes(path, res) {
        return super::cornered::plain(profile, joins, plane, path, cx);
    }
    let pieces: Vec<Piece> = path.joints().map(|(p, _, _)| *p).collect();
    if pieces.len() < 2 || path.is_closed(res) || path.corners().next().is_some() {
        return walls::build(profile, joins, plane, path, doc);
    }
    let end = place_end(path, plane, doc)?;
    if !ends_share_area(profile, plane, &end, cx)? {
        return walls::build(profile, joins, plane, path, doc);
    }
    let (head, tail) = pieces.split_at(pieces.len() / 2);
    let head = path.alike(head, res)?;
    let tail = path.alike(tail, res)?;
    let joint = place_end(&head, plane, doc)?;
    let tail_plane = Frame::new(
        joint.at,
        joint.apply(plane.z().as_vec()),
        joint.apply(plane.x().as_vec()),
    )
    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let first = plain(profile, joins, plane, &head, cx)?;
    let second = plain(profile, joins, &tail_plane, &tail, cx)?;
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
    let faces = carried(&first.faces, &second.faces, &joined.body, &joined.changes)?;
    Ok(Made {
        body: joined.body,
        faces,
    })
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
/// carried through the union's changes. The start cap is the head's, the end cap the tail's;
/// a cap the other covers entirely is gone.
fn carried(
    head: &SweepFaces,
    tail: &SweepFaces,
    body: &Brep,
    changes: &Changes,
) -> Result<SweepFaces, MakeError> {
    let first = |f: FaceId| kept(body, changes, f);
    let second = |g: FaceId| taken(changes, g);
    let mut walls = Vec::with_capacity(head.walls.len() + tail.walls.len());
    for (k, (side, map)) in head
        .walls
        .iter()
        .map(|w| (w, &first as &dyn Fn(FaceId) -> Option<FaceId>))
        .chain(
            tail.walls
                .iter()
                .map(|w| (w, &second as &dyn Fn(FaceId) -> Option<FaceId>)),
        )
        .enumerate()
    {
        let lost = || MakeError::Unsupported(Unsupported::EndsWallLost { piece: k });
        let mut piece = Vec::with_capacity(side.len());
        for lp in side {
            let mut row = Vec::with_capacity(lp.len());
            for w in lp {
                row.push(match *w {
                    Wall::OnAxis => Wall::OnAxis,
                    Wall::Buried => Wall::Buried,
                    Wall::Face(f) => Wall::Face(map(f).ok_or_else(lost)?),
                    Wall::Split { before, after } => Wall::Split {
                        before: map(before).ok_or_else(lost)?,
                        after: map(after).ok_or_else(lost)?,
                    },
                });
            }
            piece.push(row);
        }
        walls.push(piece);
    }
    Ok(SweepFaces {
        start: head.start.and_then(first),
        end: tail.end.and_then(second),
        walls,
        corners: Vec::new(),
        basis: None,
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

/// Where face `g` of a Boolean's right operand (operand 1) went: the face made from it, else
/// the face it merged into.
pub(super) fn taken(changes: &Changes, g: FaceId) -> Option<FaceId> {
    let o = Origin::Operand(Operand::from_raw(1), Entity::Face(g));
    changes
        .faces
        .created
        .iter()
        .find(|(_, os)| os.contains(o))
        .map(|(id, _)| *id)
        .or_else(|| {
            changes
                .faces
                .merged
                .iter()
                .find(|m| m.taken.contains(&o))
                .map(|m| m.survivor)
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
    use scx_num::vector3d::{Point3, Vec3};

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
