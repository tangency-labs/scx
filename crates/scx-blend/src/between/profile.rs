// Written for solidcorex. Apache-2.0.
//! The free side of a filling between straight walls, square to the axes: the ball's arc between
//! its two contacts, or another section between the same two.
//!
//! The contacts are the ball's whatever the section, so a chord is the chamfer whose edges are the
//! round's. The other sections come from the definition itself
//! ([`Blend::section_at`](scx_surface::blend::Blend::section_at)), read once on the walls' own
//! cylinders and planes: rational Bézier curves tangent to both walls, and for a smooth one with
//! their curvature too. Along straight walls every section is the same, so the free side is that
//! curve extruded, exactly: a plane for a chord, a cylinder over the curve otherwise.
//!
//! A smooth section leaves the walls so slowly that a union may not tell where it parts from them.
//! So the filling is united with the body on the curve's chord, which leaves them at an angle, and
//! the curve takes the chord's place after ([`bent`]). Where anything of the body lies between the
//! chord and the curve the filling is united as it is instead: which of the two is told by the
//! shape, before either is made ([`chord`](super::chord)).

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, EdgeUse, FaceId, LoopRecord, UseGeom};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;
use scx_surface::blend::{
    Blend, Fullness, Section, SectionMemo, Side, Size, StationCache, Support,
};
use scx_surface::{Cylinder, Plane, Surface, pcurve_of};

use super::lid::Work;
use super::section::{Ball, Pair, Shape, waist};
use super::wall::{self, Seat};
use super::{BetweenError, Budget};

/// How many control points a section is read on for how far it stays off the other: its own
/// polygon, cut in half until there are as many.
const READ: usize = 128;

/// What drawing two free sides and telling them apart ([`apart`]) costs, one of them at least a
/// curve: both are read on some [`READ`] points and more, each held against the hull of the other.
pub(super) const APART: u64 = 16 * READ as u64;

/// How many points of a curve's hull tell what lies between it and its chord.
const HULL: usize = 16;

/// The free side of one round.
#[derive(Debug, Clone)]
pub(super) enum Free {
    /// The ball's arc.
    Arc,
    /// The straight line between the contacts.
    Chord,
    /// A curve between them.
    Curve(Bow),
}

/// A rational Bézier curve from the contact on the first wall to the one on the second.
#[derive(Debug, Clone)]
pub(super) struct Bow {
    points: Vec<Point2>,
    weights: Vec<f64>,
}

impl Free {
    /// The free side `ask` wants beside `ball`, between the walls of `pair`.
    pub(super) fn of(
        pair: &Pair,
        ball: &Ball,
        section: Section,
        ask: usize,
        cx: &Cx<'_>,
    ) -> Result<Self, BetweenError> {
        match section {
            Section::Circle => Ok(Self::Arc),
            Section::Chord => Ok(Self::Chord),
            // it is drawn to where two flat walls would meet, and one of these bends: it would miss
            // the circle it is asked to touch, so `blend` refuses it there too
            Section::Smooth {
                fullness: Fullness::LeadIn(_),
                ..
            } => Err(BetweenError::Section { ask }),
            _ => Bow::of(pair, ball, section, cx)
                .map(Self::Curve)
                .ok_or(BetweenError::Section { ask }),
        }
    }

    /// The piece of the filling's outline from the contact `from` to the contact `to` of `ball`,
    /// the filling on its left. A curve no segment holds stands there as its chord until the
    /// filling is made ([`bent`]).
    pub(super) fn segment(&self, ball: &Ball, [from, to]: [Point2; 2]) -> Segment {
        match self {
            Self::Arc => Segment::arc(ball.centre, from, to, Sense::Reversed),
            Self::Chord | Self::Curve(_) => Segment::line(from, to),
        }
    }

    /// Whether it bends away from the chord by more than `zone`, for one that is to bend.
    pub(super) fn bends(&self, ball: &Ball, zone: f64) -> bool {
        match self {
            Self::Arc => ball.bow() > zone,
            Self::Chord => true,
            Self::Curve(bow) => bow.height() > zone,
        }
    }

    /// Its middle.
    pub(super) fn middle(&self, ball: &Ball) -> Point2 {
        let [a, b] = ball.feet;
        let half = a + (b - a) * 0.5;
        match self {
            Self::Arc => {
                let out = half - ball.centre;
                ball.centre + out * (ball.radius / out.length())
            }
            Self::Chord => half,
            Self::Curve(bow) => bow.middle().unwrap_or(half),
        }
    }

    /// Control points of it, within a hair of it: it lies in their hull.
    fn read(&self, ball: &Ball) -> Vec<Point2> {
        match self {
            Self::Arc => Bow::arc(ball).map_or_else(|| ball.feet.to_vec(), |b| b.fine(READ)),
            Self::Chord => ball.feet.to_vec(),
            Self::Curve(bow) => bow.fine(READ),
        }
    }
}

/// How far the free sides of the balls in front and behind stay apart: zero or less where they
/// cross.
pub(super) fn apart(front: (&Ball, &Free), behind: (&Ball, &Free)) -> f64 {
    if let (Free::Arc, Free::Arc) = (front.1, behind.1) {
        return waist(front.0, behind.0);
    }
    between(&hull(front.1.read(front.0)), &hull(behind.1.read(behind.0)))
}

impl Bow {
    /// `section` of `ball` as the definition of a round along the walls has it.
    fn of(pair: &Pair, ball: &Ball, section: Section, cx: &Cx<'_>) -> Option<Self> {
        let over = Extent1d::new(0.0, 1.0)?;
        let up = |p: Point2| {
            Line::new(Point3::new(p.x, p.y, 0.0), Vec3::Z)
                .ok()
                .map(Curve::Line)
        };
        let [first, second] = pair.shapes;
        let [foot_a, foot_b] = ball.feet;
        let support = |shape: Shape, at: f64, toward: f64, foot: Point2| {
            let origin = Point3::new(at, 0.0, 0.0);
            let surface = match shape {
                Shape::Round(radius) => {
                    // its seam away from the contact
                    let away = Vec3::new(at - foot.x, -foot.y, 0.0);
                    let frame = Frame::new(origin, Vec3::Z, away)?;
                    let radius = Length::from_mm(radius);
                    Surface::Cylinder(Cylinder::new(frame, radius, Sense::Forward).ok()?)
                }
                Shape::Flat => {
                    let out = Vec3::new(toward, 0.0, 0.0);
                    Surface::Plane(Plane::new(Frame::new(origin, out, Vec3::Z)?))
                }
            };
            let rail = pcurve_of(&up(foot)?, &surface, over, cx.doc.resolution()).ok()?;
            Some(Support::new(Arc::new(surface), Side::Front, rail))
        };
        let blend = Blend::new(
            [
                support(first, 0.0, 1.0, foot_a)?,
                support(second, pair.apart, -1.0, foot_b)?,
            ],
            up(ball.centre)?,
            Size::Constant(Length::from_mm(ball.radius)),
            section,
        )
        .ok()?;
        let station = blend.station_in(0.5, &mut StationCache::new()).ok()?;
        let made = blend.section_at(&station, &mut SectionMemo::new()).ok()?;
        let curve = made.curve();
        let flat = |p: &[f64; 3]| Point2::new(p[0], p[1]);
        let mut points: Vec<Point2> = curve.points().iter().map(flat).collect();
        // one piece, on the ball's own contacts
        if points.len() != curve.degree() + 1 {
            return None;
        }
        *points.first_mut()? = foot_a;
        *points.last_mut()? = foot_b;
        let weights = match curve.weights() {
            Some(w) => w.to_vec(),
            None => vec![1.0; points.len()],
        };
        let sound = weights.iter().all(|w| w.is_finite() && *w > 0.0);
        sound.then_some(Self { points, weights })
    }

    /// The arc of `ball` between its feet, where that turns less than half round.
    fn arc(ball: &Ball) -> Option<Self> {
        let [a, b] = ball.feet;
        let middle = Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y)) - ball.centre;
        let share = middle.dot(middle) / (ball.radius * ball.radius);
        let apex = ball.centre + middle * (1.0 / share);
        (share > 0.0 && apex.x.is_finite() && apex.y.is_finite()).then(|| Self {
            points: vec![a, apex, b],
            weights: vec![1.0, share.min(1.0).sqrt(), 1.0],
        })
    }

    /// Its middle, by its parameter.
    fn middle(&self) -> Option<Point2> {
        self.halves().0.points.last().copied()
    }

    /// How far its middle stands off its chord.
    fn height(&self) -> f64 {
        let ends = (self.points.first(), self.points.last(), self.middle());
        let (Some(&a), Some(&b), Some(middle)) = ends else {
            return 0.0;
        };
        let along = b - a;
        (along.cross(middle - a) / along.length()).abs()
    }

    /// It cut in half at the middle of its parameter.
    fn halves(&self) -> (Self, Self) {
        let mut row: Vec<(Vec2, f64)> = (self.points.iter())
            .zip(&self.weights)
            .map(|(p, &w)| (Vec2::new(p.x, p.y) * w, w))
            .collect();
        let put = |(v, w): &(Vec2, f64)| (Point2::new(v.x / w, v.y / w), *w);
        let (mut left, mut right) = (Vec::new(), Vec::new());
        while let (Some(first), Some(last)) = (row.first(), row.last()) {
            left.push(put(first));
            right.push(put(last));
            row = row
                .windows(2)
                .filter_map(|w| match w {
                    [(p, a), (q, b)] => Some(((*p + *q) * 0.5, 0.5 * (a + b))),
                    _ => None,
                })
                .collect();
        }
        right.reverse();
        let whole = |half: Vec<(Point2, f64)>| {
            let (points, weights) = half.into_iter().unzip();
            Self { points, weights }
        };
        (whole(left), whole(right))
    }

    /// The corners of a region that holds what lies between it and its chord, and beyond that only
    /// some of the filling: the hull of its pieces' points, without corners within `near` of the
    /// one before. Fewer than three where it is no wider than that.
    pub(super) fn hull(&self, near: f64) -> Vec<Point2> {
        let mut out: Vec<Point2> = Vec::new();
        for p in hull(self.fine(HULL)) {
            let far = |q: Option<&Point2>| q.is_none_or(|q| (p - *q).length() > near);
            if far(out.last()) && far(out.first()) {
                out.push(p);
            }
        }
        out
    }

    /// The control points of its pieces, cut in half until they are `least` or more.
    fn fine(&self, least: usize) -> Vec<Point2> {
        let mut pieces = vec![self.clone()];
        while pieces.iter().map(|p| p.points.len()).sum::<usize>() < least {
            pieces = pieces
                .iter()
                .flat_map(|p| {
                    let (a, b) = p.halves();
                    [a, b]
                })
                .collect();
        }
        pieces.into_iter().flat_map(|p| p.points).collect()
    }

    /// It at the height `z` over the seat, turned end for end where `back`.
    fn curve(&self, seat: &Seat, z: f64, back: bool) -> Option<NurbsCurve<3>> {
        let mut points: Vec<[f64; 3]> = self
            .points
            .iter()
            .map(|p| seat.at(*p, z).to_array())
            .collect();
        let mut weights = self.weights.clone();
        if back {
            points.reverse();
            weights.reverse();
        }
        let ends = points.len();
        let knots = [vec![0.0; ends], vec![1.0; ends]].concat();
        let knots = scx_nurbs::KnotVector::new(ends - 1, knots).ok()?;
        NurbsCurve::new(knots, points, Some(weights)).ok()
    }
}

/// The corners of the hull of `points`, counter-clockwise.
fn hull(mut points: Vec<Point2>) -> Vec<Point2> {
    points.sort_by(|p, q| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
    points.dedup();
    let half = |points: &mut dyn Iterator<Item = &Point2>| {
        let mut out: Vec<Point2> = Vec::new();
        for &p in points {
            while let [.., a, b] = out.as_slice()
                && (*b - *a).cross(p - *b) <= 0.0
            {
                out.pop();
            }
            out.push(p);
        }
        out.pop();
        out
    };
    let mut out = half(&mut points.iter());
    out.extend(half(&mut points.iter().rev()));
    if out.is_empty() { points } else { out }
}

/// How far two convex polygons are apart, or, zero or less, how far they reach into each other
/// along the way they do least.
fn between(a: &[Point2], b: &[Point2]) -> f64 {
    let edges = |of: &[Point2]| -> Vec<[Point2; 2]> {
        let next = of.iter().cycle().skip(1);
        of.iter().zip(next).map(|(p, q)| [*p, *q]).collect()
    };
    // over each edge of the one, how far the other stays on its outer side: a straight line has two
    let beyond = |of: &[Point2], other: &[Point2]| {
        let over = edges(of).into_iter().filter_map(|[p, q]| {
            let way = q - p;
            let long = way.length();
            let off = other.iter().map(|o| (*o - p).cross(way) / long);
            (long > 0.0).then(|| off.fold(f64::INFINITY, f64::min))
        });
        over.fold(f64::NEG_INFINITY, f64::max)
    };
    let apart = beyond(a, b).max(beyond(b, a));
    if apart <= 0.0 {
        return apart;
    }
    let near = |of: &[Point2], other: &[Point2]| {
        let edges = edges(of);
        let off = other
            .iter()
            .flat_map(|o| edges.iter().map(|[p, q]| to_edge(*o, [*p, *q])));
        off.fold(f64::INFINITY, f64::min)
    };
    near(a, b).min(near(b, a))
}

/// How far `o` is from the straight piece from `p` to `q`.
fn to_edge(o: Point2, [p, q]: [Point2; 2]) -> f64 {
    let way = q - p;
    let share = ((o - p).dot(way) / way.dot(way)).clamp(0.0, 1.0);
    let share = if share.is_finite() { share } else { 0.0 };
    (o - (p + way * share)).length()
}

/// The radius of the ball whose contacts are `wide` apart: the ball a chamfer of that width is
/// the chord of. The contacts part as the ball grows.
pub(super) fn radius_of_width(pair: &Pair, wide: f64, most: f64) -> Option<f64> {
    let width = |r: f64| {
        let [a, b] = pair.ball(r, false)?.feet;
        Some((b - a).length())
    };
    (wide > pair.gap()).then(|| pair.least(most, |r| width(r).is_some_and(|w| w >= wide)))?
}

/// `body` with the curve in place of the chord of `bow`, on which its `face` over `heights` was
/// made: of a filling, or of what a filling is part of. Refused where the face has other edges than
/// its four.
pub(super) fn bent(
    body: Brep,
    (face, bow): (FaceId, &Bow),
    (seat, heights): (&Seat, [f64; 2]),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, BetweenError> {
    let before = budget.used();
    let mut work = Work {
        budget: &mut *budget,
        stop: cx.stop,
    };
    let paid = bending_paid(&body, face, (seat, heights), &mut work);
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    paid?;
    put_in(body, (face, bow), (seat, heights), cx).ok_or(BetweenError::Definition)
}

/// Pays for what [`put_in`] walks: the body, which is copied and finished anew, the outline of
/// `face`, and the loops of both lids, each searched for its edge along `face`.
fn bending_paid(
    body: &Brep,
    face: FaceId,
    (seat, [low, high]): (&Seat, [f64; 2]),
    work: &mut Work<'_>,
) -> Result<(), BetweenError> {
    let slots = body.face_slots() + body.edge_slots() + body.vertex_slots();
    work.pay(slots as u64)?;
    wall::outlines_paid(body, &[face], work.budget, work.stop)?;
    let f = body.face(face).ok_or(BetweenError::NoFace { face })?;
    for edge in f.uses().map(scx_brep::Use::edge) {
        let [from, to] = [edge.start(), edge.end()].map(|v| seat.height(v.point()));
        if (to - from).abs() > 0.5 * (high - low) {
            // along a wall, whose use of it stays
            continue;
        }
        for lid in edge.fins().map(|x| x.face).filter(|g| *g != face) {
            wall::outlines_paid(body, &[lid], work.budget, work.stop)?;
        }
    }
    Ok(())
}

/// [`bent`], paid for. `None` where the face has other edges than its four.
fn put_in(
    body: Brep,
    (face, bow): (FaceId, &Bow),
    (seat, heights): (&Seat, [f64; 2]),
    cx: &Cx<'_>,
) -> Option<Brep> {
    let f = body.face(face)?;
    let Surface::Plane(plane) = f.surface() else {
        return None;
    };
    let out = Vec3::from(plane.frame().z());
    let ends = [*bow.points.first()?, *bow.points.last()?].map(|p| seat.at(p, 0.0));
    // the net runs so that its front is the plane's
    let [first, last] = ends;
    let back = (last - first).cross(seat.z).dot(out) < 0.0;
    let [low, high] = heights;
    let rims = [bow.curve(seat, low, back)?, bow.curve(seat, high, back)?];
    let [bottom, top] = &rims;
    let surface = Surface::Nurbs(Arc::new(scx_make::ruled_net([bottom, top], heights).ok()?));
    // where a corner of the face lies on the net
    let place = |p: Point3| {
        let [a, b] = ends.map(|e| {
            let d = p - e;
            (d - seat.z * d.dot(seat.z)).length()
        });
        let h = seat.height(p);
        Point2::new(
            if (a > b) == back { 0.0 } else { 1.0 },
            if (h - low).abs() < (h - high).abs() {
                low
            } else {
                high
            },
        )
    };
    let over = Extent1d::new(0.0, 1.0)?;
    let mut uses = Vec::with_capacity(4);
    let mut bends = Vec::with_capacity(2);
    for u in f.uses() {
        let edge = u.edge();
        let [from, to] = [edge.start(), edge.end()].map(|v| place(v.point()));
        // a pcurve runs over its edge's own interval
        let interval = if from.x.to_bits() == to.x.to_bits() {
            let EdgeShape::Curve { interval, .. } = edge.shape() else {
                return None;
            };
            *interval
        } else {
            // from the edge's own start to its end
            let turned = back != (from.x > to.x);
            let curve = bow.curve(seat, from.y, turned)?;
            bends.push((edge.id(), Curve::Nurbs(Arc::new(curve))));
            over
        };
        let way = (to - from) * (1.0 / (interval.max() - interval.min()));
        let curve = Curve2::Line(Line2::new(from - way * interval.min(), way).ok()?);
        let geom = UseGeom::Pcurve { curve, interval };
        uses.push(EdgeUse::new(edge.id(), u.sense(), geom));
    }
    if uses.len() != 4 || bends.len() != 2 {
        return None;
    }
    // each lid's use of the bent edge follows it
    let mut lids = Vec::with_capacity(2);
    for (edge, curve) in &bends {
        let across = body.edge(*edge)?.fins().map(|x| x.face);
        for lid in across.filter(|g| *g != face) {
            let surface = body.face(lid)?.surface();
            let curve = pcurve_of(curve, surface, over, cx.doc.resolution()).ok()?;
            lids.push((lid, *edge, curve));
        }
    }
    let mut draft = body.into_draft();
    for (edge, curve) in bends {
        draft.attach_curve(edge, curve, over).ok()?;
    }
    for (lid, edge, curve) in lids {
        draft.edit_face(lid, |rec| {
            let mut uses = rec.loops.iter_mut().flat_map(|l| &mut l.uses);
            let used = uses.find(|u| u.edge == edge)?;
            used.geom = UseGeom::Pcurve {
                curve,
                interval: over,
            };
            Some(())
        })??;
    }
    draft.edit_face(face, |rec| {
        rec.surface = surface;
        rec.loops = vec![LoopRecord::new(uses)];
    })?;
    draft.finish(cx.doc).ok().map(|(body, _)| body)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::Document;
    use scx_num::budget::Stop;
    use scx_planar::Region;
    use scx_testkit::bodies::made;

    use super::*;

    /// The loops of both lids are searched for the bent edge, so each is paid for: here `n` square
    /// holes through a block.
    #[test]
    fn the_loops_of_the_lids_are_paid_for() {
        let doc = Document::default();
        let square = |x: f64, y: f64, w: f64| {
            let at =
                [[0.0, 0.0], [w, 0.0], [w, w], [0.0, w]].map(|[a, b]| Point2::new(x + a, y + b));
            let next = at.iter().cycle().skip(1);
            at.iter()
                .zip(next)
                .map(|(p, q)| Segment::line(*p, *q))
                .collect::<Vec<_>>()
        };
        let seat = Seat {
            origin: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let paid = |n: u32, limit: u64, stop: &Stop| {
            let holes = (0..n).map(|i| square(2.0 * f64::from(i) + 1.0, 1.0, 1.0));
            let region = Region::new(square(0.0, 0.0, 200.0), holes.collect(), doc.resolution());
            let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
            let body = made::extrude(&region.unwrap(), &Frame::WORLD, span, &doc)
                .unwrap()
                .body;
            let side = body
                .faces()
                .find(|f| f.uses().all(|u| u.edge().start().point().x.abs() < 1e-9));
            let mut budget = Budget::new(limit);
            let mut work = Work {
                budget: &mut budget,
                stop,
            };
            let slots = body.face_slots() + body.edge_slots() + body.vertex_slots();
            bending_paid(&body, side.unwrap().id(), (&seat, [0.0, 10.0]), &mut work)
                .map(|()| budget.used() - slots as u64)
        };
        let stop = Stop::new();
        for n in [4, 64] {
            // the side's own four edges, and four of every loop of the two lids
            assert_eq!(
                paid(n, u64::MAX, &stop).unwrap(),
                4 + 2 * 4 * (1 + u64::from(n)),
                "{n}"
            );
        }
        assert!(matches!(
            paid(64, 600, &stop),
            Err(BetweenError::Exhausted(_))
        ));
        stop.set();
        assert!(matches!(
            paid(4, u64::MAX, &stop),
            Err(BetweenError::Stopped)
        ));
    }
}
